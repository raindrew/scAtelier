"""Reopening, reloading and rerunning must not silently change the input cohort."""

from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.modules.s02_qc import S02QC
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.preflight import check_module_ready


def load_backed(ctx, path):
    sample = {"name": "capture", "data_path": str(path), "group": "study",
              "metadata": {"donor": "default", "age": 42}}
    result = ctx.execute_module(S01LoadData(), {"samples": [sample], "load_mode": "backed"})
    assert result.success, result.errors
    return result.adata


def save_overlay(ctx, path):
    data = load_backed(ctx, path)
    data.obs["leiden_reference"] = "old"
    data.obsm["X_umap"] = np.ones((data.n_obs, 2))
    data._needs_overlay = True
    ctx.commit_result("s08_clustering", StepResult.ok(adata=data))
    return data


@pytest.mark.parametrize("same_ids", [True, False])
def test_replacing_backed_input_drops_old_overlay_and_reapplies_sample_defaults(
        analysis_context, mini_adata, tmp_path, same_ids):
    ctx = analysis_context
    source = tmp_path / "first.h5ad"
    mini_adata.write_h5ad(source)
    previous = save_overlay(ctx, source)
    ctx.plugin_data["interactive_annotations"] = {"leiden_reference": {"old": "Reviewed"}}
    other = tmp_path / "new.h5ad"
    replacement = mini_adata.copy() if same_ids else mini_adata[:4, :5].copy()
    replacement.X[:] = 0
    replacement.obs = pd.DataFrame({"donor": "cell_specific"}, index=replacement.obs_names)
    replacement.write_h5ad(other)
    load_backed(ctx, other)
    assert not previous.file.id.valid
    assert not ctx.browse_overlay and not ctx.checkpoint_paths
    assert "interactive_annotations" not in ctx.plugin_data
    ctx.adata.close()
    reopened = AnalysisContext.load_project_file(ctx.project_dir)
    try:
        data = reopened.adata
        assert reopened.completed_steps == {"s01_load"}
        assert data.shape == replacement.shape and not data.obsm
        assert "leiden_reference" not in data.obs
        assert data.obs["donor"].eq("cell_specific").all()
        assert data.obs["sample"].eq("capture").all() and data.obs["group"].eq("study").all()
        assert data.obs["age"].eq(42).all()
        assert not data.gene_vector(data.var_names[0]).any()
    finally:
        reopened.adata.close()


@pytest.mark.parametrize("legacy", [False, True])
def test_overlay_rejects_unverified_matrix_even_if_barcodes_match(analysis_context, mini_adata, tmp_path, legacy):
    ctx = analysis_context
    path = tmp_path / "cells.h5ad"
    mini_adata.write_h5ad(path)
    save_overlay(ctx, path).close()
    if legacy:
        checkpoint = ctx.checkpoint_path("s08_clustering")
        overlay = anndata.read_h5ad(checkpoint)
        del overlay.uns["_scatelier_source_sha256"]
        overlay.write_h5ad(checkpoint)
    else:
        mini_adata.X[0, 0] += 1
        mini_adata.write_h5ad(path)
    with pytest.raises(ValueError, match="Cannot verify|无法确认"):
        AnalysisContext.load_project_file(ctx.project_dir)


@pytest.fixture
def filtered(analysis_context, mini_adata_with_qc):
    data = mini_adata_with_qc
    data.obs["qc_pass"] = True
    data.obs["qc_reason"] = ""
    data.obs["doublet_status"] = "tested"
    data.obs["predicted_doublet"] = np.arange(data.n_obs) < 9
    data.uns["scatelier_doublets"] = {"method": "test"}
    data.obs["external_label"] = "author"
    ctx = analysis_context
    ctx.commit_result("s01_load", StepResult.ok(adata=data))
    ctx.mark_complete("s02_qc", {})
    ctx.commit_result("s03_doublets", StepResult.ok(adata=data))
    assert ctx.execute_module(S04FilterCells()).success
    assert ctx.adata.n_obs == 91 and data.obs["qc_pass"].all()
    return ctx


def test_reopen_and_relax_filters_from_pinned_input_in_child_only(filtered, mini_adata_with_qc):
    ctx = AnalysisContext.load_project_file(filtered.project_dir)
    original = ctx.checkpoint_path(ctx.FILTER_INPUT)
    child = ctx.create_branch("Relaxed")
    result = ctx.execute_module(S04FilterCells(), {"filter_doublets": False})
    assert result.success and result.artifacts["n_before"] == 100
    ctx.prune_checkpoints(1)
    assert ctx.checkpoint_path(ctx.FILTER_INPUT) == original and original.exists()
    main = AnalysisContext.load_project_file(ctx.project_dir, "main")
    alternate = AnalysisContext.load_project_file(ctx.project_dir, child)
    assert main.adata.n_obs == 91
    assert alternate.adata.obs_names.equals(mini_adata_with_qc.obs_names)
    np.testing.assert_array_equal(alternate.adata.X, mini_adata_with_qc.X)


def test_doublet_coverage_warning_only_concerns_retained_cells(mini_adata_with_qc, tmp_path):
    data = mini_adata_with_qc
    data.obs["qc_pass"] = np.arange(data.n_obs) > 0
    data.obs["qc_reason"] = ""
    data.obs["doublet_status"] = np.where(data.obs["qc_pass"], "tested", "outside_qc")
    data.obs["predicted_doublet"] = pd.array([None] + [False] * 99, dtype="boolean")
    for remove in (True, False):
        result = S04FilterCells().run(data, {"filter_doublets": remove}, str(tmp_path))
        assert result.success and not result.warnings and result.adata.n_obs == 99
    data.obs["qc_pass"] = True
    assert not S04FilterCells().run(data, {}, str(tmp_path)).success
    assert S04FilterCells().run(data, {"filter_doublets": False}, str(tmp_path)).warnings


def test_legacy_filter_without_original_is_blocked_before_running(filtered):
    filtered.checkpoint_paths.pop(filtered.FILTER_INPUT)
    for module in (S02QC(), S04FilterCells()):
        assert not check_module_ready(module, filtered).ready
        result = filtered.execute_module(module)
        assert not result.success and result.errors
    assert filtered.adata.n_obs == 91 and filtered.is_complete("s04_filter")


def test_repeating_qc_discards_downstream_state_before_writing_tables(filtered):
    data = filtered.adata
    data.layers["lognorm"] = data.X.copy()
    data.obs["leiden"] = "old"
    data.obs["cell_type"] = "obsolete"
    filtered.commit_result("s10_annotation", StepResult.ok(adata=data))
    result = filtered.execute_module(S02QC())
    assert result.success, result.errors
    table = pd.read_csv(Path(result.metrics["run_output_dir"]) / "01-qc/qc_cell_metrics.csv")
    ctx = AnalysisContext.load_project_file(filtered.project_dir)
    assert len(table) == ctx.adata.n_obs == 100
    assert table["external_label"].eq("author").all()
    assert not {"predicted_doublet", "doublet_status", "leiden", "cell_type"} & (set(table) | set(ctx.adata.obs))
    assert "lognorm" not in ctx.adata.layers and "scatelier_doublets" not in ctx.adata.uns
    assert ctx.completed_steps == {"s01_load", "s02_qc"} and ctx.FILTER_INPUT not in ctx.checkpoint_paths


def test_repeating_qc_reverts_ambient_counts_without_mutating_input(mini_adata, tmp_path):
    data = mini_adata
    original = data.X.copy()
    data.layers["counts_original"] = original
    data.layers["counts"] = data.X = np.maximum(original - 1, 0)
    data.uns["scatelier_ambient"] = {"method": "SoupX"}
    result = S02QC().run(data, {}, str(tmp_path))
    assert result.success and "scatelier_ambient" not in result.adata.uns
    np.testing.assert_array_equal(result.adata.X, original)
    np.testing.assert_array_equal(result.adata.obs.total_counts, original.sum(axis=1))
    assert "scatelier_ambient" in data.uns and "counts_original" in data.layers


def test_explicit_missing_group_is_rejected_by_preflight_and_qc(mini_adata, tmp_path):
    ctx = AnalysisContext(adata=mini_adata)
    ctx.mark_complete("s01_load", {})
    module = S02QC()
    params = {"qc_batch_key": "sampl_typo"}
    ready = check_module_ready(module, ctx, params)
    assert not ready.ready and "sampl_typo" in str(ready.errors)
    result = module.run(mini_adata, params, str(tmp_path))
    assert not result.success and "sampl_typo" in str(result.errors)
    assert not (tmp_path / "01-qc").exists()
