"""Actual scIB reference comparisons and read-only quality-state regressions."""

import json
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s07_assess import S07AssessIntegration
from scatelier.engine.shared.integration_quality import sample_cells


def dataset():
    rng = np.random.default_rng(4)
    labels = np.repeat(["A", "B"], 60)
    batches = np.tile(np.repeat(["one", "two"], 30), 2)
    data = anndata.AnnData(sparse.csr_matrix(rng.poisson(2, (120, 5))),
        obs=pd.DataFrame({"reviewed": labels, "sample": batches}, index=[f"cell_{i:04d}" for i in range(120)]))
    baseline = rng.normal(0, .3, (120, 4))
    baseline[:, 0] += (labels == "B") * 10
    baseline[:, 1] += (batches == "two") * 5
    corrected = baseline.copy()
    corrected[:, 1] -= (batches == "two") * 5
    data.obsm["X_pca_batch"] = baseline
    data.obsm["X_harmony"] = corrected
    return data


def parameters():
    return {"label_key": "reviewed", "batch_key": "sample"}


def test_embedding_metrics_match_real_scib_and_leave_input_unchanged(tmp_path):
    scib = pytest.importorskip("scib")
    from sklearn.neighbors import kneighbors_graph
    original = dataset()
    snapshot = original.copy()
    result = S07AssessIntegration().run(original, parameters(), str(tmp_path))
    assert result.success, result.errors
    assert result.adata is original and not result.data_changed
    report = json.loads((tmp_path / "07-integration-quality/assessment.json").read_text())
    assert report["backend"] == "scib"
    assert report["scores"]["after"]["batch_asw"] > report["scores"]["before"]["batch_asw"]
    for stage, rep in (("before", "X_pca_batch"), ("after", "X_harmony")):
        work = anndata.AnnData(obs=original.obs.copy())
        work.obs["reviewed"] = pd.Categorical(work.obs.reviewed)
        work.obsm["latent"] = original.obsm[rep].copy()
        expected = scib.me.silhouette(work, label_key="reviewed", embed="latent")
        assert report["scores"][stage]["label_asw"] == pytest.approx(expected)
        expected = scib.me.silhouette_batch(work, batch_key="sample", label_key="reviewed", embed="latent", verbose=False)
        assert report["scores"][stage]["batch_asw"] == pytest.approx(expected)
        graph = kneighbors_graph(work.obsm["latent"], 15, include_self=False)
        work.obsp["connectivities"] = graph.maximum(graph.T)
        work.uns["neighbors"] = {}
        assert report["scores"][stage]["graph_connectivity"] == pytest.approx(scib.me.graph_connectivity(work, "reviewed"))
    pd.testing.assert_frame_equal(original.obs, snapshot.obs)
    pd.testing.assert_frame_equal(original.var, snapshot.var)
    np.testing.assert_array_equal(original.X.toarray(), snapshot.X.toarray())
    assert original.uns == snapshot.uns
    for key in original.obsm:
        np.testing.assert_array_equal(original.obsm[key], snapshot.obsm[key])


def test_overcorrection_is_not_hidden_by_better_batch_mixing(tmp_path):
    pytest.importorskip("scib")
    data = dataset()
    data.obsm["X_harmony"] = np.random.default_rng(12).normal(size=(120, 4))
    result = S07AssessIntegration().run(data, parameters(), str(tmp_path))
    assert result.success
    report = json.loads((tmp_path / "07-integration-quality/assessment.json").read_text())
    assert report["scores"]["after"]["batch_asw"] > report["scores"]["before"]["batch_asw"]
    assert report["scores"]["after"]["label_asw"] < report["scores"]["before"]["label_asw"]
    assert "total_score" not in report and "winner" not in report


def test_stratified_limit_is_deterministic_keeps_rare_strata_and_same_ids(tmp_path):
    pytest.importorskip("scib")
    data = dataset()
    metadata = data.obs.rename(columns={"reviewed": "cell_type", "sample": "batch"})
    first = sample_cells(metadata, 100, 12)
    second = sample_cells(metadata.sample(frac=1, random_state=1), 100, 12)
    assert set(first) == set(second) and len(first) == 100
    assert len(metadata.loc[first].drop_duplicates()) == 4
    result = S07AssessIntegration().run(data, {**parameters(), "max_cells": 100}, str(tmp_path))
    assert result.success
    chosen = pd.read_csv(tmp_path / "07-integration-quality/assessment_cells.csv", index_col=0)
    assert len(chosen) == result.metrics["assessed_cells"] == 100
    coverage = pd.read_csv(tmp_path / "07-integration-quality/cell_coverage.csv", index_col=0)
    assert set(chosen.index) == set(coverage.index[coverage.sampled_for_asw])


def test_bbknn_graph_metrics_use_real_graphs_without_fabricated_after_asw(tmp_path):
    scib = pytest.importorskip("scib")
    data = dataset()
    data.obsp["scatelier_uncorrected_connectivities"] = sparse.block_diag([np.ones((30, 30))] * 4, format="csr")
    data.obsp["connectivities"] = sparse.block_diag([np.ones((60, 60))] * 2, format="csr")
    result = S07AssessIntegration().run(data, {**parameters(), "after_rep": "neighbors"}, str(tmp_path))
    assert result.success, result.errors
    report = json.loads((tmp_path / "07-integration-quality/assessment.json").read_text())
    assert report["scores"]["after"]["label_asw"] is None
    assert report["scores"]["after"]["batch_asw"] is None
    assert report["scores"]["before"]["graph_connectivity"] == .5
    assert report["scores"]["after"]["graph_connectivity"] == 1
    assert report["scopes"]["graph"].startswith("full retained")
    work = anndata.AnnData(obs=data.obs.copy())
    work.obs["reviewed"] = pd.Categorical(work.obs.reviewed)
    work.uns["neighbors"] = {}
    work.obsp["connectivities"] = data.obsp["connectivities"]
    assert scib.me.graph_connectivity(work, "reviewed") == 1


def test_confounded_types_do_not_fabricate_a_batch_score(tmp_path):
    pytest.importorskip("scib")
    data = dataset()
    data.obs["reviewed"] = data.obs["sample"]
    result = S07AssessIntegration().run(data, parameters(), str(tmp_path))
    assert result.success and any("confounded" in warning for warning in result.warnings)
    report = json.loads((tmp_path / "07-integration-quality/assessment.json").read_text())
    assert report["scores"]["before"]["batch_asw"] is None
    assert report["scores"]["after"]["batch_asw"] is None


def test_unknowns_and_missing_labels_are_excluded_with_coverage(tmp_path):
    pytest.importorskip("scib")
    data = dataset()
    data.obs.loc[data.obs_names[:3], "reviewed"] = ["Unknown", "Unresolved", None]
    result = S07AssessIntegration().run(data, parameters(), str(tmp_path))
    assert result.success
    coverage = pd.read_csv(tmp_path / "07-integration-quality/cell_coverage.csv", index_col=0)
    assert (~coverage.included).sum() == 3
    assert result.metrics["retained_labeled_cells"] == 117


@pytest.mark.parametrize("values,message", [
    ({"before_rep": "X_umap"}, "visualization"),
    ({"before_rep": "X_harmony"}, "must differ"),
    ({"label_key": "sample"}, "distinct"),
    ({"before_rep": "missing"}, "unavailable"),
    ({"after_rep": "neighbors"}, "Graph"),
])
def test_invalid_or_unsupported_inputs_fail_explicitly(tmp_path, values, message):
    pytest.importorskip("scib")
    data = dataset()
    data.obsm["X_umap"] = np.ones((120, 2))
    result = S07AssessIntegration().run(data, {**parameters(), **values}, str(tmp_path))
    assert not result.success and message in result.errors[0]


def test_assessment_reads_only_embedding_rows_in_backed_mode_and_preserves_checkpoint(tmp_path):
    pytest.importorskip("scib")
    from scatelier.engine.storage import BackedExpression
    from scatelier.engine.preflight import check_module_ready
    data = dataset()
    source = tmp_path / "input.h5ad"
    data.write_h5ad(source)
    backed = BackedExpression(source)
    # BackedExpression deliberately does not eagerly load PCA/Harmony.
    assert "X_harmony" not in backed.obsm
    context = AnalysisContext(project_dir=str(tmp_path / "project"),
                              output_dir=str(tmp_path / "project/outputs"), adata=backed)
    context.commit_result("s01_load", StepResult.ok(adata=backed))
    context.completed_steps.update({"s08_clustering", "s10_annotation", "s13_deg"})
    checkpoint = dict(context.checkpoint_paths)
    assert check_module_ready(S07AssessIntegration(), context, parameters()).ready
    result = S07AssessIntegration().run(backed, parameters(), context.output_dir)
    assert result.success, result.errors
    context.commit_result("s07_assess", result, parameters())
    assert {"s08_clustering", "s10_annotation", "s13_deg"} <= context.completed_steps
    assert context.checkpoint_paths == checkpoint
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s07_assess") and restored.is_complete("s13_deg")
    assert not list((tmp_path / "project/checkpoints").glob("*.h5ad"))
    restored.adata.close()
    backed.close()


def test_assessment_never_reads_expression(tmp_path):
    pytest.importorskip("scib")
    original = dataset()

    class OnlyMetadataAndEmbeddings(SimpleNamespace):
        @property
        def X(self):
            raise AssertionError("Quality assessment must not read expression")

    data = OnlyMetadataAndEmbeddings(obs=original.obs, obs_names=original.obs_names,
        n_obs=original.n_obs, obsm=original.obsm, obsp={}, isbacked=False)
    assert S07AssessIntegration().run(data, parameters(), str(tmp_path)).success


def test_assessment_invalidates_when_correction_or_labels_are_rerun():
    from scatelier.engine.registry import load_builtin_modules
    load_builtin_modules()
    for upstream in ("s07_batch", "s10_annotation", "s12_subcluster"):
        context = AnalysisContext(completed_steps={"s07_assess"})
        assert "s07_assess" in context.invalidate_downstream(upstream)


def test_old_corrupted_fuzzy_graph_is_not_accepted_as_a_valid_assessment(tmp_path):
    pytest.importorskip("scib")
    data = dataset()
    data.obsp["scatelier_uncorrected_connectivities"] = sparse.eye(120, format="csr")
    data.obsp["connectivities"] = sparse.eye(120, format="csr") * 3
    result = S07AssessIntegration().run(data, {**parameters(), "after_rep": "neighbors"}, str(tmp_path))
    assert not result.success and "old Annoy" in result.errors[0]


def test_assessment_requires_an_explicit_output_folder():
    result = S07AssessIntegration().run(dataset(), parameters())
    assert not result.success and "output folder" in result.errors[0]
