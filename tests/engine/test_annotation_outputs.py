"""Reviewed label edits invalidate owned outputs without copying expression."""

import copy
import hashlib
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s19_export import S19Export
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.storage import BackedExpression

ANNOTATION_INVALIDATIONS = "annotation_output_invalidations"


def data_with_outputs(data):
    data = data.copy()
    data.obs["leiden"] = pd.Categorical(np.where(np.arange(data.n_obs) % 2, "1", "0"))
    data.obs["author_type"] = "Independent label"
    data.obs["leiden_sub_T"] = pd.Categorical(np.where(np.arange(data.n_obs) % 2, "1", "0"))
    data.obs["subtype_sub_T"] = "Old subtype"
    data.obs["cell_type_fine"] = "Old fine label"
    data.obs["score_owned"] = 1.
    data.obs["score_external"] = 2.
    data.obs["dpt_pseudotime"] = .5
    data.obsm["X_umap"] = np.ones((data.n_obs, 2))
    data.obsm["X_umap_leiden_sub_T"] = np.zeros((data.n_obs, 2))
    data.obsm["X_trajectory_diffmap"] = np.ones((data.n_obs, 2))
    data.uns["scatelier_subclusters"] = {"leiden_sub_T": {"embedding_key": "X_umap_leiden_sub_T"}}
    data.uns["scatelier_module_scoring"] = {"score_columns": np.array(["score_owned"])}
    data.uns["trajectory"] = {"provenance_json": "previous.json"}
    data.uns["trajectory_paga"] = {"old": True}
    return data


def saved(tmp_path, data):
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"))
    context.commit_result("s01_load", StepResult.ok(adata=data))
    for key in ("s10_annotation", "s11_modules", "s12_subcluster", "s13_deg", "s16_trajectory", "s17_cellchat", "s19_export"):
        context.mark_complete(key, {})
    context.save_project_file()
    return context


def rename(context, name="Reviewed T cells", key="leiden"):
    return context.assign_cluster_name(key, "0", name, cluster_basis(context.adata, key))


@pytest.mark.parametrize("group, retained", [
    ("scatelier_cell_type", False), ("leiden_sub_T", False), ("author_type", True),
    ("leiden", True), ("", True),
])
def test_rename_only_invalidates_affected_gene_panel(tmp_path, mini_adata, group, retained):
    ctx = saved(tmp_path, data_with_outputs(mini_adata))
    ctx.commit_result("s15_genepanel", StepResult.ok(data_changed=False, artifacts={"group_column": group}))
    rename(ctx)
    reopened = AnalysisContext.load_project_file(ctx.project_dir)
    assert reopened.is_complete("s15_genepanel") == retained
    assert ("s15_genepanel" in reopened.step_results) == retained


def assert_clean(data):
    assert not {"leiden_sub_T", "cell_type_fine", "score_owned", "dpt_pseudotime"} & set(data.obs)
    assert "X_umap_leiden_sub_T" not in data.obsm
    assert "X_trajectory_diffmap" not in data.obsm
    assert "trajectory" not in data.uns and "scatelier_subclusters" not in data.uns
    assert "leiden" in data.obs and "X_umap" in data.obsm
    assert data.obs.author_type.eq("Independent label").all()
    assert data.obs.score_external.eq(2.).all()


def test_rename_clears_owned_outputs_in_memory_and_after_reopen_without_new_checkpoint(tmp_path, mini_adata, monkeypatch):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    paths = dict(context.checkpoint_paths)
    checkpoint = context.checkpoint_path(context.latest_checkpoint_label())
    digest = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    monkeypatch.setattr(context.adata, "copy", lambda *a, **k: pytest.fail("Expression copied"))
    monkeypatch.setattr(context.adata, "write_h5ad", lambda *a, **k: pytest.fail("Checkpoint rewritten"))
    rename(context)
    assert_clean(context.adata)
    assert not context.is_complete("s12_subcluster") and not context.is_complete("s19_export")
    assert context.checkpoint_paths == paths
    assert hashlib.sha256(checkpoint.read_bytes()).hexdigest() == digest
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert_clean(reopened.adata)
    assert reopened.adata.obs.scatelier_cell_type.iloc[0] == "Reviewed T cells"
    # Direct checkpoint restoration must not bring old fields back either.
    assert_clean(reopened.load_checkpoint(reopened.latest_checkpoint_label()))


def test_rename_failure_restores_all_removed_fields_history_and_column_order(tmp_path, mini_adata, monkeypatch):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    metadata = copy.deepcopy(context.to_dict())
    obs, uns = context.adata.obs.copy(), copy.deepcopy(context.adata.uns)
    coords = dict(context.adata.obsm)
    before = (tmp_path / "project.scatelier").read_bytes()
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        rename(context)
    assert context.to_dict() == metadata
    pd.testing.assert_frame_equal(context.adata.obs, obs)
    assert set(context.adata.uns) == set(uns)
    for key, value in coords.items():
        assert context.adata.obsm[key] is value
    assert (tmp_path / "project.scatelier").read_bytes() == before


def test_stale_annotation_rejected_before_reading_basis_or_applying_names(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.shared import annotation_state

    context = saved(tmp_path, data_with_outputs(mini_adata))
    stale = AnalysisContext.load_project_file(str(tmp_path))
    basis = cluster_basis(stale.adata, "leiden")
    context.save_project_file()
    monkeypatch.setattr(annotation_state, "cluster_basis", lambda *a: pytest.fail("Stale annotation started"))
    with pytest.raises(RuntimeError, match="another window"):
        stale.assign_cluster_name("leiden", "0", "New name", basis)
    assert "scatelier_cell_type" not in stale.adata.obs
    assert "leiden_sub_T" in stale.adata.obs


def test_subset_name_edit_invalidates_annotation_consumers_not_subset_grouping(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    rename(context, key="leiden_sub_T")
    assert context.is_complete("s12_subcluster")
    assert "leiden_sub_T" in context.adata.obs
    assert "X_umap_leiden_sub_T" in context.adata.obsm
    assert "score_owned" not in context.adata.obs and "trajectory" not in context.adata.uns
    assert not {"s13_deg", "s16_trajectory", "s17_cellchat", "s19_export"} & context.completed_steps
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert reopened.adata.obs["scatelier_cell_type__leiden_sub_T"].iloc[0] == "Reviewed T cells"
    assert "scatelier_subclusters" in reopened.adata.uns


def test_reentering_same_reviewed_name_is_a_noop(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    rename(context)
    context.mark_complete("s13_deg", {})
    context.save_project_file()
    before = (tmp_path / "project.scatelier").read_bytes()
    history = len(context.plugin_data["interactive_annotation_history"])
    rename(context)
    assert (tmp_path / "project.scatelier").read_bytes() == before
    assert len(context.plugin_data["interactive_annotation_history"]) == history
    assert context.is_complete("s13_deg")


def test_new_success_replaces_only_its_pending_invalidation(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    rename(context)
    context.adata.obs["new_program"] = 3.
    context.adata.uns["scatelier_module_scoring"] = {"score_columns": np.array(["new_program"])}
    context.commit_result("s11_modules", StepResult.ok(adata=context.adata))
    assert "s11_modules" not in context.plugin_data[ANNOTATION_INVALIDATIONS]
    assert "s12_subcluster" in context.plugin_data[ANNOTATION_INVALIDATIONS]
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert reopened.adata.obs.new_program.eq(3.).all()
    assert "leiden_sub_T" not in reopened.adata.obs


def test_loading_a_new_dataset_does_not_inherit_old_annotation_invalidations(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    rename(context)
    incoming = data_with_outputs(mini_adata)
    context.commit_result("s01_load", StepResult.ok(adata=incoming))
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert ANNOTATION_INVALIDATIONS not in reopened.plugin_data
    assert "leiden_sub_T" in reopened.adata.obs and "score_owned" in reopened.adata.obs


def test_annotation_invalidations_do_not_change_parent_branch(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    branch = context.create_branch("Reviewed alternative")
    rename(context)
    child = AnalysisContext.load_project_file(str(tmp_path), branch)
    assert_clean(child.adata)
    parent = AnalysisContext.load_project_file(str(tmp_path), "main")
    assert "leiden_sub_T" in parent.adata.obs and "score_owned" in parent.adata.obs
    assert "scatelier_cell_type" not in parent.adata.obs


def test_renamed_export_excludes_old_derived_metadata_after_restart(tmp_path, mini_adata):
    context = saved(tmp_path, data_with_outputs(mini_adata))
    rename(context)
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    result = reopened.execute_module(S19Export())
    assert result.success, result.errors
    with zipfile.ZipFile(result.artifacts["archive"]) as bundle:
        metadata = pd.read_csv(bundle.open("metadata/cells.csv"))
        assert "score_owned" not in metadata and "leiden_sub_T" not in metadata
        assert "scatelier_cell_type" in metadata
        assert not any("trajectory_diffmap" in key or "umap_leiden_sub" in key for key in bundle.namelist())


def test_backed_overlay_rename_does_not_rewrite_source_or_overlay(tmp_path, mini_adata):
    data = data_with_outputs(mini_adata)
    source = tmp_path / "source.h5ad"
    data.write_h5ad(source)
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    backed = BackedExpression(source)
    backed.uns = copy.deepcopy(data.uns)
    backed.obsm = dict(data.obsm)
    backed._needs_overlay = True
    directory = tmp_path / "project"
    context = AnalysisContext(project_dir=str(directory), adata=backed)
    context.save_checkpoint("loaded")
    context.save_project_file()
    overlay = Path(context._resolve_checkpoint(context.browse_overlay))
    overlay_digest = hashlib.sha256(overlay.read_bytes()).hexdigest()
    try:
        rename(context)
        assert_clean(context.adata)
        reopened = AnalysisContext.load_project_file(str(directory))
        try:
            assert_clean(reopened.adata)
        finally:
            reopened.adata.close()
        assert hashlib.sha256(source.read_bytes()).hexdigest() == digest
        assert hashlib.sha256(overlay.read_bytes()).hexdigest() == overlay_digest
    finally:
        backed.close()
