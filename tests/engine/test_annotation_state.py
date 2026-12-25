"""Reviewed names must survive restarts but never migrate across changed clusters."""

import copy
import hashlib

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.annotation_state import annotation_names, cluster_basis
from scatelier.engine.storage import BackedExpression


@pytest.fixture
def named_data():
    data = anndata.AnnData(sparse.eye(12, 4, format="csr"),
        obs=pd.DataFrame({"leiden": ["0"] * 6 + ["1"] * 6}, index=[f"cell_{i}" for i in range(12)]),
        var=pd.DataFrame(index=["gene_a", "gene_b", "gene_c", "gene_d"]))
    data.obsm["X_umap"] = np.arange(24).reshape(12, 2).astype(float)
    return data


def saved_context(tmp_path, data):
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data)
    context.commit_result("s08_clustering", StepResult.ok(adata=data))
    return context


def test_cluster_basis_is_order_independent_and_detects_membership_or_identity_changes(named_data):
    basis = cluster_basis(named_data, "leiden")
    shuffled = named_data[::-1].copy()
    assert cluster_basis(shuffled, "leiden") == basis
    shuffled.obs.iloc[0, 0] = "0"
    assert cluster_basis(shuffled, "leiden") != basis
    shuffled = named_data.copy()
    shuffled.obs_names = ["new_identity", *named_data.obs_names[1:]]
    assert cluster_basis(shuffled, "leiden") != basis


def test_fingerprint_never_reads_expression(named_data):
    class MetadataOnly:
        obs, obs_names = named_data.obs, named_data.obs_names

        @property
        def X(self):
            raise AssertionError("Expression must not be read for an annotation fingerprint")
    assert cluster_basis(MetadataOnly(), "leiden") == cluster_basis(named_data, "leiden")


def test_memory_annotation_restores_without_a_new_matrix_checkpoint(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    checkpoint = dict(context.checkpoint_paths)
    basis = cluster_basis(named_data, "leiden")
    context.assign_cluster_name("leiden", "0", "T cells", basis)
    assert context.checkpoint_paths == checkpoint
    assert named_data.obs.scatelier_cell_type.tolist() == ["T cells"] * 6 + ["Unknown"] * 6
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.checkpoint_paths == checkpoint
    assert restored.adata.obs.scatelier_cell_type.tolist() == named_data.obs.scatelier_cell_type.tolist()
    assert annotation_names(restored.adata, restored.plugin_data, "leiden") == ({"0": "T cells"}, "current")


def test_failed_annotation_save_rolls_back_data_metadata_and_completion(tmp_path, named_data, monkeypatch):
    context = saved_context(tmp_path, named_data)
    context.completed_steps.add("s13_deg")
    before = copy.deepcopy(context.to_dict())
    obs = named_data.obs.copy()
    def unwritable():
        raise OSError("Disk is full")
    monkeypatch.setattr(context, "save_project_file", unwritable)
    with pytest.raises(OSError, match="Disk is full"):
        context.assign_cluster_name("leiden", "0", "T cells", cluster_basis(named_data, "leiden"))
    assert context.to_dict() == before
    pd.testing.assert_frame_equal(named_data.obs, obs)
    assert "scatelier_interactive_annotation" not in named_data.uns


def test_stale_window_cannot_overwrite_a_new_annotation(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    stale = AnalysisContext.load_project_file(str(tmp_path))
    basis = cluster_basis(named_data, "leiden")
    context.assign_cluster_name("leiden", "0", "T cells", basis)
    with pytest.raises(RuntimeError, match="another window"):
        stale.assign_cluster_name("leiden", "1", "B cells", basis)
    assert "scatelier_cell_type" not in stale.adata.obs
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert annotation_names(restored.adata, restored.plugin_data, "leiden")[0] == {"0": "T cells"}


def test_changed_clustering_does_not_replay_old_names_and_original_branch_survives(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    context.assign_cluster_name("leiden", "0", "T cells", cluster_basis(named_data, "leiden"))
    context.create_branch("Different clustering")
    changed = named_data.copy()
    changed.obs["leiden"] = np.tile(["0", "1"], 6)
    result = StepResult.ok(adata=changed)
    context.commit_result("s08_clustering", result)
    assert result.warnings
    assert "scatelier_cell_type" not in changed.obs
    assert context.plugin_data["interactive_annotations"]["leiden"] == {"0": "T cells"}
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert "scatelier_cell_type" not in reopened.adata.obs
    original = AnalysisContext.load_project_file(str(tmp_path), "main")
    assert original.adata.obs.scatelier_cell_type.tolist() == ["T cells"] * 6 + ["Unknown"] * 6
    assert annotation_names(reopened.adata, reopened.plugin_data, "leiden")[1] == "outdated"


def test_old_annotation_view_rejects_changed_grouping_before_saving(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    basis, revision = cluster_basis(named_data, "leiden"), context.revision
    named_data.obs.loc["cell_0", "leiden"] = "1"
    with pytest.raises(ValueError, match="Clusters changed"):
        context.assign_cluster_name("leiden", "0", "T cells", basis)
    assert context.revision == revision
    assert not context.plugin_data


def test_backed_annotation_reopens_without_expression_copy_and_source_is_unchanged(tmp_path, named_data):
    source = tmp_path / "source.h5ad"
    named_data.write_h5ad(source)
    before = hashlib.sha256(source.read_bytes()).hexdigest()
    data = BackedExpression(source)
    context = AnalysisContext(project_dir=str(tmp_path / "project"), output_dir=str(tmp_path / "project/outputs"), adata=data)
    context.save_checkpoint("loaded")
    context.save_project_file()
    context.assign_cluster_name("leiden", "0", "T cells", cluster_basis(data, "leiden"))
    assert not (tmp_path / "project/checkpoints").exists()
    reopened = AnalysisContext.load_project_file(context.project_dir)
    assert reopened.adata.obs.scatelier_cell_type.tolist() == ["T cells"] * 6 + ["Unknown"] * 6
    reopened.adata.close()
    data.close()
    assert hashlib.sha256(source.read_bytes()).hexdigest() == before


def test_legacy_names_are_preserved_but_never_assumed_to_match_current_clusters(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    context.plugin_data["interactive_annotations"] = {"leiden": {"0": "Old name"}}
    context.save_project_file()
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert "scatelier_cell_type" not in reopened.adata.obs
    assert reopened.plugin_data["interactive_annotations"]["leiden"] == {"0": "Old name"}
    assert annotation_names(reopened.adata, reopened.plugin_data, "leiden")[1] == "unverified"


def test_rename_invalidates_derived_results_but_retains_prior_names_in_history(tmp_path, named_data):
    context = saved_context(tmp_path, named_data)
    basis = cluster_basis(named_data, "leiden")
    context.assign_cluster_name("leiden", "0", "T cells", basis)
    context.mark_complete("s13_deg", {})
    context.assign_cluster_name("leiden", "0", "Reviewed T cells", basis)
    assert not context.is_complete("s13_deg")
    assert context.plugin_data["interactive_annotation_history"][-1]["previous_names"] == {"0": "T cells"}


@pytest.mark.parametrize("name", ["", " ", "x" * 161, "bad\nlabel"])
def test_invalid_cluster_name_never_changes_project(tmp_path, named_data, name):
    context = saved_context(tmp_path, named_data)
    revision = context.revision
    with pytest.raises(ValueError):
        context.assign_cluster_name("leiden", "0", name, cluster_basis(named_data, "leiden"))
    assert context.revision == revision
