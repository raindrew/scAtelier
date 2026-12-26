"""Reruns discard stale calculations, preserving inputs and rollback recovery."""

from pathlib import Path
import zipfile

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s05_normalize import S05NormalizeHVG
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
from scatelier.engine.modules.s19_export import S19Export
from scatelier.engine.shared.annotation_state import apply_annotation_names, cluster_basis


@pytest.fixture(autouse=True)
def english_messages(monkeypatch):
    from scatelier.engine.shared import i18n
    monkeypatch.setattr(i18n, "_current_language", "en")


def populated(data):
    data = data.copy()
    data.layers["counts"] = data.X.copy()
    data.obs["leiden"] = pd.Categorical([str(i % 2) for i in range(data.n_obs)])
    data.obs["author_cell_type"] = "Author labels"
    data.obs["cell_type"] = "Old prediction"
    data.obs["phase"] = "S"
    data.obs["score_owned"] = 1.
    data.obs["score_external"] = 2.
    data.obs["dpt_pseudotime"] = .5
    data.obs["leiden_sub_T"] = "0"
    data.obs["subtype_sub_T"] = "Old subtype"
    data.obs["cell_type_fine"] = "Old fine type"
    for key in ("X_pca", "X_harmony", "X_pca_batch", "X_umap", "X_tsne", "X_trajectory_diffmap", "X_umap_leiden_sub_T", "X_author"):
        data.obsm[key] = np.ones((data.n_obs, 2))
    data.varm["PCs"] = np.ones((data.n_vars, 2))
    for key in ("connectivities", "distances", "scatelier_uncorrected_connectivities", "author_graph"):
        data.obsp[key] = sparse.eye(data.n_obs, format="csr")
    for key in ("rank_genes_groups", "scatelier_marker_top", "scatelier_marker_settings", "pca", "neighbors", "umap", "tsne", "leiden"):
        data.uns[key] = {"old": True}
    data.uns["scatelier_batch"] = {"batch_method": "Harmony", "correction_performed": True}
    data.uns["scatelier_annotation"] = {"method": "marker_based"}
    data.uns["scatelier_marker_basis"] = cluster_basis(data, "leiden")
    data.uns["scatelier_cell_cycle_resource"] = "owned"
    data.uns["scatelier_module_scoring"] = {"score_columns": np.array(["score_owned"])}
    data.uns["scatelier_subclusters"] = {"leiden_sub_T": {"embedding_key": "X_umap_leiden_sub_T"}}
    data.uns["trajectory"] = {"provenance_json": "old.json"}
    data.uns["trajectory_paga"] = {"old": True}
    basis = cluster_basis(data, "leiden")
    apply_annotation_names(data, {"0": "Reviewed T"}, basis)
    plugin = {"interactive_annotations": {"leiden": {"0": "Reviewed T"}},
              "interactive_annotation_bases": {"leiden": basis}, "interactive_annotation_key": "leiden"}
    return AnalysisContext(adata=data, plugin_data=plugin)


def test_normalization_commit_discards_stale_data_and_preserves_independent_inputs(mini_adata):
    context = populated(mini_adata)
    data = context.adata
    context.commit_result("s05_normalize", StepResult.ok(adata=data), persist=False)
    assert set(data.obsm) == {"X_author"}
    assert set(data.obsp) == {"author_graph"}
    assert "PCs" not in data.varm
    assert "counts" in data.layers
    assert not {"leiden", "cell_type", "phase", "score_owned", "dpt_pseudotime", "leiden_sub_T", "cell_type_fine", "scatelier_cell_type"} & set(data.obs)
    assert data.obs["author_cell_type"].eq("Author labels").all()
    assert data.obs["score_external"].eq(2).all()
    assert "scatelier_batch" not in data.uns
    assert "rank_genes_groups" not in data.uns
    assert context.plugin_data["interactive_annotations"]["leiden"]["0"] == "Reviewed T"


@pytest.mark.parametrize("module_id", ["s02_qc", "s02_ambient", "s03_doublets", "s04_filter", "s06_cell_cycle"])
def test_upstream_reruns_invalidate_representations(mini_adata, module_id):
    context = populated(mini_adata)
    context.mark_complete("s08_clustering", {})
    context.commit_result(module_id, StepResult.ok(adata=context.adata), persist=False)
    assert "X_pca" not in context.adata.obsm
    assert "scatelier_batch" not in context.adata.uns
    assert "leiden" not in context.adata.obs
    assert not context.is_complete("s08_clustering")


def test_batch_commit_preserves_fresh_correction_graph_but_not_old_labels(mini_adata):
    context = populated(mini_adata)
    data = context.adata
    graph, harmony, preview = data.obsp["connectivities"], data.obsm["X_harmony"], data.obsm["X_umap"]
    context.commit_result("s07_batch", StepResult.ok(adata=data), persist=False)
    assert data.obsp["connectivities"] is graph
    assert data.obsm["X_harmony"] is harmony
    assert data.obsm["X_umap"] is preview
    assert "leiden" not in data.obs and "X_tsne" not in data.obsm
    assert "cell_type" not in data.obs and "scatelier_subclusters" not in data.uns


def test_new_clustering_preserves_current_fields_and_restores_matching_reviewed_names(mini_adata):
    context = populated(mini_adata)
    data = context.adata
    context.commit_result("s08_clustering", StepResult.ok(adata=data), persist=False)
    assert "leiden" in data.obs and "X_umap" in data.obsm
    assert "cell_type" not in data.obs and "rank_genes_groups" not in data.uns
    assert "scatelier_cell_type" in data.obs
    assert data.obs.loc[data.obs.leiden == "0", "scatelier_cell_type"].eq("Reviewed T").all()


def test_imported_labels_survive_without_app_ownership_and_new_load_does_not_apply_old_names(mini_adata):
    context = populated(mini_adata)
    data = context.adata
    data.uns.pop("scatelier_annotation")
    context.record_step_failure("s10_annotation", "Unavailable optional model")
    context.commit_result("s08_clustering", StepResult.ok(adata=data), persist=False)
    assert data.obs["cell_type"].eq("Old prediction").all()
    data.obs.drop(columns="scatelier_cell_type", inplace=True)
    context.commit_result("s01_load", StepResult.ok(adata=data), persist=False)
    assert "scatelier_cell_type" not in data.obs
    assert "interactive_annotations" not in context.plugin_data


def test_failed_result_does_not_delete_last_valid_metadata(mini_adata):
    context = populated(mini_adata)
    graph = context.adata.obsp["connectivities"]
    context.commit_result("s05_normalize", StepResult.fail(["bad parameters"]), persist=False)
    assert context.adata.obsp["connectivities"] is graph
    assert "leiden" in context.adata.obs


def test_failed_manifest_save_restores_removed_fields_and_disk_checkpoint(tmp_path, mini_adata, monkeypatch):
    context = populated(mini_adata)
    context.project_dir = str(tmp_path)
    context.commit_result("s18_knk", StepResult.ok(adata=context.adata))
    original = (tmp_path / "project.scatelier").read_bytes()
    graph, coords = context.adata.obsp["connectivities"], context.adata.obsm["X_umap"]
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        context.commit_result("s05_normalize", StepResult.ok(adata=context.adata))
    assert context.adata.obsp["connectivities"] is graph
    assert context.adata.obsm["X_umap"] is coords
    assert "leiden" in context.adata.obs
    assert (tmp_path / "project.scatelier").read_bytes() == original
    assert len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1
    assert "X_umap" in AnalysisContext.load_project_file(str(tmp_path)).adata.obsm


def test_cleanup_is_saved_even_if_module_returned_a_metadata_only_result(tmp_path, mini_adata):
    context = populated(mini_adata)
    context.project_dir = str(tmp_path)
    context.commit_result("s18_knk", StepResult.ok(adata=context.adata))
    context.commit_result("s05_normalize", StepResult.ok(data_changed=False))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert "X_umap" not in restored.adata.obsm and "leiden" not in restored.adata.obs


def test_export_after_rerun_omits_stale_labels_coordinates_and_result_files(tmp_path, mini_adata):
    context = populated(mini_adata)
    context.project_dir = str(tmp_path)
    context.output_dir = str(tmp_path / "outputs")
    directory = Path(context.output_dir) / "09-markers"
    directory.mkdir(parents=True)
    old = directory / "old.csv"
    old.write_text("old,markers\n", encoding="ascii")
    context.record_step_result("s09_markers", StepResult.ok(artifacts={"tables": [str(old)]}))
    context.commit_result("s05_normalize", StepResult.ok(adata=context.adata))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    exported = restored.execute_module(S19Export())
    assert exported.success, exported.errors
    with zipfile.ZipFile(exported.artifacts["archive"]) as bundle:
        assert not any("old.csv" in key or "umap" in key.lower() for key in bundle.namelist())
        metadata = pd.read_csv(bundle.open("metadata/cells.csv"), index_col=0)
        assert "cell_type" not in metadata and "leiden" not in metadata
        assert "author_cell_type" in metadata
    assert old.exists(), "Old outputs are not deleted from the user's project"


def test_normalization_rerun_is_count_based_and_does_not_copy_old_embedding_to_raw(tmp_path, mini_adata):
    context = populated(mini_adata)
    context.output_dir = str(tmp_path)
    counts = context.adata.layers["counts"].copy()
    first = context.execute_module(S05NormalizeHVG(), {"n_hvg": 40, "target_sum": 10000}, persist=False)
    assert first.success, first.errors
    second = context.execute_module(S05NormalizeHVG(), {"n_hvg": 20, "target_sum": 20000}, persist=False)
    assert second.success, second.errors
    np.testing.assert_allclose(context.adata.X, np.log1p(counts / counts.sum(axis=1, keepdims=True) * 20000), atol=1e-5)
    np.testing.assert_array_equal(context.adata.raw.X, counts)
    assert not context.adata.raw.varm
    assert "X_pca" not in context.adata.obsm


def test_uncorrected_clustering_refits_pca_to_current_hvgs_and_pc_request(tmp_path, mini_adata):
    data = mini_adata.copy()
    data.obsm["X_pca"] = np.full((data.n_obs, 2), 999.)
    data.var["highly_variable"] = np.arange(data.n_vars) < 8
    result = S08ClusteringUMAP().run(data, {"n_pcs": 12, "n_neighbors": 5}, str(tmp_path))
    assert result.success, result.errors
    assert data.obsm["X_pca"].shape[1] == 7
    assert data.obsm["X_pca"].dtype == np.float64
    assert data.varm["PCs"].shape == (data.n_vars, 7)
    assert not np.any(data.varm["PCs"][8:])
    assert result.artifacts["neighbor_search"] == "sklearn_exact"
    assert not np.all(data.obsm["X_pca"] == 999.)
    assert result.warnings and "7 available" in result.warnings[0]
    assert np.isfinite(data.obsm["X_umap"]).all()


@pytest.mark.parametrize("method", ["Harmony", "BBKNN"])
def test_missing_corrected_representation_never_silently_falls_back(tmp_path, mini_adata, method):
    mini_adata.uns["scatelier_batch"] = {"batch_method": method, "correction_performed": True}
    result = S08ClusteringUMAP().run(mini_adata, output_dir=str(tmp_path))
    assert not result.success and "not substituted" in str(result.errors)
    assert "X_pca" not in mini_adata.obsm


def test_any_analysis_rerun_marks_previous_export_as_outdated(mini_adata):
    context = AnalysisContext(adata=mini_adata)
    context.record_step_result("s19_export", StepResult.ok(data_changed=False))
    context.commit_result("s11_modules", StepResult.ok(adata=mini_adata), persist=False)
    assert context.step_status("s19_export") == "pending"
    assert "s19_export" not in context.step_results


@pytest.mark.parametrize("method", ["Harmony", "BBKNN"])
@pytest.mark.parametrize("numpy_flag", [False, True])
def test_saved_corrected_data_reuses_the_actual_backend_after_reopening(tmp_path, mini_adata, monkeypatch, method, numpy_flag):
    import scanpy as sc

    data = mini_adata.copy()
    data.uns["scatelier_batch"] = {"batch_method": method, "correction_performed": True}
    data.obsm["X_harmony"] = np.random.default_rng(5).normal(size=(data.n_obs, 4))
    data.uns["neighbors"] = {}
    data.obsp["connectivities"] = sparse.eye(data.n_obs, format="csr")
    path = tmp_path / "corrected.h5ad"
    data.write_h5ad(path)
    data = anndata.read_h5ad(path)
    assert data.uns["scatelier_batch"]["correction_performed"]
    if numpy_flag:
        data.uns["scatelier_batch"]["correction_performed"] = np.bool_(True)
    used = []
    monkeypatch.setattr(sc.tl, "pca", lambda *a, **k: pytest.fail("Corrected data must not refit uncorrected PCA"))
    monkeypatch.setattr(sc.pp, "neighbors", lambda *a, **k: used.append(k["use_rep"]))
    monkeypatch.setattr(sc.tl, "leiden", lambda adata, **k: adata.obs.__setitem__("leiden", pd.Categorical(["0"] * adata.n_obs)))
    monkeypatch.setattr(sc.tl, "umap", lambda adata, **k: adata.obsm.__setitem__("X_umap", adata.obsm["X_harmony"][:, :2]))
    result = S08ClusteringUMAP().run(data, output_dir=str(tmp_path))
    assert result.success, result.errors
    assert used == (["X_harmony"] if method == "Harmony" else [])
    assert result.artifacts["neighbor_graph"] == ("X_harmony" if method == "Harmony" else "BBKNN")


def test_saved_skipped_correction_remains_ready_after_reopening(tmp_path, mini_adata):
    mini_adata.uns["scatelier_batch"] = {"correction_performed": False}
    path = tmp_path / "skipped.h5ad"
    mini_adata.write_h5ad(path)
    data = anndata.read_h5ad(path)
    assert S08ClusteringUMAP().required_steps(data) == ["s05_normalize"]


def test_missing_correction_message_is_localized(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.shared import i18n
    monkeypatch.setattr(i18n, "_current_language", "zh")
    mini_adata.uns["scatelier_batch"] = {"correction_performed": True, "batch_method": "Harmony"}
    result = S08ClusteringUMAP().run(mini_adata, output_dir=str(tmp_path))
    assert not result.success
    assert result.errors == [i18n.t("The saved batch-corrected representation or graph is missing. Rerun Batch Correction; uncorrected PCA was not substituted.")]
    assert not result.errors[0].startswith("The saved")
