"""Fresh graphs, explicit roots, disconnected cells and preserved global state."""

import copy
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy import sparse

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s16_trajectory import S18Trajectory, _log_expression, _top_variable_genes


@pytest.fixture
def data():
    rng = np.random.default_rng(42)
    counts = sparse.csr_matrix(rng.poisson(3, (60, 24)))
    lognorm = counts.astype(float).copy()
    lognorm.data = np.log1p(lognorm.data)
    adata = anndata.AnnData(X=rng.normal(size=(60, 24)),
        obs=pd.DataFrame({"cell_type": ["A"] * 20 + ["B"] * 20 + ["C"] * 20,
            "leiden": pd.Categorical([str(i // 10) for i in range(60)])}, index=[f"cell{i:03d}" for i in range(60)]),
        var=pd.DataFrame(index=[f"gene{i:02d}" for i in range(24)]), layers={"counts": counts, "lognorm": lognorm})
    x = np.linspace(0, 5, 60)
    adata.obsm["X_pca"] = np.column_stack([x, np.sin(x), np.cos(x), rng.normal(0, .03, 60)])
    adata.obsm["X_umap"] = rng.normal(size=(60, 2))
    adata.obsp["connectivities"] = sparse.eye(60, format="csr")
    adata.uns["neighbors"] = {"sentinel": "global graph must not be used or replaced"}
    adata.raw = adata.copy()
    return adata


def run(data, folder, **options):
    return S18Trajectory().run(data, {"root_celltype": "A", "n_genes_trend": 0, "n_neighbors": 8, **options}, str(folder))


def report(result):
    assert result.success, result.errors
    return json.loads(Path(result.artifacts["provenance_json"]).read_text())


@pytest.mark.parametrize("params", [
    {"root_celltype": ""}, {"annotation_col": "missing"}, {"cell_type_subset": "missing"},
    {"cell_type_subset": "A", "root_celltype": "B"}, {"root_cell_id": "missing"},
    {"root_cell_id": "cell030"}, {"method": "missing"}, {"representation": "X_umap"},
])
def test_invalid_requests_fail_without_falling_back_to_all_cells_or_an_inferred_root(data, tmp_path, params):
    before = data.obs.copy()
    result = run(data, tmp_path, **params)
    assert not result.success
    pd.testing.assert_frame_equal(data.obs, before)


def test_subset_rebuilds_graph_and_preserves_global_state_and_expression(data, tmp_path, monkeypatch):
    old_obs, old_uns = data.obs.copy(), copy.deepcopy(data.uns)
    calls = []
    neighbors = sc.pp.neighbors
    def checked(work, **options):
        calls.append(work.n_obs)
        assert not work.layers and work.raw is None and "neighbors" not in work.uns
        neighbors(work, **options)
    monkeypatch.setattr(sc.pp, "neighbors", checked)
    result = run(data, tmp_path, cell_type_subset="A")
    details = report(result)
    assert calls == [20] and details["n_cells"] == 20
    assert result.adata.X is data.X and result.adata.layers["counts"] is data.layers["counts"]
    pd.testing.assert_frame_equal(data.obs, old_obs)
    assert data.uns == old_uns and result.adata.uns["neighbors"] == old_uns["neighbors"]
    np.testing.assert_array_equal(result.adata.obsm["X_umap"], data.obsm["X_umap"])
    assert (result.adata.obsp["connectivities"] != data.obsp["connectivities"]).nnz == 0
    assert result.adata.obs.dpt_pseudotime.iloc[:20].notna().all()
    assert result.adata.obs.dpt_pseudotime.iloc[20:].isna().all()
    assert np.isnan(result.adata.obsm["X_trajectory_diffmap"][20:]).all()


def test_dpt_does_not_depend_on_paga_or_umap(data, tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("DPT must not run PAGA or UMAP")
    monkeypatch.setattr(sc.tl, "paga", forbidden)
    monkeypatch.setattr(sc.tl, "umap", forbidden)
    data.obsm.pop("X_umap")
    assert report(run(data, tmp_path))["method"] == "DPT"


def test_disconnected_cells_remain_unordered_and_match_direct_scanpy(data, tmp_path, monkeypatch):
    def disconnected(work, **options):
        block = sparse.diags([np.ones(19), np.ones(19)], [-1, 1], shape=(20, 20), format="csr")
        graph = sparse.block_diag([block] * 3, format="csr")
        work.obsp["connectivities"] = graph
        work.obsp["distances"] = graph.copy()
        work.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances", "params": {"n_neighbors": 8, "method": "umap"}}
    monkeypatch.setattr(sc.pp, "neighbors", disconnected)
    result = run(data, tmp_path)
    details = report(result)
    assert details["n_components"] == 3 and details["n_unreachable"] == 40
    assert result.adata.obs.dpt_pseudotime.iloc[:20].notna().all()
    assert result.adata.obs.dpt_pseudotime.iloc[20:].isna().all()
    assert any("40" in warning for warning in result.warnings)
    folder = Path(result.artifacts["provenance_json"]).parent
    assignments = pd.read_csv(folder / "pseudotime.csv")
    assert assignments.reachable.sum() == 20 and assignments.is_root.sum() == 1
    reference = anndata.AnnData(X=np.zeros((20, 2)), obs=pd.DataFrame(index=data.obs_names[:20]))
    graph = sparse.load_npz(folder / "graph_connectivities.npz")[:20, :20]
    reference.obsp["connectivities"] = graph
    reference.obsp["distances"] = graph.copy()
    reference.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances"}
    reference.uns["iroot"] = int(reference.obs_names.get_loc(details["root_cell_id"]))
    sc.tl.diffmap(reference, n_comps=details["diffmap_components"], random_state=0)
    sc.tl.dpt(reference, n_dcs=details["dpt_n_dcs"], n_branchings=0)
    np.testing.assert_allclose(reference.obs.dpt_pseudotime, result.adata.obs.dpt_pseudotime.iloc[:20], atol=1e-7)


def test_explicit_root_id_and_representative_policy_are_recorded(data, tmp_path):
    first = report(run(data, tmp_path / "first", root_cell_id="cell003"))
    assert first["root_cell_id"] == "cell003"
    a = report(run(data, tmp_path / "a"))
    b = report(run(data[::-1].copy(), tmp_path / "b"))
    assert a["root_cell_id"] == b["root_cell_id"]


def test_subcluster_root_can_be_selected_within_a_broad_population(data, tmp_path):
    details = report(run(data, tmp_path, cell_type_subset="A", root_group_col="leiden", root_celltype="1"))
    assert details["root_group_column"] == "leiden"
    assert data.obs.loc[details["root_cell_id"], "leiden"] == "1"
    assert details["n_cells"] == 20


def test_root_id_must_agree_with_the_separate_root_grouping(data, tmp_path):
    result = run(data, tmp_path, cell_type_subset="A", root_group_col="leiden", root_celltype="1", root_cell_id="cell003")
    assert not result.success


def test_paga_is_a_separate_undirected_result_and_removes_old_pseudotime(data, tmp_path):
    dpt = run(data, tmp_path / "dpt")
    assert dpt.success, dpt.errors
    result = run(dpt.adata, tmp_path / "paga", method="PAGA", cell_type_subset="A", paga_groups="leiden")
    details = report(result)
    assert details["groups"] == ["0", "1"]
    assert "dpt_pseudotime" not in result.adata.obs and "X_trajectory_diffmap" not in result.adata.obsm
    assert "dpt_pseudotime" in dpt.adata.obs
    assert "trajectory_paga" in result.adata.uns and "paga" not in result.adata.uns
    assert result.metrics["n_groups"] == 2 and "n_reachable" not in result.metrics
    assert all("pseudotime.csv" not in path for path in result.artifacts["tables"])
    with_groups = run(data, tmp_path / "invalid", method="PAGA", cell_type_subset="A")
    assert not with_groups.success


def test_trends_use_unscaled_expression_keep_requested_genes_and_actual_time(data, tmp_path):
    result = run(data, tmp_path, n_genes_trend=24)
    details = report(result)
    assert details["trends"]["source"] == "lognorm"
    folder = Path(result.artifacts["provenance_json"]).parent
    trends = pd.read_csv(folder / "trend_expression.csv.gz", index_col="cell_id")
    genes = pd.read_csv(folder / "trend_genes.csv").feature_id.tolist()
    assert len(genes) == 24 and len(list(folder.glob("Gene_Trends_*.pdf"))) == 2
    np.testing.assert_allclose(trends[genes], data.layers["lognorm"][:, data.var_names.get_indexer(genes)].toarray(), rtol=1e-6)
    np.testing.assert_allclose(trends.pseudotime, result.adata.obs.dpt_pseudotime)


def test_sparse_variable_gene_selection_never_densifies_the_full_transcriptome(data, monkeypatch):
    expression, _ = _log_expression(data, np.ones(data.n_obs, bool))
    def forbidden(*args, **kwargs):
        raise AssertionError("Full expression must remain sparse")
    monkeypatch.setattr(sparse.csr_matrix, "toarray", forbidden)
    assert len(_top_variable_genes(expression, 5)) == 5


def test_invalid_trend_scale_warns_instead_of_plotting_scaled_residuals(data, tmp_path):
    data.layers.clear()
    result = run(data, tmp_path, n_genes_trend=4)
    details = report(result)
    assert "trends" not in details and any("Gene trends" in warning for warning in result.warnings)
    assert not any("Gene_Trends" in path for path in result.artifacts["figures"])


def test_missing_representation_fits_subset_pca_without_replacing_global_embeddings(data, tmp_path):
    data.obsm.pop("X_pca")
    details = report(run(data, tmp_path, cell_type_subset="A"))
    assert details["effective_graph"]["representation"] == "subset_PCA"
    assert "X_pca" not in data.obsm


def test_failed_plot_preserves_input_and_previous_run_files(data, tmp_path, monkeypatch):
    result = run(data, tmp_path)
    old = Path(result.artifacts["provenance_json"]).read_bytes()
    before = data.obs.copy()
    def fail(*args):
        raise OSError("Simulated plot write failure")
    monkeypatch.setattr(S18Trajectory, "_save_figure", fail)
    failed = run(data, tmp_path)
    assert not failed.success
    pd.testing.assert_frame_equal(data.obs, before)
    assert Path(result.artifacts["provenance_json"]).read_bytes() == old


def test_checkpoint_roundtrip_restores_only_owned_local_results(data, tmp_path):
    result = run(data, tmp_path / "outputs")
    assert result.success, result.errors
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data)
    context.commit_result("s16_trajectory", result)
    loaded = AnalysisContext.load_project_file(str(tmp_path))
    assert loaded.is_complete("s16_trajectory")
    np.testing.assert_allclose(loaded.adata.obs.dpt_pseudotime, result.adata.obs.dpt_pseudotime)
    np.testing.assert_allclose(loaded.adata.obsm["X_umap"], data.obsm["X_umap"])


def test_backed_mode_is_rejected_without_reading_expression(tmp_path):
    class Backed:
        isbacked = True
        @property
        def X(self):
            raise AssertionError("Backed expression must not be touched")
    assert not run(Backed(), tmp_path).success


def test_preflight_requests_an_explicit_root_before_starting_a_worker(data):
    from scatelier.engine.preflight import check_module_ready
    context = AnalysisContext(adata=data)
    assert not check_module_ready(S18Trajectory(), context, {}).ready
    assert check_module_ready(S18Trajectory(), context, {"root_celltype": "A"}).ready
    assert check_module_ready(S18Trajectory(), context, {"method": "PAGA"}).ready


def test_imported_custom_labels_do_not_require_fake_automated_annotation(data):
    from scatelier.engine.preflight import check_module_ready
    data.obs = data.obs[["cell_type"]].rename(columns={"cell_type": "reviewed_state"})
    context = AnalysisContext(adata=data)
    ready = check_module_ready(S18Trajectory(), context, {"annotation_col": "reviewed_state", "root_celltype": "A"})
    assert ready.ready and not context.completed_steps
