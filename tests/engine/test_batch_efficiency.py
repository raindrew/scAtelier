"""One PCA basis per run, exact dimension selection, and source preservation."""

from types import SimpleNamespace

import anndata
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.modules import s07_batch as module


def test_direct_clustering_requires_normalization_and_one_complete_library():
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
    from scatelier.engine.preflight import check_module_ready
    data = anndata.AnnData(np.ones((4, 5)))
    step = S08ClusteringUMAP()
    ctx = AnalysisContext(adata=data, completed_steps={"s01_load"})
    assert step.required_steps(data) == ["s07_batch"]
    data.obs["sample"] = "one"
    assert check_module_ready(step, ctx).missing_dependencies == ["s05_normalize"]
    ctx.completed_steps.add("s05_normalize")
    assert check_module_ready(step, ctx).ready
    data.uns["scatelier_batch"] = {"correction_performed": True}
    assert step.required_steps(data) == ["s07_batch"]
    del data.uns["scatelier_batch"]
    for labels in (["A", "B"] * 2, ["A", None] * 2, ["unknown"] * 4):
        data.obs["library_id"] = labels
        assert step.required_steps(data) == ["s07_batch"]
    del data.obs["library_id"]
    data.uns["scatelier_doublets"] = {"batch_key": "pool"}
    data.obs["pool"] = ["A", "B"] * 2
    assert check_module_ready(step, ctx).missing_dependencies == ["s07_batch"]


@pytest.mark.parametrize("enabled", [True, False])
def test_unneeded_correction_skips_pca_and_umap_and_clears_stale_correction(tmp_path, monkeypatch, enabled):
    data = anndata.AnnData(sparse.eye(8, format="csr"),
                          obs=pd.DataFrame({"sample": ["one"] * 8}, index=[f"c{i}" for i in range(8)]))
    data.obsm["X_harmony"] = np.ones((8, 3))
    data.obsm["X_umap"] = np.ones((8, 2))
    data.obsp["connectivities"] = sparse.eye(8, format="csr")
    data.uns["neighbors"] = {"params": {"bbknn": {}}}
    monkeypatch.setattr(module, "_pca_working_view", lambda *a: pytest.fail("Skipped correction must not fit PCA"))
    monkeypatch.setattr(module.sc.tl, "umap", lambda *a, **k: pytest.fail("Skipped correction must not fit UMAP"))
    result = module.S07BatchCorrection().run(data, {"batch_enabled": enabled}, str(tmp_path))
    assert result.success and result.status == "skipped"
    assert not result.artifacts["correction_performed"]
    assert not result.artifacts["figures"]
    assert result.artifacts["neighbor_search_backend"] == "not_run"
    assert "X_harmony" not in result.adata.obsm and "X_umap" not in result.adata.obsm
    assert "connectivities" not in result.adata.obsp and "neighbors" not in result.adata.uns
    assert "X_harmony" in data.obsm and "X_umap" in data.obsm
    np.testing.assert_array_equal(result.adata.X.toarray(), data.X.toarray())
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
    from scatelier.engine.preflight import check_module_ready
    context = AnalysisContext(adata=result.adata, completed_steps={"s01_load", "s05_normalize"})
    context.record_step_result("s07_batch", result)
    assert not context.is_complete("s07_batch")
    assert context.step_status("s07_batch") == "skipped"
    ready = check_module_ready(S08ClusteringUMAP(), context)
    assert ready.ready, ready.errors


def test_harmony_uses_prepared_pca_once_and_honors_both_dimension_bounds(tmp_path, monkeypatch):
    import harmonypy
    data = anndata.AnnData(np.ones((40, 12)), obs=pd.DataFrame({"sample": ["A", "B"] * 20}, index=[f"c{i}" for i in range(40)]))
    pca = np.random.default_rng(4).normal(size=(40, 5))
    calls, received = [], []

    def prepare(work, hvg_number, n_pcs, random_seed=0):
        calls.append(random_seed)
        work.obsm["X_pca"] = pca.copy()
        return work, 5

    def neighbors(work, **kwargs):
        work.obsp["connectivities"] = sparse.eye(work.n_obs, format="csr")
        work.obsp["distances"] = sparse.eye(work.n_obs, format="csr")
        work.uns["neighbors"] = {}

    def harmony(coordinates, *args, **kwargs):
        received.append(coordinates.copy())
        return SimpleNamespace(Z_corr=coordinates + 1)

    monkeypatch.setattr(module, "_pca_working_view", prepare)
    monkeypatch.setattr(module.sc.pp, "neighbors", neighbors)
    monkeypatch.setattr(module.sc.tl, "umap", lambda work, **kwargs: work.obsm.__setitem__("X_umap", np.zeros((work.n_obs, 2))))
    monkeypatch.setattr(module.sc.pl, "umap", lambda *args, **kwargs: plt.figure())
    monkeypatch.setattr(harmonypy, "run_harmony", harmony)
    result = module.S07BatchCorrection().run(data, {"dims": "2:4", "n_pcs": 5, "random_seed": 9}, str(tmp_path))
    assert result.success, result.errors
    assert calls == [9]
    np.testing.assert_array_equal(received[0], pca[:, 1:4])
    np.testing.assert_array_equal(result.adata.obsm["X_pca_batch"], pca[:, 1:4])
    assert result.adata.uns["scatelier_batch"]["dimensions_used"] == [1, 2, 3]
    assert result.artifacts["integration_features"] == 12
    assert len(result.artifacts["features_sha256"]) == 64
    assert result.artifacts["features_sha256"] == result.adata.uns["scatelier_batch"]["features_sha256"]
    assert "scatelier_uncorrected_connectivities" in result.adata.obsp
    assert "X_pca" not in data.obsm
    np.testing.assert_array_equal(data.X, np.ones((40, 12)))


def test_working_pca_does_not_copy_full_raw_or_expression_layers(monkeypatch):
    values = np.log1p(np.random.default_rng(2).poisson(2, (40, 50))).astype(np.float32)
    data = anndata.AnnData(sparse.csr_matrix(values))
    data.layers["lognorm"] = data.X.copy()
    data.layers["counts"] = sparse.csr_matrix(np.expm1(values).round())
    data.raw = data.copy()
    monkeypatch.setattr(data, "copy", lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("full copy")))
    work, pcs = module._pca_working_view(data, 15, 5)
    assert pcs == 5 and "X_pca" in data.obsm
    # AnnData 0.14 also exposes X under a None key. It must not be a copy.
    assert not (set(work.layers) - {None}) and work.raw is None
    if None in work.layers:
        assert work.layers[None] is work.X
    np.testing.assert_array_equal(data.X.toarray(), values)
    assert data.n_vars == 50


def test_invalid_dimensions_and_missing_batch_labels_fail_before_correction(tmp_path):
    data = anndata.AnnData(np.ones((8, 5)), obs=pd.DataFrame({"sample": ["A", "B"] * 4}, index=[f"c{i}" for i in range(8)]))
    for dims in ("bad", "5:1", "0:3"):
        result = module.S07BatchCorrection().run(data, {"dims": dims}, str(tmp_path))
        assert not result.success and "ascending" in result.errors[0]
    data.obs.loc["c0", "sample"] = None
    result = module.S07BatchCorrection().run(data, {}, str(tmp_path))
    assert not result.success and "nonempty batch" in result.errors[0]


def test_bbknn_uses_validated_search_and_matches_direct_exact_backend(monkeypatch):
    bbknn = pytest.importorskip("bbknn")
    rng = np.random.default_rng(10)
    data = anndata.AnnData(np.zeros((120, 3)), obs=pd.DataFrame({"sample": ["A", "B"] * 60}, index=[f"c{i}" for i in range(120)]))
    data.obsm["X_pca_batch"] = rng.normal(size=(120, 4))
    reference = data.copy()
    bbknn.bbknn(reference, batch_key="sample", n_pcs=4, use_rep="X_pca_batch", computation="cKDTree")
    monkeypatch.setattr(module.sc.tl, "umap", lambda work, **kwargs: None)
    result = module.S07BatchCorrection()._run_bbknn(data, "sample", 3, 4, list(range(4)))
    graph = result.obsp["connectivities"]
    assert result.uns["neighbors"]["params"]["bbknn"]["computation"] == "cKDTree"
    assert (graph != reference.obsp["connectivities"]).nnz == 0
    assert graph.data.max() <= 1 + 1e-5 and graph.nnz > 120 * 2


def test_invalid_bbknn_weights_are_rejected_before_umap(monkeypatch):
    bbknn = pytest.importorskip("bbknn")
    data = anndata.AnnData(np.zeros((8, 3)))
    data.obsm["X_pca_batch"] = np.ones((8, 3))
    monkeypatch.setattr(bbknn, "bbknn", lambda work, **kwargs: work.obsp.__setitem__("connectivities", sparse.eye(8, format="csr") * 3))
    monkeypatch.setattr(module.sc.tl, "umap", lambda *args, **kwargs: pytest.fail("Invalid graph must not reach UMAP"))
    with pytest.raises(ValueError, match="invalid fuzzy graph"):
        module.S07BatchCorrection()._run_bbknn(data, "sample", 3, 3, [0, 1, 2])


def test_old_corrupted_bbknn_graph_cannot_reach_clustering(tmp_path, monkeypatch):
    from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
    data = anndata.AnnData(np.zeros((8, 3)))
    data.obsp["connectivities"] = sparse.eye(8, format="csr") * 3
    data.uns["neighbors"] = {}
    data.uns["scatelier_batch"] = {"batch_method": "BBKNN", "correction_performed": True}
    monkeypatch.setattr(module.sc.tl, "leiden", lambda *args, **kwargs: pytest.fail("Invalid stored graph must not reach Leiden"))
    result = S08ClusteringUMAP().run(data, output_dir=str(tmp_path))
    assert not result.success and "old Annoy" in result.errors[0]
