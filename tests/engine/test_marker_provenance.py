"""Marker evidence has exact group membership, gene scope and real FDR filtering."""

import copy
import json

import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy import sparse

from scatelier.engine.modules.s09_markers import S09MarkerGenes, _marker_order
from scatelier.engine.shared.annotation_state import markers_are_current


@pytest.mark.parametrize("column,absolute", [("scores", True), ("scores", False), ("logfoldchanges", True)])
def test_marker_ties_have_stable_feature_order(column, absolute):
    frame = pd.DataFrame({"group": ["A"] * 3, "names": ["ZZ", "AA", "B"],
                          column: [-2 if absolute else 2, 2, 3]})
    for order in [frame, frame.iloc[::-1]]:
        assert _marker_order(order, column, absolute).names.tolist() == ["B", "AA", "ZZ"]
    assert frame.names.tolist() == ["ZZ", "AA", "B"]


@pytest.mark.parametrize("convert", [np.asarray, sparse.csr_matrix, sparse.csc_matrix])
def test_ranking_uses_full_library_proportions_and_preserves_external_data(convert):
    counts = np.array([[1, 1, 1], [2, 1, 3], [0, 0, 0], [3, 0, 2]], dtype=np.float32)
    data = anndata.AnnData(convert(counts))
    data.layers["counts"] = data.X.copy()
    data.uns["scatelier_normalization"] = {"target_sum": 10000.0}
    expected = np.log1p(counts.astype(float) / np.maximum(counts.sum(axis=1, keepdims=True), 1) * 10000)
    logged = expected.astype(np.float32)
    logged[1, 0] = np.nextafter(logged[1, 0], np.float32(0))
    data.layers["lognorm"] = convert(logged)
    selected = np.array([True, True, False])
    work = S09MarkerGenes._working_data(data, selected)
    assert work.X.dtype == np.float64 and work.X[0, 0] == work.X[1, 0]
    np.testing.assert_allclose(work.to_df().values, expected[:, :2], rtol=1e-14)
    np.testing.assert_array_equal(data.to_df(layer="lognorm"), logged)
    np.testing.assert_array_equal(data.to_df(layer="counts"), counts)
    data.layers["lognorm"] = convert(logged * .5)
    fallback = S09MarkerGenes._working_data(data, selected)
    assert fallback.uns["scatelier_ranking_input"] == "stored"
    np.testing.assert_array_equal(fallback.to_df().values, logged[:, :2] * .5)


@pytest.fixture
def marker_data():
    rng = np.random.default_rng(18)
    counts = rng.poisson(1, (40, 20)).astype(np.float32)
    counts[:20, 0] += 12
    counts[20:, 1] += 12
    data = anndata.AnnData(sparse.csr_matrix(np.log1p(counts)),
        obs=pd.DataFrame({"leiden": ["A"] * 20 + ["B"] * 20}, index=[f"cell_{i}" for i in range(40)]),
        var=pd.DataFrame({"gene_symbols": [f"SYMBOL{i}" for i in range(20)],
                          "highly_variable": [True] * 5 + [False] * 15}, index=[f"gene_{i}" for i in range(20)]))
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["lognorm"] = data.X.copy()
    data.raw = data.copy()
    return data


def test_hvg_markers_are_saved_back_with_matching_direct_scanpy_values(tmp_path, marker_data):
    params = {"max_marker_genes": 6, "min_pct": 0, "logfc_threshold": .2, "filter_genes": False}
    reference = anndata.AnnData(X=marker_data.layers["lognorm"][:, :5].copy(),
        obs=marker_data.obs.copy(), var=marker_data.var.iloc[:5].copy())
    sc.tl.rank_genes_groups(reference, groupby="leiden", method="wilcoxon", use_raw=False,
        tie_correct=True, pts=True, rankby_abs=False, corr_method="benjamini-hochberg")
    expected = sc.get.rank_genes_groups_df(reference, group=None)
    result = S09MarkerGenes().run(marker_data, params, str(tmp_path))
    assert result.success, result.errors
    assert result.artifacts["gene_scope"] == "highly_variable"
    assert markers_are_current(marker_data, "leiden")
    ranked = pd.read_csv(tmp_path / "09-markers/ranked_markers.csv")
    expected = expected.sort_values(["group", "scores", "names"], ascending=[True, False, True])
    assert ranked.names.tolist() == expected.names.tolist()
    for key in ("scores", "logfoldchanges", "pvals", "pvals_adj"):
        np.testing.assert_allclose(ranked[key], expected[key], rtol=1e-6, atol=1e-12)
    assert set(ranked.names) == set(marker_data.var_names[:5])
    filtered = pd.read_csv(tmp_path / "09-markers/all_markers.csv")
    assert not filtered.empty and filtered.pvals_adj.le(.05).all()
    assert filtered.logfoldchanges.ge(.2).all()
    assert len(filtered) == result.metrics["n_markers"]
    provenance = json.loads((tmp_path / "09-markers/marker_provenance.json").read_text())
    assert provenance["settings"]["tested_genes"] == 5
    assert provenance["settings"]["ranked_markers_order"] == "score_desc"
    checkpoint = tmp_path / "markers.h5ad"
    marker_data.write_h5ad(checkpoint)
    restored = anndata.read_h5ad(checkpoint)
    assert markers_are_current(restored, "leiden")
    pd.testing.assert_frame_equal(restored.uns["scatelier_marker_top"], marker_data.uns["scatelier_marker_top"], check_index_type=False)


def test_two_sided_markers_keep_negative_fold_changes_and_positive_only_does_not(tmp_path, marker_data):
    both = S09MarkerGenes().run(marker_data, {"only_pos": False, "min_pct": 0, "logfc_threshold": .5}, str(tmp_path / "both"))
    assert both.success
    table = pd.read_csv(tmp_path / "both/09-markers/all_markers.csv")
    assert (table.logfoldchanges < -.5).any() and (table.logfoldchanges > .5).any()
    assert table.pvals_adj.le(.05).all()
    positive = S09MarkerGenes().run(marker_data, {"only_pos": True, "min_pct": 0, "logfc_threshold": .5}, str(tmp_path / "positive"))
    assert positive.success
    assert pd.read_csv(tmp_path / "positive/09-markers/all_markers.csv").logfoldchanges.ge(.5).all()


@pytest.mark.parametrize("column, expected", [
    (None, [0, 1, 2]), ("highly_variable_rank", [1, 3, 4]), ("dispersions_norm", [0, 2, 4]),
])
def test_marker_cap_is_stable_and_does_not_modify_hvg_flags(marker_data, column, expected):
    if column:
        marker_data.var[column] = [5, 1, 4, 2, 3] + [np.nan] * 15
    before = marker_data.var.copy()
    work, count, scope = S09MarkerGenes()._select_marker_genes(marker_data, "auto_hvg", 3)
    assert count == work.n_vars == 3 and scope == "highly_variable"
    assert work.var_names.tolist() == marker_data.var_names[expected].tolist()
    pd.testing.assert_frame_equal(marker_data.var, before)


def test_marker_working_object_does_not_duplicate_raw_or_unused_layers(marker_data):
    work, genes, scope = S09MarkerGenes()._select_marker_genes(marker_data, "auto_hvg", 6)
    assert genes == 5 and scope == "highly_variable"
    assert work.raw is None
    assert set(work.layers) - {None} == {"lognorm"}
    if None in work.layers:
        assert work.layers[None] is work.X
    assert work.n_vars == 5 and marker_data.n_vars == 20
    np.testing.assert_array_equal(marker_data.X.toarray(), marker_data.raw.X.toarray())


def test_failed_ranking_does_not_overwrite_prior_marker_metadata(tmp_path, marker_data, monkeypatch):
    marker_data.uns["rank_genes_groups"] = {"old": "preserved"}
    snapshot = copy.deepcopy(marker_data.uns)
    def fail(*args, **kwargs):
        raise RuntimeError("Backend failed before completing ranking")
    monkeypatch.setattr(sc.tl, "rank_genes_groups", fail)
    with pytest.raises(RuntimeError, match="Backend failed"):
        S09MarkerGenes().run(marker_data, {}, str(tmp_path))
    assert marker_data.uns == snapshot


def test_single_cluster_clears_old_marker_results(tmp_path, marker_data):
    marker_data.obs["leiden"] = "single"
    marker_data.uns["rank_genes_groups"] = {"old": "obsolete"}
    marker_data.uns["scatelier_marker_basis"] = {"old": "obsolete"}
    directory = tmp_path / "09-markers"
    directory.mkdir()
    (directory / "ranked_markers.csv").write_text("obsolete\nold result\n")
    (directory / "marker_provenance.json").write_text('{"old":true}')
    result = S09MarkerGenes().run(marker_data, {}, str(tmp_path))
    assert result.success and result.warnings
    assert "rank_genes_groups" not in marker_data.uns and not markers_are_current(marker_data, "leiden")
    assert pd.read_csv(tmp_path / "09-markers/all_markers.csv").empty
    assert pd.read_csv(directory / "ranked_markers.csv").empty
    assert json.loads((directory / "marker_provenance.json").read_text())["status"] == "skipped_single_cluster"


def test_marker_work_removes_explicit_sparse_zeros_without_changing_the_input():
    matrix = sparse.csr_matrix((np.array([0., 2.]), np.array([0, 1]), np.array([0, 2, 2, 2])), shape=(3, 2))
    data = anndata.AnnData(matrix)
    data.layers["lognorm"] = matrix.copy()
    work = S09MarkerGenes()._working_data(data, slice(None))
    assert work.X.nnz == 1 and work.layers["lognorm"] is work.X
    assert data.X.nnz == 2 and data.layers["lognorm"].nnz == 2


def test_fdr_cutoff_changes_filtered_not_ranked_output(tmp_path, marker_data):
    for label, threshold in (("strict", .000001), ("loose", .5)):
        assert S09MarkerGenes().run(marker_data, {"padj_threshold": threshold, "logfc_threshold": 0}, str(tmp_path / label)).success
    strict = pd.read_csv(tmp_path / "strict/09-markers/all_markers.csv")
    loose = pd.read_csv(tmp_path / "loose/09-markers/all_markers.csv")
    assert strict.pvals_adj.le(.000001).all() and len(strict) <= len(loose)
    pd.testing.assert_frame_equal(pd.read_csv(tmp_path / "strict/09-markers/ranked_markers.csv"),
                                  pd.read_csv(tmp_path / "loose/09-markers/ranked_markers.csv"))
