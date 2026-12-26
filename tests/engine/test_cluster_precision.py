import json
from pathlib import Path

import anndata
import numpy as np
import pytest
from scipy import sparse

from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP, _graph_digests, _partition_digest
from scatelier.engine.shared.expression import normalized_subset, rna_counts_digest


def test_count_digest_preserves_order_and_ignores_storage():
    data = anndata.AnnData(np.arange(2050, dtype="float32").reshape(1025, 2))
    same = data.copy()
    same.X = sparse.csc_matrix(data.X.astype("int64"))
    expected = rna_counts_digest(data)
    assert expected == rna_counts_digest(same)
    assert expected != rna_counts_digest(data[::-1].copy())
    same.var_names = ["A", "B"]
    assert expected != rna_counts_digest(same)
    data.X[-1, 1] += 1
    assert expected != rna_counts_digest(data)
    data.X[0, 0] = 1.5
    with pytest.raises(ValueError, match="integer counts"):
        rna_counts_digest(data)


def _cells():
    counts = np.random.default_rng(50).poisson(2, size=(80, 32)).astype("float32")
    x = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 10000)
    data = anndata.AnnData(sparse.csr_matrix(x))
    data.layers["counts"] = sparse.csr_matrix(counts)
    data.layers["lognorm"] = data.X.copy()
    data.uns["scatelier_normalization"] = {"target_sum": 10000}
    data.var["highly_variable"] = np.arange(32) < 23
    return data


@pytest.mark.parametrize("regressed", [True, False])
def test_pca_preserves_current_expression_and_markers_use_lognorm(regressed):
    data = _cells()
    cols = data.var.highly_variable.to_numpy()
    if regressed:
        data.layers["regressed"] = data.X.copy()
    else:
        data.X.data *= .5
    matrix, mode = normalized_subset(data, cols, current=True)
    assert mode == "stored"
    np.testing.assert_array_equal(matrix.toarray(), data.X[:, cols].toarray())
    _, mode = normalized_subset(data, cols)
    assert mode == "log1p_counts_fraction_float64"


def test_small_normalization_roundoff_does_not_change_graph(tmp_path):
    data = _cells()
    results = []
    for i in range(2):
        a = data.copy()
        if i:
            values = a.X.data[::7]
            values[:] = np.nextafter(values, np.float32(np.inf))
            a.layers["lognorm"] = a.X.copy()
        before = a.X.copy()
        step = S08ClusteringUMAP().run(a, {"n_pcs": 8, "random_seed": 23}, str(tmp_path / str(i)))
        assert step.success, step.errors
        assert (a.X != before).nnz == 0
        meta = json.loads(Path(step.artifacts["clustering_json"]).read_text())
        assert meta["pca_input"] == "log1p_counts_fraction_float64"
        assert meta["seed"] == 23 and meta["n_pcs"] == 8
        assert meta["edges_sha256"] and meta["partition_sha256"]
        results.append(meta)
    assert results[0] == results[1]


def test_digests_distinguish_topology_weights_and_cluster_renumbering():
    g = sparse.csr_matrix([[0, .5], [.5, 0]])
    a, b = _graph_digests(g), _graph_digests(g * .8)
    assert a["edges_sha256"] == b["edges_sha256"]
    assert a["weighted_graph_sha256"] != b["weighted_graph_sha256"]
    assert _partition_digest(["A", "A", "B"]) == _partition_digest([4, 4, 1])
    assert _partition_digest([1, 1, 2]) != _partition_digest([1, 2, 1])
