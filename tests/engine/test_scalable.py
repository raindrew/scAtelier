"""Real computation on tiny counts, format adapters, and metadata-only checkpoints."""

import hashlib

import h5py
import numpy as np
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
from scatelier.engine.storage import BackedTenX
from scatelier.engine.scalable import normalized


def tenx_file(path, values, legacy=True):
    matrix = sparse.csr_matrix(values)
    with h5py.File(path, "w") as handle:
        group = handle.create_group("mm10" if legacy else "matrix")
        for key, value in {"data": matrix.data, "indices": matrix.indices, "indptr": matrix.indptr,
                           "shape": matrix.shape[::-1], "barcodes": np.array([f"cell{i}".encode() for i in range(len(values))])}.items():
            group.create_dataset(key, data=value)
        features = group if legacy else group.create_group("features")
        features.create_dataset("genes" if legacy else "id", data=np.array([f"g{i}".encode() for i in range(matrix.shape[1])]))
        features.create_dataset("gene_names" if legacy else "name", data=np.array([f"GENE{i}".encode() for i in range(matrix.shape[1])]))
        if not legacy:
            features.create_dataset("feature_type", data=np.array([b"Gene Expression"] * matrix.shape[1]))


@pytest.mark.parametrize("legacy", [True, False])
def test_10x_row_reads_and_gene_queries_match_scanpy(tmp_path, legacy):
    import scanpy as sc
    values = np.random.default_rng(2).poisson(.5, (40, 21)).astype(np.int32)
    path = tmp_path / "counts.h5"
    tenx_file(path, values, legacy)
    data = BackedTenX(path)
    expected = sc.read_10x_h5(path)
    np.testing.assert_array_equal(data.X[3:19, :].toarray(), expected.X[3:19].toarray())
    np.testing.assert_array_equal(data.gene_vector("g5"), values[:, 5])
    assert data.shape == values.shape
    data.close()


def test_normalization_matches_independent_dense_calculation():
    matrix = np.array([[0, 3, 7], [0, 0, 0], [2, 1, 1]], dtype=np.int32)
    actual = normalized(sparse.csr_matrix(matrix), matrix.sum(axis=1))
    expected = np.log1p(matrix / np.maximum(matrix.sum(axis=1), 1)[:, None] * 10000)
    assert actual.dtype == np.float32
    np.testing.assert_allclose(actual.toarray(), expected, rtol=1e-6)


def test_reference_analysis_retains_all_cells_and_restores_without_matrix_copy(tmp_path):
    values = np.random.default_rng(7).poisson(.8, (256, 60)).astype(np.int32)
    values[:128, :10] += 3
    values[128:, 10:20] += 3
    source = tmp_path / "counts.h5"
    tenx_file(source, values)
    with h5py.File(source, "r+") as handle:
        handle["mm10"]["gene_names"][0] = b"Gad1"
    checksum = hashlib.sha256(source.read_bytes()).hexdigest()
    result = S01LoadData().run(params={"samples": [{"path": str(source)}], "load_mode": "backed"})
    assert result.success
    folder = tmp_path / "project"
    ctx = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"), adata=result.adata)
    ctx.commit_result("s01_load", result)
    result = S08ClusteringUMAP().run(ctx.adata, {"reference_cells": 80, "reference_hvgs": 30,
        "reference_min_genes": 1, "n_pcs": 5, "chunk_cells": 128}, ctx.output_dir)
    assert result.success
    assert result.metrics["input_cells"] == 256 and result.metrics["reference_cells"] == 80
    assert result.metrics["marker_vectors_warmed"] == 1
    np.testing.assert_array_equal(result.adata.obs.total_counts, values.sum(axis=1))
    assert np.isfinite(result.adata.obsm["X_umap_reference"]).all()
    ctx.commit_result("s08_clustering", result)
    restored = AnalysisContext.load_project_file(str(folder))
    assert restored.adata.isbacked
    np.testing.assert_array_equal(restored.adata.obsm["X_umap_reference"], result.adata.obsm["X_umap_reference"])
    np.testing.assert_array_equal(restored.adata.obs.total_counts, values.sum(axis=1))
    np.testing.assert_allclose(restored.adata.gene_vector("g0"),
        np.log1p(values[:, 0] / values.sum(axis=1) * 10000), rtol=1e-6)
    assert restored.adata.cache_stats["disk_hits"] == 1 and restored.adata.cache_stats["source_reads"] == 0
    np.testing.assert_allclose(restored.adata.gene_vector("g3"),
        np.log1p(values[:, 3] / values.sum(axis=1) * 10000), rtol=1e-6)
    import anndata
    checkpoint = anndata.read_h5ad(restored.checkpoint_path("s08_clustering"))
    assert checkpoint.X is None and not checkpoint.layers
    fork = restored.create_branch("Reference comparison")
    restored.adata.obs["leiden_reference"] = "changed"
    restored.commit_result("s08_clustering", StepResult.ok(adata=restored.adata))
    main = AnalysisContext.load_project_file(str(folder), "main")
    assert (main.adata.obs.leiden_reference != "changed").all()
    assert fork != "main" and main.browse_overlay
    assert hashlib.sha256(source.read_bytes()).hexdigest() == checksum
    for item in (ctx, restored, main):
        item.adata.close()


def test_normalized_expression_is_not_accepted_as_raw_counts(tmp_path):
    values = np.full((50, 10), 1.5, dtype=float)
    source = tmp_path / "normalized.h5"
    tenx_file(source, values)
    data = BackedTenX(source)
    result = S08ClusteringUMAP().run(data, {}, str(tmp_path / "outputs"))
    assert not result.success and "integer raw counts" in result.errors[0]
    assert "leiden_reference" not in data.obs
    data.close()
