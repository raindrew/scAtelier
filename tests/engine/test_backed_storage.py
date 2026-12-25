"""Read expression layers lazily, preserve the source, and restore project references."""

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.storage import BackedExpression


@pytest.mark.parametrize("kind", ["csr", "csc", "dense"])
def test_gene_queries_match_in_memory_layers_without_loading_all_layers(tmp_path, kind):
    values = np.random.default_rng(8).poisson(1, size=(47, 12)).astype(np.float32)
    matrix = {"csr": sparse.csr_matrix, "csc": sparse.csc_matrix, "dense": np.asarray}[kind]
    data = anndata.AnnData(matrix(values), obs=pd.DataFrame(index=[f"c{i}" for i in range(47)]),
                          var=pd.DataFrame(index=[f"g{i}" for i in range(12)]))
    data.layers["counts"] = matrix(values)
    data.layers["lognorm"] = matrix(np.log1p(values))
    data.obsm["X_umap"] = np.zeros((47, 2), dtype=np.float32)
    path = tmp_path / "source.h5ad"
    data.write_h5ad(path)
    before = path.stat().st_mtime_ns
    backed = BackedExpression(path)
    assert not backed.layers._opened
    vector = backed.gene_vector("g3", chunk_size=9)
    np.testing.assert_allclose(vector, np.log1p(values[:, 3]))
    assert set(backed.layers._opened) == {"lognorm"}
    assert backed.gene_vector("g3") is vector
    for gene in data.var_names:
        backed.gene_vector(gene)
    assert len(backed._gene_cache) == 8
    backed.close()
    assert path.stat().st_mtime_ns == before


def test_on_demand_loading_and_project_restore_do_not_duplicate_the_matrix(tmp_path):
    data = anndata.AnnData(sparse.eye(10, format="csr"))
    source = tmp_path / "input.h5ad"
    data.write_h5ad(source)
    result = S01LoadData().run(params={"samples": [{"name": "one", "path": str(source)}], "load_mode": "backed"})
    assert result.success and result.adata.isbacked
    folder = tmp_path / "analysis"
    context = AnalysisContext(project_dir=str(folder), adata=result.adata)
    context.save_checkpoint("loaded")
    context.save_project_file()
    assert not (folder / "checkpoints").exists()
    restored = AnalysisContext.load_project_file(str(folder))
    assert restored.adata.isbacked
    assert restored.adata.shape == data.shape
    restored.adata.close()
    context.adata.close()


def test_backed_restore_reapplies_exact_metadata_and_reviewed_annotations(tmp_path):
    data = anndata.AnnData(sparse.eye(3, format="csr"), obs=pd.DataFrame(index=["c1", "c2", "c3"]))
    source = tmp_path / "input.h5ad"
    data.write_h5ad(source)
    metadata = tmp_path / "metadata.csv"
    metadata.write_text("cell_id,leiden,donor\nc3,1,d2\nc2,0,d1\nc1,0,d1\n")
    params = {"samples": [{"path": str(source)}], "load_mode": "backed", "cell_metadata": str(metadata)}
    result = S01LoadData().run(params=params)
    context = AnalysisContext(project_dir=str(tmp_path / "project"), adata=result.adata)
    context.record_step_result("s01_load", result, params)
    context.save_checkpoint("loaded")
    context.plugin_data["interactive_annotations"] = {"leiden": {"0": "T cells"}}
    from scatelier.engine.shared.annotation_state import cluster_basis
    context.plugin_data["interactive_annotation_bases"] = {"leiden": cluster_basis(context.adata, "leiden")}
    context.save_project_file()
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.adata.obs.donor.tolist() == ["d1", "d1", "d2"]
    assert restored.adata.obs.scatelier_cell_type.tolist() == ["T cells", "T cells", "Unknown"]
    restored.adata.close()
    context.adata.close()


def test_sparse_gene_read_handles_empty_rows_and_duplicate_indices(tmp_path):
    matrix = sparse.csr_matrix((np.array([2., 3., 7.]), np.array([1, 1, 0]), np.array([0, 0, 2, 3])), shape=(3, 3))
    data = anndata.AnnData(matrix)
    filename = tmp_path / "duplicate.h5ad"
    data.write_h5ad(filename)
    backed = BackedExpression(filename)
    np.testing.assert_array_equal(backed.gene_vector("1"), [0, 5, 0])
    backed.close()
