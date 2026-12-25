"""Smoke tests for real analysis modules on a tiny AnnData fixture."""

import scanpy as sc

from scatelier.engine.modules.s03_doublets import S03DoubletDetection
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.modules.s05_normalize import S05NormalizeHVG
from scatelier.engine.modules.s06_cell_cycle import S06CellCycle
from scatelier.engine.modules.s07_batch import S07BatchCorrection
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP


def test_preprocessing_to_clustering_smoke(mini_adata, tmp_path):
    """Run the core in-memory workflow through clustering on synthetic data."""

    adata = mini_adata.copy()
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )

    (tmp_path / "01-qc").mkdir(parents=True, exist_ok=True)
    (tmp_path / "02-integration").mkdir(parents=True, exist_ok=True)

    steps = [
        (S03DoubletDetection(), {"min_cells": 1000}),
        (
            S04FilterCells(),
            {
                "min_genes": 1,
                "min_counts": 1,
                "max_counts": 100000,
                "max_pct_mt": 100.0,
                "filter_doublets": False,
            },
        ),
        (S05NormalizeHVG(), {"n_hvg": 20, "hvg_flavor": "seurat"}),
        (S06CellCycle(), {"regress_cc": False, "regress_mt": False}),
        (
            S07BatchCorrection(),
            {"batch_enabled": False, "n_pcs": 10, "hvg_number": 20, "dims": "1:10"},
        ),
        (S08ClusteringUMAP(), {"n_neighbors": 5, "n_pcs": 10, "leiden_resolution": 0.3}),
    ]

    for module, params in steps:
        result = module.run(adata, params=params, output_dir=str(tmp_path))
        assert result.success, result.errors
        if result.adata is not None:
            adata = result.adata

    assert adata.n_obs == mini_adata.n_obs
    assert "predicted_doublet" in adata.obs
    assert "highly_variable" in adata.var
    assert "phase" in adata.obs
    assert "X_pca" in adata.obsm
    assert "leiden" in adata.obs
    assert "X_umap" in adata.obsm


def test_doublet_detection_without_batch_key(mini_adata, tmp_path):
    adata = mini_adata.copy()
    if "sample" in adata.obs:
        del adata.obs["sample"]

    result = S03DoubletDetection().run(adata, params={"min_cells": 1000}, output_dir=str(tmp_path))

    assert not result.success
    assert "Library column" in result.errors[0]
    assert "predicted_doublet" not in adata.obs
