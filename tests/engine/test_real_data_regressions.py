"""Regression tests from real public scRNA-seq datasets."""

import numpy as np
import pandas as pd
from anndata import AnnData

from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.modules.s09_markers import S09MarkerGenes


def test_load_single_h5ad_preserves_var_metadata(tmp_path):
    adata = AnnData(
        X=np.array([
            [5, 0, 1],
            [4, 0, 0],
            [0, 3, 1],
            [0, 4, 0],
        ], dtype=np.float32),
        var=pd.DataFrame(
            {"gene_names": ["CD3D", "MS4A1", "NKG7"]},
            index=["ENSG_CD3D", "ENSG_MS4A1", "ENSG_NKG7"],
        ),
    )
    path = tmp_path / "sample.h5ad"
    adata.write_h5ad(path)

    result = S01LoadData().run(
        None,
        {
            "samples": [{"name": "sample", "data_path": str(path), "data_type": "h5ad"}],
            "min_cells": 1,
            "min_genes": 1,
        },
        str(tmp_path),
    )

    assert result.success
    assert "gene_names" in result.adata.var.columns
    assert result.adata.var.loc["ENSG_CD3D", "gene_names"] == "CD3D"


def test_marker_output_adds_gene_symbols_from_var_metadata(tmp_path):
    adata = AnnData(
        X=np.log1p(np.array([
            [20, 0, 1],
            [18, 0, 0],
            [16, 1, 0],
            [0, 18, 1],
            [0, 20, 0],
            [1, 16, 0],
        ], dtype=np.float32)),
        obs=pd.DataFrame({"leiden": ["T", "T", "T", "B", "B", "B"]}),
        var=pd.DataFrame(
            {"gene_names": ["CD3D", "MS4A1", "NKG7"]},
            index=["ENSG_CD3D", "ENSG_MS4A1", "ENSG_NKG7"],
        ),
    )
    adata.layers["lognorm"] = adata.X.copy()

    result = S09MarkerGenes().run(
        adata,
        {
            "cluster_key": "leiden",
            "min_pct": 0.0,
            "logfc_threshold": 0.0,
            "filter_genes": False,
        },
        str(tmp_path),
    )

    assert result.success
    # This small fixture tests symbol transport, not statistical significance.
    markers = pd.read_csv(tmp_path / "09-markers" / "ranked_markers.csv")
    assert {"gene_symbol", "display_name"}.issubset(markers.columns)
    assert "CD3D" in set(markers["display_name"])
    assert "MS4A1" in set(markers["display_name"])
