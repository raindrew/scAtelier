"""Shared fixtures for scAtelier tests."""

import os
from pathlib import Path

import pytest
import numpy as np
import anndata
import pandas as pd
import scanpy as sc
import tempfile


@pytest.fixture
def source_env():
    """Use this checkout in child Python processes, outside pytest's sys.path."""
    return {**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")}


@pytest.fixture
def mini_adata():
    """Create a minimal AnnData object for testing (100 cells x 50 genes)."""
    np.random.seed(42)
    n_cells, n_genes = 100, 50
    X = np.random.negative_binomial(5, 0.3, size=(n_cells, n_genes)).astype(np.float32)
    var_names = [f"Gene_{i}" for i in range(n_genes)]

    # Add some MT genes
    var_names[0] = "MT-CO1"
    var_names[1] = "MT-CO2"
    var_names[2] = "MT-ATP6"

    # Add some cell cycle genes
    var_names[3] = "MKI67"
    var_names[4] = "TOP2A"
    var_names[5] = "PCNA"

    # Add some known marker genes
    var_names[6] = "CD3D"
    var_names[7] = "CD79A"
    var_names[8] = "S100B"
    var_names[9] = "C1QA"

    obs = pd.DataFrame({
        "sample": np.random.choice(["sim1_tumor", "sim2_tumor", "sim3_normal"], n_cells),
        "group": np.random.choice(["tumor", "normal"], n_cells),
    }, index=[f"Cell_{i}" for i in range(n_cells)])

    adata = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_names))
    adata.var_names_make_unique()
    return adata


@pytest.fixture
def mini_adata_with_qc(mini_adata):
    """mini_adata with QC metrics calculated."""
    mini_adata.var["mt"] = mini_adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        mini_adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return mini_adata


@pytest.fixture
def tmp_project_dir():
    """Create a temporary project directory."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield str(tmpdir)


@pytest.fixture
def analysis_context(tmp_project_dir):
    """Create an AnalysisContext for testing."""
    from scatelier.engine.context import AnalysisContext
    return AnalysisContext(
        project_dir=tmp_project_dir,
        project_name="Test Project",
        output_dir=f"{tmp_project_dir}/outputs",
    )
