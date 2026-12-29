"""Matched raw droplets are required; correction must be transactional and reversible."""

import re

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.modules.s02_ambient import S02AmbientRNA


def library_data():
    rng = np.random.default_rng(6)
    values = rng.poisson(4, (40, 40))
    cells = anndata.AnnData(sparse.csr_matrix(values),
                           obs=pd.DataFrame({"sample": "capture1"}, index=[f"c{i}" for i in range(40)]),
                           var=pd.DataFrame(index=[f"g{i}" for i in range(40)]))
    background = sparse.csr_matrix((np.ones(200), (np.arange(200), np.arange(200) % 40)), shape=(200, 40))
    raw = anndata.AnnData(sparse.vstack([cells.X, background], format="csr"),
                         obs=pd.DataFrame(index=list(cells.obs_names) + [f"empty{i}" for i in range(200)]),
                         var=cells.var.copy())
    return cells, raw


def test_missing_raw_droplets_never_falls_back_to_filtered_cells(tmp_path):
    cells, _ = library_data()
    result = S02AmbientRNA().run(cells, {}, str(tmp_path))
    assert not result.success
    assert "Raw droplets are missing" in result.errors[0]
    assert "counts_original" not in cells.layers


def test_mismatched_raw_library_is_rejected_before_correction(monkeypatch, tmp_path):
    import scanpy as sc

    cells, raw = library_data()
    raw.X[0, 0] += 1
    path = tmp_path / "raw.h5"
    path.touch()
    monkeypatch.setattr(sc, "read_10x_h5", lambda path: raw)
    result = S02AmbientRNA().run(cells, {"raw_data_path": str(path)}, str(tmp_path))
    assert not result.success
    assert "different raw counts" in result.errors[0]


def test_correction_preserves_original_counts_and_reruns_from_original(monkeypatch, tmp_path):
    import scanpy as sc

    cells, raw = library_data()
    original = cells.X.copy()
    path = tmp_path / "raw.h5"
    path.touch()
    monkeypatch.setattr(sc, "read_10x_h5", lambda path: raw.copy())
    monkeypatch.setattr(S02AmbientRNA, "_temporary_clusters", staticmethod(lambda counts: np.repeat("0", counts.shape[0])))

    def correction(counts, *args):
        matrix = counts.copy()
        matrix.data = np.floor(matrix.data * 0.8)
        return matrix, {"rho": 0.2, "version": "test"}

    monkeypatch.setattr(S02AmbientRNA, "_correct_library", staticmethod(correction))
    first = S02AmbientRNA().run(cells, {"raw_data_path": str(path)}, str(tmp_path))
    assert first.success, first.errors
    assert "counts_original" not in cells.layers
    assert (first.adata.layers["counts_original"] != original).nnz == 0
    assert first.adata.X.sum() < original.sum()
    second = S02AmbientRNA().run(first.adata, {"raw_data_path": str(path)}, str(tmp_path))
    assert second.success, second.errors
    assert (first.adata.layers["counts"] != second.adata.layers["counts"]).nnz == 0
    second.adata.write_h5ad(tmp_path / "corrected.h5ad")


@pytest.mark.parametrize("fraction", [-0.1, 0.8, float("nan"), "not a number"])
def test_invalid_contamination_fraction_fails_without_changing_counts(tmp_path, fraction):
    cells, _ = library_data()
    before = cells.X.copy()
    result = S02AmbientRNA().run(cells, {"contamination": fraction}, str(tmp_path))
    assert not result.success
    assert (cells.X != before).nnz == 0


def test_missing_soupx_is_reported_before_starting_a_gui_job(monkeypatch):
    from scatelier.engine.preflight import check_module_packages
    from scatelier.engine.rbridge import environment

    monkeypatch.setattr(environment, "check_r_environment", lambda *args, **kwargs: {"SoupX": False, "Matrix": True, "jsonlite": True})
    errors, _ = check_module_packages(S02AmbientRNA())
    assert errors and "SoupX" in errors[0]


def test_r_libraries_are_additive_and_preserve_automatic_discovery(tmp_path, monkeypatch):
    from scatelier.engine.rbridge.environment import r_environment
    import os

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("SCATELIER_R_LIBS", "custom")
    monkeypatch.setenv("R_LIBS", "existing")
    monkeypatch.delenv("R_LIBS_USER", raising=False)
    env = r_environment()
    assert "R_LIBS_USER" not in env
    assert env["R_LIBS"].split(os.pathsep) == ["custom", str(tmp_path / ".scatelier/R/library"), "existing"]
    monkeypatch.setenv("R_LIBS_USER", "personal")
    assert r_environment()["R_LIBS_USER"] == "personal"
    assert os.environ["R_LIBS"] == "existing"


def test_soupx_setup_rechecks_even_after_successful_installer_exit(tmp_path, monkeypatch):
    from scatelier.engine.rbridge import environment

    monkeypatch.setenv("HOME", str(tmp_path))
    calls = []
    monkeypatch.setattr(environment.subprocess, "run", lambda cmd, **kw: calls.append((cmd, kw)))
    monkeypatch.setattr(environment, "check_r_environment", lambda *args: {"Matrix": True, "jsonlite": True})
    with pytest.raises(RuntimeError, match="SoupX"):
        environment.prepare_soupx("Rscript")
    (command, options), = calls
    assert command[:3] == ["Rscript", "--vanilla", "-e"]
    assert command[4:] == ["SoupX", "Matrix", "jsonlite"]
    assert options["env"]["SCATELIER_INSTALL_DIR"] == str(tmp_path / ".scatelier/R/library")
    assert options["check"]
    repositories = re.findall(r'\brepos\s*=\s*"([^"]*)"\s*(?=[,)])', command[3])
    assert repositories == ["https://cloud.r-project.org"]
