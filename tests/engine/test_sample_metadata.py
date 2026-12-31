"""Metadata must preserve biological units and align by cell ID, including leading zeros."""

import anndata
import numpy as np
import pandas as pd
import pytest

from scatelier.engine.shared.samples import apply_cell_metadata, read_sample_table


def test_sample_table_resolves_paths_and_preserves_donor_ids_and_numeric_covariates(tmp_path):
    (tmp_path / "capture.h5").touch()
    filename = tmp_path / "samples.csv"
    filename.write_text("sample,path,group,donor,age\nlib1,capture.h5,treated,001,52\n")
    sample = read_sample_table(filename)[0]
    assert sample["data_path"] == str(tmp_path / "capture.h5")
    assert sample["metadata"]["donor"] == "001"
    assert sample["metadata"]["age"] == 52


def test_cell_metadata_joins_exact_ids_instead_of_row_order(tmp_path):
    data = anndata.AnnData(np.ones((2, 2)), obs=pd.DataFrame(index=["001", "002"]))
    filename = tmp_path / "cells.csv"
    filename.write_text("cell_id,annotation,age\n002,B,60\n001,T,40\n")
    apply_cell_metadata(data, filename)
    assert data.obs.annotation.tolist() == ["T", "B"]
    assert data.obs.age.tolist() == [40, 60]


def test_cell_table_preserves_reference_and_donor_text_and_rejects_ambiguous_headers(tmp_path):
    data = anndata.AnnData(np.ones((2, 2)), obs=pd.DataFrame(index=["001", "002"]))
    filename = tmp_path / "cells.csv"
    filename.write_text("cell,reference_label,donor,age\n002,01,10,20\n001,1,010,30\n")
    apply_cell_metadata(data, filename)
    assert data.obs.reference_label.tolist() == ["1", "01"]
    assert data.obs.donor.tolist() == ["010", "10"]
    assert data.obs.age.tolist() == [30, 20]
    filename.write_text("cell,protein_class,protein_class\n001,A,B\n002,B,A\n")
    with pytest.raises(ValueError, match="distinct"):
        apply_cell_metadata(data, filename)
    assert "protein_class" not in data.obs


@pytest.mark.parametrize("rows", ["c1,T\nc1,B\n", "c1,T\nc3,B\n"])
def test_duplicate_and_missing_cell_ids_are_rejected_without_partial_changes(tmp_path, rows):
    data = anndata.AnnData(np.ones((2, 2)), obs=pd.DataFrame(index=["c1", "c2"]))
    filename = tmp_path / "cells.csv"
    filename.write_text("cell_id,annotation\n" + rows)
    with pytest.raises(ValueError):
        apply_cell_metadata(data, filename)
    assert "annotation" not in data.obs
