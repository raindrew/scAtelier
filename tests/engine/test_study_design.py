"""Biological units, pairing, and confounding must survive pseudobulk aggregation."""

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.shared.design import prepare_pseudobulk


def paired_data():
    rng = np.random.default_rng(13)
    records = []
    for donor in range(3):
        for condition in ("A", "B"):
            for capture in range(2):
                records.extend([{"donor": f"d{donor}", "condition": condition,
                                 "capture": f"d{donor}_{condition}_{capture}",
                                 "confounded": condition}] * 6)
    data = anndata.AnnData(sparse.csr_matrix(rng.poisson(4, (len(records), 20))),
                          obs=pd.DataFrame(records, index=[f"c{i}" for i in range(len(records))]))
    data.layers["counts"] = data.X.copy()
    left = data.obs_names[data.obs.condition == "A"].tolist()
    right = data.obs_names[data.obs.condition == "B"].tolist()
    return data, left, right


def test_technical_captures_are_aggregated_within_biological_donor():
    data, left, right = paired_data()
    design = prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True})
    assert len(design.counts) == 6
    assert design.metadata.n_cells.eq(12).all()
    assert design.formula == "~ donor + condition"
    assert design.counts.to_numpy().sum() == data.layers["counts"].sum()
    assert design.matrix.shape == (6, 4)


def test_repeated_donors_cannot_be_tested_as_independent_groups():
    data, left, right = paired_data()
    with pytest.raises(ValueError, match="same donor"):
        prepare_pseudobulk(data, left, right, {"replicate_col": "donor"})


def test_replicate_column_must_be_explicit():
    data, left, right = paired_data()
    with pytest.raises(ValueError, match="biological replicate"):
        prepare_pseudobulk(data, left, right)


def test_covariate_perfectly_confounded_with_condition_is_blocked():
    data, left, right = paired_data()
    with pytest.raises(ValueError, match="confounded"):
        prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True, "covariates": "confounded"})


def test_incomplete_pairs_require_an_explicit_exclusion_decision():
    data, left, right = paired_data()
    right = [cell for cell in right if data.obs.loc[cell, "donor"] != "d2"]
    with pytest.raises(ValueError, match="Incomplete donor pairs"):
        prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True})
    design = prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True, "drop_incomplete_pairs": True})
    assert len(design.counts) == 4
    assert design.metadata.donor.nunique() == 2
    assert any("Explicitly excluded" in warning for warning in design.warnings)


def test_varying_covariates_within_an_aggregate_are_not_silently_averaged():
    data, left, right = paired_data()
    data.obs["age"] = np.arange(data.n_obs)
    with pytest.raises(ValueError, match="varies within"):
        prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True, "covariates": "age"})


def test_fractional_expression_is_rejected_before_aggregation():
    data, left, right = paired_data()
    data.layers["counts"] = data.layers["counts"].astype(float) * 0.5
    with pytest.raises(ValueError, match="integer counts before aggregation"):
        prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "paired_design": True})


def test_independent_group_design_can_adjust_for_numeric_age():
    data, left, right = paired_data()
    condition = data.obs.condition.to_numpy()
    data.obs["donor"] = data.obs.donor.astype(str) + "_" + data.obs.condition.astype(str)
    ages = {"d0_A": 20, "d1_A": 40, "d2_A": 50, "d0_B": 25, "d1_B": 31, "d2_B": 62}
    data.obs["age"] = data.obs.donor.map(ages)
    assert len(np.unique(condition)) == 2
    design = prepare_pseudobulk(data, left, right, {"replicate_col": "donor", "covariates": "age"})
    assert design.formula == "~ covariate_0 + condition"
    assert design.matrix.shape == (6, 3)
    assert design.covariate_columns == {"covariate_0": "age"}
