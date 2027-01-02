"""Independent endpoint fits and safeguards around changes to explicit labels."""

from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.shared import myeloid_consensus as model, myeloid_state as axis

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


def test_reference_fingerprint_and_reproducible_fitting():
    assert model.describe()["sha256"] == model.SHA256
    assert model.coefficients().shape == (4, 1 + len(axis.GENES))
    assert not model.coefficients().flags.writeable
    fit = runpy.run_path(str(SCRIPTS / "fit_myeloid_consensus.py"))["fit"]
    arr = np.ones((16, len(axis.GENES)))
    arr[1::2, 0] = 5
    f = pd.DataFrame(arr, columns=axis.GENES)
    f["study"] = np.repeat(model.STUDIES, 4)
    f["target"] = list(model.ENDPOINTS) * 8
    f["group"] = ["a", "a", "b", "b"] * 4
    result = fit(f)
    assert result["counts"] == [[2, 2]] * 4
    np.testing.assert_allclose(result["coefficients"], fit(f.sample(frac=1, random_state=42))["coefficients"])
    for bad in (f.assign(group="only"), f.assign(target="Other"), f.assign(**{axis.GENES[0]: np.inf}),
                f.drop(index=range(4))):
        with pytest.raises(ValueError):
            fit(bad)


@pytest.mark.parametrize("before,after,aux,sign", [
    ("Macrophages", "Monocytes", "Classical monocytes", -1),
    ("Monocytes", "Macrophages", "Intermediate macrophages", 1),
])
def test_consensus_requires_corroboration_and_clears_superseded_evidence(monkeypatch, before, after, aux, sign):
    x = pd.DataFrame(1., index=range(10), columns=axis.GENES)
    x.iloc[2, model.MIN_HITS - 1:] = 0
    rows = pd.DataFrame(dict(cell_type=before, axis_before=before, axis_review="disagreed",
                             axis_prediction=after, transfer_prediction="unrelated", transfer_reason="retained",
                             label_support=.6, pooled_support=.5, gate_contrast=.2, cohort_spread=.1,
                             structural_signal=False, rare_rule="", label_check="low"), index=x.index)
    fine = pd.DataFrame(dict(prediction=aux), index=x.index)
    fine.loc[1, "prediction"] = "unrelated"
    rows.loc[1, "transfer_prediction"] = "Lymphatic EC mature"
    rows.loc[3, "rare_rule"] = "cDC2"
    rows.loc[4, "axis_review"] = "dc_conflict"
    rows.loc[5, "transfer_reason"] = "recruitment"
    rows.loc[6, "label_support"] = np.nan
    rows.loc[7, "structural_signal"] = True
    rows.loc[8, "axis_before"] = "MNP"
    rows.loc[9, "cell_type"] = "Unknown"
    coef = np.zeros_like(model.coefficients())
    monkeypatch.setattr(model, "coefficients", lambda: coef)
    coef[:, 0] = sign * 4
    coef[0, 0] = -sign
    original = rows.copy()
    model.review(x, rows, fine, fine, 1.)
    assert rows.cell_type.equals(original.cell_type)
    assert rows.endpoint_mean[0] > model.MIN_MEAN and rows.endpoint_min[0] < model.MIN_SINGLE
    coef[0, 0] = sign
    model.review(x, rows, fine, fine, 0.)
    assert rows.cell_type.equals(original.cell_type) and rows.endpoint_mean.isna().all()
    model.review(x, rows, fine, fine, 1.)
    assert rows.cell_type[0] == after and rows.axis_before[0] == before
    assert rows.axis_review[0] == "consensus" and rows.label_check[0] == ""
    assert rows.loc[0, ["pooled_support", "label_support", "gate_contrast", "cohort_spread"]].isna().all()
    pd.testing.assert_frame_equal(rows.loc[1:, original.columns], original.loc[1:])
    assert rows.endpoint_mean.notna().sum() == 2
    with pytest.raises(ValueError, match="Misaligned"):
        model.review(x, rows, fine.iloc[::-1], fine, 1.)


def test_recovery_never_overrides_refusals_missing_panels_or_low_scores(monkeypatch):
    from scatelier.engine.shared import immune_transfer

    x = pd.DataFrame(0., index=range(8), columns=sorted(set(axis.GENES + immune_transfer.GENES)))
    x.loc[:, sorted(set(axis.GENES[:20]) | set(immune_transfer.PANELS["myeloid"]))] = 1.
    x.loc[6, immune_transfer.PANELS["epithelial"]] = 1.
    rows = pd.DataFrame(dict(cell_type="Unknown", axis_before="Unknown", axis_review="", axis_prediction="",
                             transfer_reason="retained", transfer_prediction="Classical monocytes",
                             rare_rule="", label_support=np.nan, structural_signal=False), index=x.index)
    broad = pd.DataFrame(dict(prediction="Monocytes", confidence=.25), index=x.index)
    broad.loc[1, "confidence"] = .01
    broad.loc[2, "prediction"] = "DC"
    rows.loc[3, "transfer_reason"] = "weak_support"
    rows.loc[4, "transfer_reason"] = "outside_scope"
    rows.loc[5, "structural_signal"] = True
    rows.loc[7, "transfer_prediction"] = "DC"
    monkeypatch.setattr(axis, "estimate", lambda v: (
        np.full(len(v), .1), np.tile([.1, .1, .8], (len(v), 1)), np.full(len(v), 4), np.full(len(v), "mono")))
    coef = np.zeros((len(model.STUDIES), len(axis.GENES) + 1))
    coef[:, 0] = -3
    monkeypatch.setattr(model, "coefficients", lambda: coef)
    model.review(x, rows, broad.assign(prediction="Other"), broad, .8)
    assert rows.cell_type.eq("Unknown").all()
    model.review(x, rows, broad.assign(prediction="Other"), broad, 1.)
    assert rows.cell_type.tolist() == ["Monocytes"] + ["Unknown"] * 7
    assert rows.axis_review[0] == "recovered" and rows.axis_before[0] == "Unknown"
    assert rows.endpoint_mean[1:].isna().all() and rows.axis_position[1:].isna().all()
    with pytest.raises(ValueError, match="panel"):
        model.review(pd.concat([x, x.iloc[:, :1]], axis=1), rows, broad, broad, 1.)


def test_frozen_evaluator_keeps_old_files_strict_and_counts_losses(tmp_path):
    check = runpy.run_path(str(SCRIPTS / "check_myeloid_state.py"))["compare"]
    path = tmp_path / "evidence.csv"
    ref = tmp_path / "reference.csv"
    ref.write_text("cell_id,target\n01,Monocytes\n02,Monocytes\n")
    rows = ("cell_id,axis_before,axis_position,axis_review,cell_type,endpoint_mean,endpoint_min,axis_prediction\n"
            "01,Macrophages,0.21,consensus,Monocytes,0.82,0.60,Monocytes\n"
            "02,Monocytes,0.89,consensus,Macrophages,0.75,0.50,Macrophages\n")
    path.write_text(rows)
    audit = check(path, ref)
    assert audit["consensus"] == 2 and audit["corrected"] == audit["lost"] == 1
    for bad in (rows.replace("0.60", "0.30"), rows.replace("0.75", "nan"), rows.replace("0.50", "0.99"),
                rows.replace("01,Macrophages", "01,Unknown"), rows.replace("0.60,Monocytes", "0.60,Macrophages")):
        path.write_text(bad)
        with pytest.raises(ValueError):
            check(path, ref)
