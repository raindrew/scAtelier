"""Keep the experimental axis auditable and independent of surrounding cells."""

from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.shared import myeloid_state as axis


def test_frozen_model_is_cell_local_and_integrity_checked(tmp_path, monkeypatch):
    info = axis.describe({"missing", axis.GENES[0]})
    assert info["fit_groups"] == 56 and info["calibration_groups"] == 22
    assert info["coverage"] == pytest.approx(118 / 119)
    x = np.random.default_rng(7).uniform(size=(6, len(axis.GENES)))
    pos, p, votes, program = axis.estimate(x)
    assert np.all((0 <= pos) & (pos <= 1))
    assert set(program) <= set(axis.STATES)
    assert np.all((0 <= votes) & (votes <= len(axis.COHORTS)))
    np.testing.assert_allclose(p.sum(axis=1), 1)
    np.testing.assert_allclose(axis.estimate(x[::-1] * 3)[1][::-1], p)
    # Position excludes DC and is *not* temperature-scaled.
    ratio = (p[:, 2] / p[:, 1]) ** info["temperature"]
    np.testing.assert_allclose(pos, 1 / (1 + ratio))
    monkeypatch.setattr(axis, "files", lambda _: tmp_path)
    (tmp_path / "myeloid_axis_v1.json").write_text("{}")
    axis._atlas.cache_clear()
    with pytest.raises(ValueError, match="checksum"):
        axis.describe(set())


def test_no_evidence_no_overwrite_and_exact_cell_ids():
    rows = pd.DataFrame({"cell_type": ["Monocytes", "MNP"], "rare_rule": ""}, index=["01", "02"])
    x = pd.DataFrame(0., index=rows.index, columns=axis.GENES)
    axis.review(x, rows, axis.describe(set()))
    assert rows.axis_review.eq("insufficient").all()
    x[:] = 1.
    axis.review(x, rows, axis.describe(set(axis.GENES[:12])))
    assert rows.axis_support.isna().all() and rows.cell_type.equals(rows.axis_before)
    with pytest.raises(ValueError, match="IDs"):
        axis.review(x.iloc[::-1], rows, axis.describe(set()))
    x.iloc[0, 0] = np.nan
    with pytest.raises(ValueError, match="expression"):
        axis.review(x, rows, axis.describe(set()))


def test_votes_abstention_inflammation_and_subtype_protection(monkeypatch):
    mono, mac = "Monocytes", "Macrophages"
    cells = ["Mono-mac", mono, "MNP", mac, mac, mono, mac, "MNP", mac, "Unknown", mono, "DC2", mono]
    rows = pd.DataFrame({"cell_type": cells, "rare_rule": ""})
    rows.loc[10, "rare_rule"] = "monocyte"
    x = pd.DataFrame(1., index=rows.index, columns=axis.GENES)
    x.iloc[-1, 9:] = 0

    def estimate(panel):
        assert len(panel) == 9
        p = np.array([[.01, .92, .07]] * 9)
        p[[2, 3]] = [.01, .07, .92]
        p[6] = [.92, .06, .02]
        p[8] = [.01, .79, .2]
        return (np.full(9, .4), p, np.array([4, 5, 4, 5, 4, 2, 5, 3, 5]),
                np.array(["mac", "mac", "mono", "mono", "inflamed", "inflamed", "dc", "mac", "mac"]))

    monkeypatch.setattr(axis, "estimate", estimate)
    axis.review(x, rows, axis.describe(set()))
    assert rows.axis_before.tolist() == cells
    assert rows.cell_type.tolist() == [mac, mono, mono, mac, mac, *cells[5:]]
    assert rows.axis_review.tolist() == [
        "revised", "disagreed", "revised", "disagreed", "supported", "disagreed",
        "dc_conflict", "disagreed", "uncertain", "", "", "", "insufficient"]
    assert rows.axis_prediction[6] == "DC"
    assert rows.loc[[6, 9, 10, 11, 12], ["axis_position", "axis_support"]].isna().all().all()


def test_fit_separates_groups_and_rejects_invalid_data():
    fit = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/fit_myeloid_state.py"))
    frame = pd.DataFrame([(cohort, f"{cohort}{i}", label)
                          for cohort in axis.COHORTS for i in range(6) for label in axis.CLASSES],
                         columns=["cohort", "donor", "target"])
    frame["state"] = frame.target
    frame.loc[frame.target.eq("mac") & frame.donor.str.endswith("1"), "state"] = fit["INFLAMMATORY"][0]
    frame = pd.concat([frame, pd.DataFrame(np.random.default_rng(9).uniform(size=(len(frame), len(axis.GENES))),
                                          columns=axis.GENES)], axis=1)
    held = fit["split"](frame)
    assert not set(frame.donor[held]).intersection(frame.donor[~held])
    assert held.equals(fit["split"](frame.iloc[::-1]).sort_index())
    model = fit["fit"](frame)
    assert model["fit_groups"] == 20 and model["calibration_groups"] == 10
    assert .25 <= model["temperature"] <= 4
    with pytest.raises(ValueError):
        fit["fit"](frame.assign(donor="same"))
    with pytest.raises(ValueError):
        fit["fit"](pd.concat([frame, frame]))
    with pytest.raises(ValueError):
        fit["fit"](frame.assign(**{axis.GENES[0]: np.inf}))


def test_audit_uses_all_references_but_only_scored_positions_for_auc(tmp_path):
    check = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/check_myeloid_state.py"))
    file, truth = tmp_path / "evidence.csv", tmp_path / "truth.csv"
    evidence = ("cell_id,axis_before,axis_position,axis_review,cell_type\n"
                "01,MNP,0.92,revised,Macrophages\n"
                "02,Unknown,,,Unknown\n"
                "03,Macrophages,0.17,disagreed,Macrophages\n")
    file.write_text(evidence)
    truth.write_text("cell_id,target\n03,Monocytes\n01,Macrophages\n02,Monocytes\n")
    report = check["compare"](file, truth)
    assert report["conditional_auc"] == 1 and report["auc_cells"] == 2
    assert report["classes"]["Monocytes"]["reference"] == 2
    assert report["classes"]["Monocytes"]["after"] == 0
    assert report["classes"]["Macrophages"]["other_before"] == 1
    for bad in ("01,Monocytes", "1,MNP", "02,MNP"):
        file.write_text(evidence.replace("01,MNP", bad))
        with pytest.raises(ValueError):
            check["compare"](file, truth)
    metrics = check["calibration"](np.zeros((3, 2)), np.array([1, 1, 0]), pd.Series(["a", "a", "b"]), 1)
    assert metrics == {"ece": 0., "brier": .5}


def test_audit_distinguishes_axis_from_atlas_and_rejects_unmatched_revisions(tmp_path):
    check = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/check_myeloid_state.py"))
    file, truth = tmp_path / "deep.csv", tmp_path / "target.csv"
    evidence = ("cell_id,axis_before,axis_position,axis_review,cell_type,deep_before,deep_label,"
                "deep_fit,deep_review,deep_similarity,deep_other,deep_gap,deep_genes,deep_fraction\n"
                "01,Unknown,,,Monocytes,Unknown,Monocytes,matched,provisional,.97,.94,.04,500,.89\n"
                "02,Macrophages,.17,disagreed,Monocytes,Macrophages,Monocytes,matched,switch,.98,.95,.05,700,.99\n"
                "03,MNP,.92,revised,Macrophages,Macrophages,,shallow,,,,,97,.77\n")
    truth.write_text("cell_id,target\n01,Monocytes\n02,Macrophages\n03,Macrophages\n")
    file.write_text(evidence)
    report = check["compare"](file, truth)
    assert report["revised"] == report["atlas_gained"] == report["atlas_lost"] == 1
    assert report["classes"]["Monocytes"]["after"] == 1
    for old, new in [("matched", "distant"), (".94", ".92"), ("500", "399"), ("switch", "conflict"),
                     ("deep_label", "missing"), (".89", ".62"), ("shallow", "matched")]:
        file.write_text(evidence.replace(old, new))
        with pytest.raises(ValueError):
            check["compare"](file, truth)
