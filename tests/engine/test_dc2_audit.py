"""Independent review must quantify uncertainty without voting labels away."""

from pathlib import Path
import runpy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from scatelier.engine.methods import render_methods
from scatelier.engine.modules import s10_annotation as annotation
from scatelier.engine.shared import dc2_audit as audit, myeloid, rare_immune


def test_inclusive_calibration_ties_and_out_of_range():
    model = {"positive": [[1, 5], [2, 1]], "negative": [[-1, 1], [1, 2]]}
    p, n = audit.tails(np.array([-2, 1, 5]), model)
    np.testing.assert_allclose(p, [.25, .75, 1.])
    np.testing.assert_allclose(n, [1., .75, .25])


def test_model_export_ignores_held_out_data_and_rejects_bad_panels():
    fit = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/fit_dc2_audit.py"))["fit"]
    x = np.random.default_rng(19).uniform(0, 1, size=(1000, len(audit.GENES)))
    y = np.arange(1000) % 2 == 0
    x[y, 10] += 1.
    split = np.arange(1000) % 5
    model = fit(x, y, split)
    x[split == 4] = 0.
    y[split == 4] = False
    assert fit(x, y, split) == model
    for invalid in (x[:, :-1], x * np.nan, -x):
        with pytest.raises(ValueError, match="Invalid expression"):
            audit.score_bins(invalid, model)


def test_second_opinion_only_with_sufficient_independent_evidence(monkeypatch):
    index = list("abcdefg")
    x = pd.DataFrame(0., columns=audit.GENES, index=index)
    x.loc[:, ["CD1C", "CD1E", "HLA-DRA", "CD74", "CST3", "LYZ"]] = 1.
    x.loc["g"] = 0.
    result = pd.DataFrame({"myeloid_label": ["DC2"] * 3 + ["DC", "Monocytes", "Unknown", "DC2"],
                           "myeloid_prediction": "DC2", "cell_type": "DC", "rare_rule": "",
                           "sorted_margin": .1}, index=index)
    fine = pd.DataFrame({"prediction": "DC2"}, index=index)
    fine.loc["f", "prediction"] = "DC1"
    old = result.copy()
    monkeypatch.setattr(audit, "tails", lambda *_: (np.array([.8, .05, .1, .9]), np.array([.01, .7, .1, .001])))
    audit.review(x, result, fine, set())
    assert result.dc2_review.tolist() == ["supported", "conflict", "ambiguous", "candidate", "", "", "insufficient"]
    pd.testing.assert_frame_equal(result[old.columns], old)
    assert result.dc2_tail.iloc[-3:].isna().all()
    audit.review(x, result, fine, {"CD207"})
    assert result.dc2_tail.isna().all() and result.non_dc2_tail.isna().all()
    assert result.dc2_review.eq("insufficient").sum() == 4
    assert not result.dc2_review.eq("candidate").any()


def test_audit_export_roundtrip_and_replay(monkeypatch, tmp_path):
    genes = pd.Index(sorted(set(rare_immune.GENES + myeloid.GENES + audit.GENES)))
    panel = genes.isin("CD1C HLA-DRA HLA-DPA1 CD74 CD1E CLEC10A FCER1A CST3 LYZ NDRG2".split())
    matrix = np.vstack([panel, genes.isin(["CD1C"]), panel])
    data = ad.AnnData(csr_matrix(matrix.astype(float)), var=pd.DataFrame(index=genes))
    data.obs["leiden"] = "0"
    data.obs["reference_label"] = ["never", "use", "me"]

    def predict(a, name, *args):
        label = "DC" if name == annotation.IMMUNE_MODELS[0] else "DC2"
        frame = pd.DataFrame(dict(label=label, prediction=label, runner_up="Other", score_gap=.9,
                                  confidence=.9, max_score=.9), index=a.obs_names)
        return frame, {"model": name, "input": "counts_to_log1p_cp10k"}

    monkeypatch.setattr(annotation, "predict", predict)
    module = annotation.S10Annotation()
    params = {"method": "rare_immune", "immune_tissue": "cross_tissue"}
    baseline = module.run(data, params, str(tmp_path))
    assert baseline.success, baseline.errors
    info = baseline.artifacts
    assert info["dc2_audit_counts"]["insufficient"] == 1
    assert info["dc2_calls"] == 3
    csv = pd.read_csv(tmp_path / "10-annotation/dc2_review.csv", dtype={"cell_id": str})
    assert set(csv.cell_id) == set(data.obs_names) and "reference_label" not in csv
    assert "dc2_review.csv" in info["tables"]
    data.write_h5ad(tmp_path / "audit.h5ad")
    restored = ad.read_h5ad(tmp_path / "audit.h5ad")
    restored.obs["reference_label"] = "other"
    inverted = restored[::-1].copy()
    calls, details = [predict(inverted, name)[0] for name in annotation.IMMUNE_MODELS]
    rerun, _ = rare_immune.refine(inverted, genes, "counts_to_log1p_cp10k", calls, details, 1,
                                  tissue="cross_tissue")
    for key in audit.COLUMNS:
        expected = restored.obs[key]
        actual = rerun.loc[restored.obs_names, key]
        if key == "dc2_review":
            assert expected.astype(str).equals(actual)
        else:
            pd.testing.assert_series_equal(expected, actual, check_exact=True)
    snap = {"completed_steps": [module.module_id],
            "step_results": {module.module_id: {"status": "success", "artifacts": info}}}
    for lang in ["en", "zh"]:
        text = render_methods(snap, {}, lang=lang)
        assert audit.VERSION in text and info["dc2_audit_sha256"] in text
    assert module.run(restored, {"method": "rare_immune"}, str(tmp_path / "other")).success
    assert set(audit.COLUMNS).isdisjoint(restored.obs.columns)
    assert "dc2_audit" not in restored.uns["scatelier_annotation"]["rare_review"]


def test_evaluator_matches_ids_not_order_and_rejects_invalid_rows(monkeypatch, tmp_path):
    scripts = Path(__file__).resolve().parents[2] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    evaluate = runpy.run_path(str(scripts / "check_dc2_audit.py"))["audit"]
    calls, ref, old = [tmp_path / f for f in ("calls.csv", "target.csv", "old.csv")]
    ref.write_text("cell_id,target\n02,Other\n01,DC2\n03,DC2\n")
    old.write_text("cell_id,cell_type,myeloid_label\n01,DC,DC2\n02,DC,DC2\n03,DC,DC\n")
    rows = ("cell_id,cell_type,myeloid_label,dc2_review,dc2_tail,non_dc2_tail\n"
            "01,DC,DC2,supported,0.3,0.007\n02,DC,DC2,conflict,0.01,0.6\n"
            "03,DC,DC,candidate,0.5,0.004\n")
    calls.write_text(rows)
    result = evaluate(calls, ref, old)
    assert result["all_calls"]["precision"] == .5
    assert result["supported_only"]["precision"] == 1
    assert result["all_calls"]["recall"] == result["supported_only"]["recall"] == .5
    for bad in (rows.replace("03,", "3,"), rows.replace("02,", "01,"),
                rows.replace("supported", "ambiguous"), rows.replace("0.007", "nan"),
                rows.replace("0.3,", ","), rows.replace("03,DC,DC", "03,DC,MNP")):
        calls.write_text(bad)
        with pytest.raises(ValueError):
            evaluate(calls, ref, old)
