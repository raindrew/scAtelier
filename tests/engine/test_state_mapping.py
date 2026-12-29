"""Test model uncertainty independently of network or installed model weights."""

from pathlib import Path
import runpy
import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules import s03_doublets
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.shared import coexpression, doublet_review, myeloid, reference_labels, state_mapping as sm
from scatelier.engine.shared.derived_state import discard_derived_state


def test_state_download_is_optional_and_unexpected_model_is_not_loaded(monkeypatch, tmp_path):
    monkeypatch.setenv("CELLTYPIST_FOLDER", str(tmp_path))
    settings = dict(method="rare_immune", immune_tissue="blood")
    assert sm.MODEL not in reference_labels.missing_models(settings)
    settings["state_mapping"] = True
    assert sm.MODEL in reference_labels.missing_models(settings)
    settings["immune_tissue"] = "general"
    assert sm.MODEL not in reference_labels.missing_models(settings)
    file = tmp_path / sm.MODEL
    file.write_bytes(b"not an expected model")
    models = SimpleNamespace(get_model_path=lambda name: file)
    monkeypatch.setitem(sys.modules, "celltypist", SimpleNamespace(models=models))
    monkeypatch.setattr(reference_labels, "version", lambda name: "1")
    with pytest.raises(ValueError, match="version"):
        reference_labels.predict(ad.AnnData(np.ones((1, 1))), sm.MODEL, .75)


@pytest.mark.parametrize("as_sparse", [False, True])
def test_stability_is_family_level_and_not_driven_by_query_column_order(as_sparse):
    genes = pd.Index([f"G{i}" for i in range(40)])
    classes = [*sm.TARGET, "other"]
    weights = np.zeros((4, len(genes)))
    weights[0, :2] = 3
    model = SimpleNamespace(features=genes, cell_types=classes,
                            classifier=SimpleNamespace(coef_=weights),
                            scaler=SimpleNamespace(with_mean=True, mean_=np.ones(40), scale_=np.ones(40)))
    x = np.full((3, 40), 2.)
    x[2] = 0
    data = ad.AnnData(sparse.csr_matrix(x) if as_sparse else x, var=pd.DataFrame(index=genes))
    scores = pd.DataFrame([[2, -2, -3, 0], [2, 1, -3, 0], [6, 1, -3, 0]],
                          index=data.obs_names, columns=classes)
    a, coverage = sm.evidence(data, model, scores)
    assert coverage == 1 and a.state_stability.iloc[:2].tolist() == [.75, 1.]
    assert a.state_stability.isna().iloc[2]
    pd.testing.assert_frame_equal(a, sm.evidence(data[:, ::-1], model, scores)[0])
    assert sm.evidence(data[:, :31], model, scores)[0].state_margin.isna().all()
    with pytest.raises(ValueError):
        sm.evidence(data, model, scores.iloc[::-1])
    scores.iloc[0, 0] = np.nan
    with pytest.raises(ValueError):
        sm.evidence(data, model, scores)


def test_state_review_abstains_on_disagreement_or_missing_exclusions():
    original = ["DC", "DC", "Unknown", "Macrophages", "DC2", "DC2", "DC2", "DC"]
    x = pd.DataFrame(0., index=range(len(original)), columns=myeloid.GENES)
    x[["CD1C", "CD74", "HLA-DRA", "LYZ", "CTSS"]] = 1
    x.loc[1, "XCR1"] = 1
    fine = pd.DataFrame({"prediction": "DC2"}, index=x.index)
    mapped = pd.DataFrame(dict(state_match="cDC2", state_support=.8, state_stability=.875,
                               state_margin=1., confidence=.8), index=x.index)
    mapped.loc[[2, 5], "state_stability"] = .75
    mapped.loc[4, ["state_match", "state_margin"]] = ["other", -1.5]
    result = pd.DataFrame(dict(myeloid_label=original, myeloid_prediction="DC2", myeloid_applied=False,
                               sorted_margin=0., rare_rule="", cell_type=original, rare_markers=""))
    result.loc[7, "rare_rule"] = "monocyte"
    sm.review(x, result, fine, mapped, {"CLEC9A"})
    assert not result.state_applied.any()
    sm.review(x, result, fine, mapped, set())
    assert result.pre_state_label.tolist() == original
    assert result.index[result.state_applied].tolist() == [0]
    assert result.state_review.tolist() == ["revised", "", "", "", "discordant", "uncertain", "supported", ""]
    assert result.myeloid_label.tolist() == ["DC2", *original[1:]]
    with pytest.raises(ValueError):
        sm.review(x, result, fine, mapped.iloc[::-1], set())


def test_refit_caps_and_weak_support(monkeypatch):
    cross = np.r_[np.zeros(997), .9, .9, .9]
    joint = cross > 0
    recovered = np.zeros(1000, dtype=bool)
    repeat = cross.copy()
    monkeypatch.setattr(doublet_review, "cross_scores", lambda *a, seed: repeat if seed == 109 else cross)

    def check(fraction=.09, auc=.75):
        return doublet_review.refit_candidates(None, None, cross, joint, recovered, cross*100, cross*110,
                                                fraction, auc, 1000)

    assert check(.10)[0] is None and check(auc=.74)[0] is None
    assert check()[2] == "over_limit" and not check()[1].any()
    repeat[-1] = .84
    floor, extra, status = check()
    assert floor[-1] == .84 and extra.sum() == 2 and status == "tested"
    recovered[:9] = True
    assert check()[2] == "over_limit"
    repeat[50] = np.nan
    assert check()[2] == "insufficient_panel"


@pytest.mark.parametrize("mode", ["automatic", "manual", "failed"])
def test_refits_only_upgrade_stable_candidates_and_can_be_kept(tmp_path, monkeypatch, mode):
    obs = np.r_[np.linspace(.01, .09, 999), .24]
    cross = np.r_[np.zeros(999), .88]

    class Primary:
        threshold_ = .28
        doublet_scores_sim_ = np.linspace(.1, .29, 1000)

        def scrub_doublets(self, **kwargs):
            return obs, obs > self.threshold_

        def call_doublets(self, threshold):
            return obs > threshold

    def repeat(*args, seed):
        if mode == "failed":
            raise ValueError("refit failure")
        return cross.copy()

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=lambda *a, **kw: Primary()))
    monkeypatch.setattr(s03_doublets, "cross_scores", lambda *a: cross)
    monkeypatch.setattr(doublet_review, "cross_scores", repeat)
    monkeypatch.setattr(coexpression, "percentiles", lambda x: np.r_[np.zeros(999), 96.])
    a = ad.AnnData(sparse.csr_matrix(np.ones((1000, 5), dtype=int)))
    a.obs["sample"] = "one"
    a.obs["qc_pass"] = True
    a.obs["qc_reason"] = ""
    a.obs["n_genes_by_counts"] = a.obs["total_counts"] = 5
    a.obs["pct_counts_mt"] = 0
    r = s03_doublets.S03DoubletDetection().run(a, {"score_threshold": .28 if mode == "manual" else 0}, str(tmp_path))
    assert r.success and not a.obs.scrublet_call.any()
    assert a.obs.doublet_candidate.sum() == int(mode == "failed")
    n = int(mode == "automatic")
    assert r.artifacts["refit_recovered"] == n == a.obs.doublet_recovered.sum()
    assert a.obs.doublet_refit_min.notna().sum() == n * 1000
    assert S04FilterCells().run(a, {}, str(tmp_path)).adata.n_obs == 1000 - n
    assert S04FilterCells().run(a, {"filter_recovered": False}, str(tmp_path)).adata.n_obs == 1000
    discard_derived_state(a, "s02_qc", {"s03_doublets"})
    assert not {"doublet_refit_min", "doublet_refit_call"}.intersection(a.obs)


def test_methods_include_third_model_and_refit_evidence():
    ann = dict(method="rare_immune", state_version=sm.VERSION, state_updates=2,
               state_counts={"revised": 2}, reference_models=[{}, {}, {"model": sm.MODEL, "model_sha256": sm.SHA256}])
    steps = {"s03_doublets": dict(tested_cells=1500, review_version="joint-v3", refit_version="refit-v1",
                                  refit_recovered=1, refit_cells=1500), "s10_annotation": ann}
    snapshot = {"step_results": {k: {"status": "success", "artifacts": v} for k, v in steps.items()},
                "completed_steps": list(steps)}
    for lang in ("zh", "en"):
        text = render_methods(snapshot, {}, lang=lang)
        assert all(s in text for s in ("state-map-v1", sm.MODEL, sm.SHA256, "refit-v1", "7/8"))


def test_mapping_audit_rejects_untracked_changes(tmp_path, monkeypatch):
    scripts = Path(__file__).resolve().parents[2] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    check = runpy.run_path(str(scripts / "check_dc2_audit.py"))["mapping_check"]
    before = tmp_path / "old.csv"
    before.write_text("cell_id,cell_type,myeloid_label\n01,DC,DC\n")
    calls = pd.DataFrame(dict(cell_type="DC", myeloid_label="DC2", state_applied="True", rare_rule="state:DC2",
                              pre_state_label="DC", state_review="revised", state_match="cDC2", state_margin="1",
                              state_stability="0.875", state_support="0.9"), index=["01"])
    truth = pd.Series([True], index=calls.index)
    assert check(calls, before, truth)["before"]["fn"] == 1
    for column, value in (("state_review", "supported"), ("pre_state_label", "DC2"), ("state_applied", "False"),
                          ("state_stability", "0.9"), ("state_margin", "nan"), ("state_support", "0.5")):
        with pytest.raises(ValueError):
            check(calls.assign(**{column: value}), before, truth)
