"""Protein validation uses held-out labels, never inputs to the engine."""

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
from scatelier.engine.shared import coexpression, doublet_review, myeloid, profile_mixture, state_mapping
from scatelier.engine.shared.derived_state import discard_derived_state


def test_cross_review_keeps_competitors_and_missing_exclusions():
    x = pd.DataFrame(0., index=range(8), columns=myeloid.GENES)
    x[["CD1C", "HLA-DRA", "CD74", "CTSS", "LYZ"]] = 1.
    fine = pd.DataFrame({"prediction": "DC"}, index=x.index)
    original = ["Unknown", "DC", "Macrophages", "DC", "MNP", "DC", "DC", "DC"]
    result = pd.DataFrame(dict(myeloid_label=original, myeloid_prediction="DC2", myeloid_score=.75,
                               dc2_votes=2, atlas_label="DC2", rare_rule="", sorted_review="",
                               myeloid_applied=False, sorted_margin=.2, cell_type=original, rare_markers=""))
    x.loc[1, "C5AR1"] = x.loc[3, "XCR1"] = 1
    result.loc[4, "dc2_votes"] = 1
    fine.loc[5, "prediction"] = "Migratory DCs"
    result.loc[6, "sorted_margin"] = -.1
    result.loc[7, "sorted_margin"] = .02
    myeloid._cross_review(x, myeloid.features(x), result, fine, {"C5AR1"})
    assert not result.bridge_applied.any()
    myeloid._cross_review(x, myeloid.features(x), result, fine, set())
    assert result.index[result.bridge_applied].tolist() == [0, 7]
    assert result.pre_bridge_label.tolist() == original
    assert result.cell_type[0] == "DC" and result.rare_rule[7] == "cross:DC2"


def test_flt3_requires_cross_tissue_and_unanimous_stability():
    x = pd.DataFrame(0., index=range(6), columns=myeloid.GENES)
    x[["FLT3", "CD74", "HLA-DRA", "HLA-DPA1", "CTSS", "LYZ"]] = 1
    result = pd.DataFrame(dict(myeloid_label="Unknown", myeloid_prediction="DC2", myeloid_applied=False,
                               dc2_votes=2, rare_rule="", sorted_margin=0., sorted_review="",
                               cell_type="Unknown", rare_markers=""), index=x.index)
    fine = pd.DataFrame({"prediction": "DC precursor"}, index=x.index)
    mapped = pd.DataFrame(dict(state_match="cDC2", state_support=.95, state_stability=1.,
                               state_margin=2.2, confidence=.95), index=x.index)
    mapped.loc[1, "state_stability"] = .875
    result.loc[2, "dc2_votes"] = 1
    x.loc[3, "FLT3"] = 0
    x.loc[4, "LAMP3"] = 1
    fine.loc[5, "prediction"] = "Monocytes"
    state_mapping.review(x, result, fine, mapped, set())
    assert not result.state_applied.any()
    state_mapping.review(x, result, fine, mapped, {"FLT3"}, cross_tissue=True)
    assert not result.state_applied.any()
    state_mapping.review(x, result, fine, mapped, set(), cross_tissue=True)
    assert result.index[result.precursor_applied].tolist() == [0]
    assert result.state_applied.equals(result.precursor_applied)
    assert "FLT3" in result.rare_markers[0]


def test_profile_scoring_sparse_order_and_unusable_data():
    rng = np.random.default_rng(72)
    x = np.zeros((1200, 144), dtype=int)
    for k in range(12):
        x[k * 100:(k + 1) * 100, k * 12:(k + 1) * 12] = rng.integers(1, 5, (100, 12))
    x[::20] += np.roll(x, 400, axis=0)[::20]
    ids = np.arange(1200).astype(str)
    scores = profile_mixture.percentiles(sparse.csr_matrix(x), ids)
    assert scores[::20].min() > 90
    np.testing.assert_array_equal(scores, profile_mixture.percentiles(x[::-1], ids[::-1])[::-1])
    assert profile_mixture.percentiles(x[:900], ids[:900]) is None
    assert profile_mixture.percentiles(x*0, ids) is None
    with pytest.raises(ValueError):
        profile_mixture.percentiles(x, np.repeat("a", 1200))


def test_profile_limits(monkeypatch):
    joint = np.zeros(1000, dtype=bool)
    joint[:3] = True
    recovered = np.zeros_like(joint)
    scores = np.full(1000, .8)
    ranks = np.full(1000, 96.)
    monkeypatch.setattr(profile_mixture, "percentiles", lambda *_: ranks)

    def check(fraction=.005, auc=.85):
        return profile_mixture.confirm(None, None, joint, recovered, scores, ranks, ranks, fraction, auc, 1500)

    assert check()[2] == "over_limit" and not check()[1].any()
    scores[0] = .7
    assert check()[1].sum() == 2
    assert check(.01)[0] is None and check(auc=.79)[0] is None
    recovered[-9:] = True
    assert check()[2] == "over_limit"


@pytest.mark.parametrize("mode", ["auto", "manual", "failed"])
def test_mixture_detection_never_adds_default_exclusions(tmp_path, monkeypatch, mode):
    obs = np.r_[np.linspace(.01, .09, 998), .26, .5]
    pair = np.r_[np.zeros(998), .8, .96]

    class Primary:
        threshold_ = .4
        doublet_scores_sim_ = np.linspace(.1, .29, 1000)

        def scrub_doublets(self, **kwargs):
            return obs, obs > self.threshold_

        def call_doublets(self, threshold):
            return obs > threshold

    def mix(*_):
        if mode == "failed":
            raise ValueError("no fit")
        return np.r_[np.zeros(998), 98., 99.]

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=lambda *a, **kw: Primary()))
    monkeypatch.setattr(s03_doublets, "cross_scores", lambda *a: pair)
    monkeypatch.setattr(doublet_review, "cross_scores", lambda *a, **k: pair)
    monkeypatch.setattr(coexpression, "percentiles", lambda x: np.r_[np.zeros(998), 96., 99.])
    monkeypatch.setattr(profile_mixture, "percentiles", mix)
    a = ad.AnnData(sparse.csr_matrix(np.ones((1000, 5), dtype=int)))
    a.obs["sample"] = "one"
    a.obs["qc_pass"] = True
    a.obs["qc_reason"] = ""
    a.obs["n_genes_by_counts"] = a.obs["total_counts"] = 5
    a.obs["pct_counts_mt"] = 0
    r = s03_doublets.S03DoubletDetection().run(a, {"score_threshold": .4 if mode == "manual" else 0}, str(tmp_path))
    assert r.success and a.obs.scrublet_call.sum() == 1
    assert r.artifacts["mix_recovered"] == int(mode == "auto")
    assert a.obs.doublet_candidate.sum() == int(mode == "failed")
    a.write_h5ad(tmp_path / "a.h5ad")
    a = ad.read_h5ad(tmp_path / "a.h5ad")
    default = S04FilterCells().run(a, {}, str(tmp_path))
    assert default.adata.n_obs == 999
    if mode == "auto":
        assert default.artifacts["retained_mixture"] == 1
        assert S04FilterCells().run(a, {"filter_doublets": False}, str(tmp_path)).artifacts["retained_mixture"] == 1
        assert not S04FilterCells().run(a, {"filter_candidates": "False"}, str(tmp_path)).success
        version = a.uns["scatelier_doublets"].pop("review_version")
        assert not S04FilterCells().run(a, {}, str(tmp_path)).success
        a.uns["scatelier_doublets"]["review_version"] = version
        a.obs.loc[a.obs.doublet_mix_call, "doublet_candidate"] = True
        assert not S04FilterCells().run(a, {"filter_candidates": True}, str(tmp_path)).success
        a.obs.loc[a.obs.doublet_mix_call, "doublet_candidate"] = False
        extra = S04FilterCells().run(a, {"filter_mixture": True}, str(tmp_path))
        assert extra.adata.n_obs == 998 and extra.artifacts["excluded_mixture"] == 1
        primary = S04FilterCells().run(a, {"filter_mixture": True, "filter_recovered": False}, str(tmp_path))
        assert primary.adata.n_obs == 999 and not primary.artifacts["filter_mixture"]
        assert S04FilterCells().run(a, {"filter_mixture": "false"}, str(tmp_path)).adata.n_obs == 999
        a.uns["scatelier_doublets"]["mix_recovered"] = 0
        assert not S04FilterCells().run(a, {}, str(tmp_path)).success
        a.uns["scatelier_doublets"]["mix_recovered"] = 1
        a.obs["doublet_mix_call"] = False
        assert not S04FilterCells().run(a, {}, str(tmp_path)).success
    assert a.obs.doublet_priority.sum() == r.artifacts["priority_candidates"] == int(mode == "failed")
    assert r.artifacts["low_coverage_libraries"] == int(mode != "manual")
    discard_derived_state(a, "s02_qc", {"s03_doublets"})
    assert "doublet_priority" not in a.obs
    assert "doublet_mix_call" not in a.obs and "doublet_mix_pct" not in a.obs


def test_protein_panel_and_hash_alignment(monkeypatch, tmp_path):
    path = Path(__file__).resolve().parents[2] / "scripts"
    monkeypatch.syspath_prepend(str(path))
    tool = runpy.run_path(str(path / "check_protein_review.py"))
    p = pd.DataFrame(1., index=range(100), columns=[*tool["PANEL"], *map(str, range(100))])
    p.loc[0, list(tool["PANEL"])] = 3
    p.loc[1:3, ["CD1c", "CD11c", "HLA-DR"]] = 64
    p.loc[2, "CD19"] = p.loc[4, "CD14"] = 64
    single = pd.Series(True, index=p.index)
    single[3] = False
    y, n = tool["protein_masks"](p, single)
    assert y.index[y].tolist() == [1] and n.index[n].tolist() == [4]
    with pytest.raises(ValueError):
        tool["protein_masks"](p.drop(columns="CD88"), single)
    calls, tags = tmp_path / "calls.csv", tmp_path / "tags.csv"
    calls.write_text("cell_id,predicted_doublet,scrublet_call,doublet_mix_call,doublet_recovered,doublet_candidate\n"
                     "01,False,False,,False,False\n02,True,True,,False,False\n")
    tags.write_text("cell_id,hash\n02,Doublet\n01,Singlet\n")
    assert tool["audit"](calls, calls, tags)["calls"]["after"]["tp"] == 1
    newer = tmp_path / "v3.csv"
    frame = pd.read_csv(calls, dtype=str, keep_default_na=False)
    frame["doublet_priority"] = ["True", "False"]
    frame.to_csv(newer, index=False)
    with pytest.raises(ValueError, match="Priority"):
        tool["audit"](calls, newer, tags, refit=True)
    frame["doublet_candidate"] = frame.doublet_priority
    frame.to_csv(newer, index=False)
    report = tool["audit"](calls, newer, tags, refit=True)
    assert report["priority"]["extra_conflicts"] == 1
    assert report["default_exclusions_before_qc"]["extra_conflicts"] == 0
    tags.write_text("cell_id,hash\n02,Doublet\n1,Singlet\n")
    with pytest.raises(ValueError):
        tool["audit"](calls, calls, tags)


def test_bilingual_methods():
    steps = {"s10_annotation": dict(method="rare_immune", bridge_version=myeloid.BRIDGE, bridge_updates=3,
                                    precursor_version=state_mapping.PRECURSOR_VERSION, precursor_updates=1),
             "s03_doublets": dict(tested_cells=1000, review_version="joint-v3", mix_version=profile_mixture.VERSION,
                                   cross_model=doublet_review.VERSION, cross_cells=1000, priority_candidates=4,
                                   low_coverage_libraries=1, mix_cells=1000, mix_recovered=2)}
    snap = {"completed_steps": list(steps),
            "step_results": {k: {"status": "success", "artifacts": v} for k, v in steps.items()}}
    for lang in ("zh", "en"):
        assert all(v in render_methods(snap, {}, lang=lang) for v in
                   (profile_mixture.VERSION, myeloid.BRIDGE, state_mapping.PRECURSOR_VERSION, doublet_review.VERSION, "0.75"))
