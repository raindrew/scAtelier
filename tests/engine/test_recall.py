"""Regression checks for sensitivity, abstention and survivor accounting."""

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
from scatelier.engine.shared import myeloid
from scatelier.engine.shared.doublet_review import fallback_calls, review_tiers
from scatelier.engine.shared.qc import recommend_qc, retention_audit


def test_low_rna_protects_one_default_floor_only():
    a = ad.AnnData(np.ones((106, 1)))
    a.obs["sample"] = "s"
    a.obs["total_counts"] = np.r_[np.linspace(520, 2200, 100), 400, 800, 250, 400, 400, 400]
    a.obs["n_genes_by_counts"] = np.r_[np.linspace(220, 800, 100), 240, 180, 210, 199, 230, 210]
    a.obs["pct_counts_mt"] = [3] * 104 + [28, 3]
    a.obs["pct_counts_hb"] = [0] * 105 + [90]
    a.var["mt"] = True
    a.obs["reference_label"] = "a"
    recommend_qc(a, {})
    baseline = a.obs.qc_pass.copy()
    old = retention_audit(a.obs, "sample")[0]
    options = {"qc_method": "low_rna"}
    recommend_qc(a, options)
    assert a.obs.qc_pass.iloc[-6:].tolist() == [True, True, False, False, False, False]
    assert a.obs.qc_low_rna_kept.equals(a.obs.qc_pass & ~baseline)
    assert a.obs.qc_floor_reason.iloc[-6:-4].tolist() == ["total_counts", "n_genes_by_counts"]
    audit = retention_audit(a.obs, "sample")[0]
    assert audit.low_rna_kept.sum() == 2 and audit.above_mt_limit.sum() == 1
    assert audit.fixed_failed.equals(old.fixed_failed)
    assert audit.fixed_pass_pct.equals(old.fixed_pass_pct)
    assert audit.pass_low_pct.iloc[0] < audit.pass_pct.iloc[0] < audit.pass_high_pct.iloc[0]
    a.obs.drop(columns="reference_label", inplace=True)
    recommend_qc(a, dict(options, _sample_qc_params={"s": {"min_ncount": 500}}))
    assert a.obs.qc_low_rna_kept.iloc[-6:-4].tolist() == [False, True]
    recommend_qc(a, dict(options, min_ncount=600, min_nfeature=210))
    assert not a.obs.qc_low_rna_kept.any()
    a.var["mt"] = False
    recommend_qc(a, options)
    assert not a.obs.qc_low_rna_kept.any()


def test_guarded_mt_review_is_separate_and_respects_manual_cap():
    a = ad.AnnData(np.ones((120, 1)))
    a.obs["sample"] = "a"
    a.obs["total_counts"] = np.arange(120) * 10 + 800
    a.obs["n_genes_by_counts"] = np.arange(120) * 4 + 400
    a.obs["pct_counts_mt"] = [0] * 45 + [.15] * 20 + [4] * 50 + [6, 7, 8, 12, 25]
    a.obs["reference_label"] = "Mono"
    a.obs["pct_counts_hb"] = [0] * 115 + [90, 0, 0, 0, 0]
    recommend_qc(a, {"max_mt_percent": 7})
    before = a.obs.qc_pass.copy()
    recommend_qc(a, {"qc_method": "low_rna", "max_mt_percent": 7})
    assert a.obs.qc_mt_kept.equals(a.obs.qc_pass & ~before)
    assert a.obs.qc_pass.iloc[-5:].tolist() == [False, True, False, False, False]
    assert not (a.obs.qc_mt_kept & (a.obs.qc_boundary_review | a.obs.qc_low_rna_kept)).any()
    audit, _ = retention_audit(a.obs, "sample")
    assert audit.mt_kept.sum() == 51 and audit.above_mt_limit.sum() == 3
    assert audit.fixed_failed.sum() == 3 and audit.adaptive_only.sum() == 1


@pytest.mark.parametrize("threshold", [None, .8])
def test_joint_calls_and_watch_survive_checkpoint(monkeypatch, tmp_path, threshold):
    observed = np.r_[np.linspace(.01, .09, 997), .17, .24, .32]
    sim = np.linspace(.1, .3, 1000)
    pair = np.r_[np.zeros(997), .85, .75, .95]

    class Primary:
        threshold_ = threshold
        doublet_scores_sim_ = sim

        def scrub_doublets(self, **kwargs):
            return observed, None if threshold is None else observed > threshold

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=lambda *a, **k: Primary()))
    monkeypatch.setattr(s03_doublets, "cross_scores", lambda x, ids: pair)
    a = ad.AnnData(sparse.csr_matrix(np.ones((1000, 5), dtype=int)))
    a.obs["sample"] = "a"
    a.obs["qc_pass"] = True
    a.obs["qc_reason"] = ""
    a.obs["n_genes_by_counts"] = a.obs["total_counts"] = 5
    a.obs["pct_counts_mt"] = 0
    result = s03_doublets.S03DoubletDetection().run(a, {}, str(tmp_path))
    assert result.success and result.artifacts["total_doublets"] == 1
    assert result.artifacts["fallback_calls"] == int(threshold is None)
    assert a.obs.scrublet_call.isna().sum() == (1000 if threshold is None else 0)
    assert not a.obs.scrublet_call.any()
    a.write_h5ad(tmp_path / "checkpoint.h5ad")
    a = ad.read_h5ad(tmp_path / "checkpoint.h5ad")
    assert a.obs.doublet_recovered.iloc[-1] and a.obs.doublet_candidate.iloc[-2] and a.obs.doublet_watch.iloc[-3]
    assert a.obs.doublet_sim_pct.iloc[-3:].tolist() == [35., 70., 100.]
    assert result.artifacts["simulated_ranks"] == a.n_obs
    assert pd.read_csv(tmp_path / "03-doublets/doublet_candidates.csv").tier.tolist() == [
        "recovered", "candidate", "watch"]
    result = S04FilterCells().run(a, {}, str(tmp_path))
    assert result.adata.n_obs == 999 and result.artifacts["excluded_recovered"] == 1
    result = S04FilterCells().run(a, {"filter_candidates": True}, str(tmp_path))
    assert result.adata.n_obs == 998 and result.adata.obs.doublet_watch.sum() == 1
    result = S04FilterCells().run(a, {"filter_recovered": False}, str(tmp_path))
    assert result.adata.n_obs == 1000 and result.artifacts["retained_recovered"] == 1
    assert bool(result.warnings) == (threshold is None)
    assert a.obs.predicted_doublet.sum() == 1
    assert not S04FilterCells().run(a, {"filter_recovered": False, "filter_candidates": True}, str(tmp_path)).success
    assert a.uns["scatelier_doublets"]["review_version"] == "joint-v3"
    a.uns["scatelier_doublets"].update(review_version="joint-v2", cross_model="pair-trees-v1")
    assert S04FilterCells().run(a, {"filter_recovered": False}, str(tmp_path)).adata.n_obs == 1000
    assert S04FilterCells().run(a, {"filter_candidates": True}, str(tmp_path)).adata.n_obs == 998


def test_joint_review_abstains_on_ties_or_weak_evidence():
    observed = np.r_[np.linspace(0, .1, 950), np.full(50, .35)]
    sim = np.linspace(.1, .3, 1000)
    cross = np.linspace(0, 1, 1000)
    primary = np.zeros(1000, dtype=bool)
    assert not review_tiers(observed, sim, cross, primary, 0)[0].any()
    observed[-51] = .35
    assert fallback_calls(observed, sim, cross) is None
    observed[-51:-1] = .03
    assert not review_tiers(observed, sim, cross, primary, .01)[0].any()
    for bad in (np.ones(1000), np.full(1000, np.nan), cross[:999]):
        assert fallback_calls(observed, sim, bad) is None
        assert not review_tiers(observed, sim, bad, primary, 0)[0].any()


def test_joint_extreme_tail_requires_separation_and_never_splits_ties():
    obs = np.r_[np.linspace(.01, .09, 995), .22, .28, .295, .30, .31]
    sim = np.linspace(.1, .3, 1000)
    primary = np.zeros(1000, dtype=bool)
    cross = np.r_[np.zeros(995), .86, .86, .849, .85, .95]
    recovered, candidates, watch, _ = review_tiers(obs, sim, cross, primary, .001)
    assert np.flatnonzero(recovered).tolist() == [998, 999]
    assert np.flatnonzero(candidates).tolist() == [995, 996, 997]
    assert not (watch & (recovered | candidates)).any()
    assert not review_tiers(obs, sim, cross, primary, .01)[0].any()
    assert review_tiers(obs, sim[:999], cross, primary, 0)[0].sum() == 1
    cross[-12:-1] = .86
    obs[-12:] = .31
    assert np.flatnonzero(review_tiers(obs, sim, cross, primary, 0)[0]).tolist() == [999]


def test_zero_mt_per_capture_does_not_authorize_low_rna_protection():
    a = ad.AnnData(np.ones((204, 1)))
    a.var["mt"] = True
    a.obs["sample"] = np.repeat(["missing", "measured"], 102)
    a.obs["reference_label"] = "external"
    a.obs["total_counts"] = np.tile(np.r_[np.linspace(520, 2200, 100), 800, 700], 2)
    a.obs["n_genes_by_counts"] = np.tile(np.r_[np.linspace(220, 800, 100), 180, 40], 2)
    a.obs["total_counts_mt"] = np.repeat([0, 5], 102)
    a.obs["pct_counts_mt"] = 100 * a.obs.total_counts_mt / a.obs.total_counts
    _, warnings = recommend_qc(a, {"qc_method": "low_rna"})
    assert warnings and a.uns["scatelier_qc"]["zero_mt_libraries"] == 1
    assert a.uns["scatelier_qc"]["mt_available"]
    assert np.flatnonzero(a.obs.qc_low_rna_kept).tolist() == [202]
    table, _ = retention_audit(a.obs, "sample")
    assert table.set_index("sample").gene_floor_only.to_dict() == {"missing": 2, "measured": 1}
    assert table.fixed_failed.tolist() == [2, 2]
    assert table.passing.sum() == 201
    a.obs["total_counts_mt"] = 0
    a.obs["pct_counts_mt"] = 0
    recommend_qc(a, {"qc_method": "low_rna"})
    assert not a.uns["scatelier_qc"]["mt_available"]
    assert not a.obs.qc_low_rna_kept.any()


def test_matched_resident_overlap_requires_full_consensus(monkeypatch):
    index = list("abcdefg")
    x = pd.DataFrame(0., index=index, columns=myeloid.GENES)
    x.loc[:, ["CD1C", "CD1E", "HLA-DRA", "CD74", "LYZ", "CTSS", "C1QA", "C1QB", "C1QC"]] = 1.
    x.loc["b", "CD1E"] = 0
    x.loc["c", "MS4A1"] = 1.
    result = pd.DataFrame(dict(myeloid_prediction="DC2", myeloid_score=.7, myeloid_applied=False,
                               myeloid_label=["Unknown"] * 5 + ["Monocytes", "Macrophages"],
                               rare_rule="", sorted_margin=.01), index=index)
    fine = pd.DataFrame({"prediction": "DC"}, index=index)
    fine.loc["e", "prediction"] = "pDC"

    def classify(features, tissue):
        labels = pd.Series("DC2", index=features.index)
        if tissue == "blood":
            labels.loc["d"] = "Monocytes"
        return labels, None

    monkeypatch.setattr(myeloid, "classify", classify)
    myeloid._consensus(x, myeloid.features(x), result, fine, "gut", ())
    assert result.index[result.dc2_consensus].tolist() == ["a"]
    assert result.dc2_before_consensus.loc["a"] == "Unknown"
    assert result.dc2_votes.loc["d"] == 2
    assert result.myeloid_label.tolist() == ["DC2"] + ["Unknown"] * 4 + ["Monocytes", "Macrophages"]
    x.loc["a", ["CD1C", "CD1E"]] = 0.
    x.loc["a", ["CLEC10A", "FCER1A"]] = 1.
    result.loc["a", ["myeloid_label", "rare_rule", "myeloid_applied"]] = ["Unknown", "", False]
    myeloid._consensus(x, myeloid.features(x), result, fine, "lung", ())
    assert not result.dc2_consensus.any()
    x.loc["a", "CD1C"] = 1.
    myeloid._consensus(x, myeloid.features(x), result, fine, "lung", ())
    assert result.index[result.dc2_consensus].tolist() == ["a"]


@pytest.mark.parametrize("missing", [(), ("C5AR1",)])
def test_cross_tissue_needs_votes_lineage_and_sorted_support(missing):
    x = pd.DataFrame(0., index=list("abcdefgh"), columns=myeloid.GENES)
    x.loc[:, ["CD1C", "HLA-DRA", "CD74", "LYZ", "CTSS"]] = 1.
    x.loc["e", "S100A9"] = 1.
    x.loc["f", "CD1C"] = 0.
    x.loc["g", ["C1QA", "C1QB", "C1QC"]] = 1.
    labels = ["DC", "Monocytes", "DC", "DC", "DC", "Unknown", "DC", "DC"]
    result = pd.DataFrame(dict(myeloid_prediction="DC2", myeloid_score=.9, myeloid_applied=False,
                               myeloid_label=labels, dc2_votes=[2, 3, 1, 3, 3, 3, 3, 2],
                               sorted_margin=[.1, .1, .2, .05, .1, .1, .1, .1]), index=x.index)
    fine = pd.DataFrame({"prediction": ["DC2"] * 7 + ["Other"]}, index=x.index)
    myeloid._consensus(x, myeloid.features(x), result, fine, "cross_tissue", missing)
    assert result.index[result.dc2_consensus].tolist() == ([] if missing else ["a"])
    assert result.dc2_before_consensus.tolist() == labels
    assert bool(myeloid.describe("cross_tissue", missing)["consensus_missing"]) == bool(missing)


def test_methods_identify_joint_fallback_and_cross_reference():
    inputs = {
        "s02_qc": dict(qc_method="low_rna", qc_low_rna_kept=11),
        "s03_doublets": dict(tested_cells=1200, total_doublets=4, fallback_libraries=1, fallback_cells=1200,
                             review_version="joint-v2", scrublet_calls=0, doublet_recovered=4,
                             doublet_watch=6, fallback_calls=4),
        "s10_annotation": dict(method="rare_immune", immune_tissue="cross_tissue",
                               dc2_consensus_updates=6, dc2_calls=28),
    }
    snap = {"step_results": {k: {"status": "success", "artifacts": v} for k, v in inputs.items()},
            "completed_steps": list(inputs)}
    for lang in ("zh", "en"):
        text = render_methods(snap, {}, lang=lang)
        assert all(x in text for x in ("joint-v2", "P75", "dc2-consensus-v1", "CD1C", "300–499"))
        assert "P95" not in text


def test_methods_identify_current_rules_and_reference_coverage():
    inputs = {
        "s02_qc": dict(qc_reference_cells=1000, n_cells_before=1200, qc_zero_mt_libraries=1),
        "s03_doublets": dict(tested_cells=1100, cross_cells=1100, review_version="joint-v3",
                             cross_model="pair-trees-v2", doublet_recovered=3, total_doublets=4),
        "s10_annotation": dict(method="rare_immune", immune_tissue="gut",
                               dc2_consensus_version=myeloid.MATCHED_CONSENSUS, dc2_consensus_updates=1),
    }
    snap = {"step_results": {k: {"status": "success", "artifacts": v} for k, v in inputs.items()},
            "completed_steps": list(inputs)}
    for lang in ("zh", "en"):
        text = render_methods(snap, {}, lang=lang)
        assert all(x in text for x in ("1000/1200", "pair-trees-v2", "joint-v3", "P95", "dc2-consensus-v2"))
        assert "joint-v2" not in text
