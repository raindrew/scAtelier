"""Regression coverage for label-blind review and opt-in removal."""

import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.modules import s03_doublets
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.shared import myeloid
from scatelier.engine.shared.doublet_review import cross_scores, joint_candidates
from scatelier.engine.shared.qc import recommend_qc, retention_audit


def test_scaled_bounds_only_retain_borderline_cells_inside_hard_limits():
    a = ad.AnnData(np.ones((43, 3)))
    a.obs["sample"] = "a"
    a.obs["total_counts"] = 2000
    a.obs["n_genes_by_counts"] = 800
    a.obs["pct_counts_mt"] = [2, 3, 4, 5] * 10 + [10, 22, 30]
    a.obs["reference_label"] = ["A"] * 20 + ["B"] * 23
    recommend_qc(a, {"qc_method": "adaptive_raw"})
    old = a.obs.qc_pass.copy()
    assert not old.iloc[-3]
    recommend_qc(a, {})
    assert a.obs.qc_pass.iloc[-3:].tolist() == [True, False, False]
    assert (a.obs.qc_pass & ~old).equals(a.obs.qc_boundary_review)
    table, gap = retention_audit(a.obs, "sample")
    assert table.boundary_retained.tolist() == [0, 1] and gap == 8.7
    assert table.fixed_failed.tolist() == [0, 1]
    assert table.adaptive_only.tolist() == [0, 1]
    assert table.fixed_pass_pct.iloc[-1] == pytest.approx(100 * 22 / 23)
    recommend_qc(a, {"max_mt_percent": 9})
    assert not a.obs.qc_boundary_review.any() and not a.obs.qc_pass.iloc[-3]
    recommend_qc(a, {"qc_method": "manual"})
    assert not a.obs.qc_boundary_review.any()


def test_review_methods_cover_both_languages_and_do_not_relabel_old_runs():
    from scatelier.engine.methods import render_methods

    inputs = {
        "s02_qc": dict(qc_method="adaptive", qc_mad_scale=1.4826, qc_boundary_review=6),
        "s03_doublets": dict(tested_cells=300, total_doublets=8, cross_cells=300, doublet_candidates=9),
        "s04_filter": dict(filter_candidates=True, excluded_candidates=9),
        "s10_annotation": dict(method="rare_immune", immune_tissue="gut", sorted_version="sorted-v1",
                               sorted_updates=1, sorted_conflicts=23, sorted_skipped=0),
    }
    snap = {"step_results": {k: {"status": "success", "artifacts": v} for k, v in inputs.items()},
            "completed_steps": list(inputs)}
    for lang, message in (("en", "removed by choice"), ("zh", "按用户选择")):
        text = render_methods(snap, {}, lang=lang)
        assert all(key in text for key in ("1.4826", "sorted-v1", "pair-trees-v1", message))
    inputs["s02_qc"].pop("qc_mad_scale")
    assert "1.4826" not in render_methods(snap, {}, lang="en")


def test_pair_review_is_sparse_deterministic_and_invariant_to_input_order(monkeypatch):
    from sklearn.ensemble import ExtraTreesRegressor
    original = ExtraTreesRegressor.fit
    folds = []

    def fit(model, features, targets):
        assert model.criterion == "squared_error" and model.max_features == "sqrt"
        assert set(targets) == {False, True}
        folds.append(len(targets))
        return original(model, features, targets)

    monkeypatch.setattr(ExtraTreesRegressor, "fit", fit)
    rng = np.random.default_rng(21)
    x = sparse.csr_matrix(rng.poisson(.45, size=(215, 64)))
    ids = np.arange(x.shape[0]).astype(str)
    order = rng.permutation(x.shape[0])
    result = cross_scores(x, ids)
    assert len(folds) == 3
    assert np.all((result >= 0) & (result <= 1))
    with pytest.raises(ValueError, match="unique"):
        cross_scores(x, ["duplicate"] * len(ids))
    np.testing.assert_allclose(cross_scores(x[order].toarray(), ids[order]), result[order])
    assert np.isfinite(result).all() and np.ptp(result) > 0
    assert cross_scores(x[:199], ids[:199]) is None
    assert cross_scores(x[:, :30], ids) is None


def test_weak_simulations_never_force_primary_or_review_calls():
    x = np.linspace(0, 1, 100)
    extra, auc = joint_candidates(x, x, np.ones_like(x))
    assert auc == .5 and not extra.any()


def test_secondary_is_nullable_audited_and_removal_is_explicit(monkeypatch, tmp_path):
    class Primary:
        threshold_ = .8
        doublet_scores_sim_ = np.linspace(.3, .8, 100)

        def __init__(self, *args, **kwargs):
            pass

        def scrub_doublets(self, **kwargs):
            self.scores = np.r_[np.zeros(27), .62, .71, .95]
            return self.scores, self.scores > self.threshold_

        def call_doublets(self, threshold):
            self.threshold_ = threshold
            return self.scores > threshold

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=Primary))
    monkeypatch.setattr(s03_doublets, "cross_scores", lambda x, ids: np.r_[np.ones(27), .49, .8, .9])
    a = ad.AnnData(sparse.csr_matrix(np.ones((31, 5), dtype=int)))
    a.obs["sample"] = "a"
    a.obs["qc_pass"] = np.arange(31) > 0
    a.obs["qc_reason"] = ""
    a.obs["n_genes_by_counts"] = a.obs["total_counts"] = 5
    a.obs["pct_counts_mt"] = 0
    step = s03_doublets.S03DoubletDetection()
    q = step.run(a, {"min_cells": 10}, str(tmp_path))
    assert q.success and q.artifacts["doublet_candidates"] == q.artifacts["total_doublets"] == 1
    assert pd.isna(a.obs.doublet_candidate.iloc[0])
    assert a.obs.doublet_candidate.iloc[-3:].tolist() == [False, True, False]
    assert pd.read_csv(tmp_path / "03-doublets/doublet_candidates.csv").cell_id.tolist() == [29]
    a.write_h5ad(tmp_path / "restore.h5ad")
    a = ad.read_h5ad(tmp_path / "restore.h5ad")
    assert S04FilterCells().run(a, {}, str(tmp_path)).adata.n_obs == 29
    filt = S04FilterCells().run(a, {"filter_candidates": True}, str(tmp_path))
    assert filt.adata.n_obs == 28 and filt.artifacts["excluded_candidates"] == 1
    assert pd.read_csv(tmp_path / "01-qc/cell_filter_decisions.csv").reason.iloc[29] == "doublet_candidate"
    manual = step.run(a, {"min_cells": 10, "score_threshold": .7}, str(tmp_path))
    assert manual.success and manual.artifacts["cross_cells"] == 0
    assert a.obs.doublet_candidate.isna().all()
    assert not S04FilterCells().run(a, {"filter_candidates": True}, str(tmp_path)).success


@pytest.mark.parametrize("missing", [(), ("CD1C",)])
def test_sorted_centroids_confirm_only_strong_eligible_dc2(monkeypatch, missing):
    x = pd.DataFrame(0., index=list("abcde"), columns=myeloid.GENES)
    x.loc[:, ["CD1C", "CLEC10A", "FCER1A", "HLA-DRA", "CD74"]] = 2.
    x.loc["e"] = 0
    x.loc["e", ["CD14", "FCN1", "S100A8"]] = 3.
    result = pd.DataFrame({"cell_type": ["Unknown", "Unknown", "T cells", "DC", "DC"],
                           "rare_rule": ["", "", "", "migratory", "cDC2"], "rare_markers": ""}, index=x.index)
    monkeypatch.setattr(myeloid, "classify", lambda *_: (pd.Series("DC2", index=x.index),
                                                        pd.Series([.96, .67, .97, .91, .91], index=x.index)))
    myeloid.apply_review(x, result, pd.DataFrame({"label": "Unknown"}, index=x.index), "gut", missing=missing)
    assert result.myeloid_initial.tolist() == ["Unknown", "Unknown", "T cells", "DC", "DC2"]
    if missing:
        assert result.sorted_margin.isna().all() and not result.myeloid_applied.any()
    else:
        assert result.sorted_review.tolist() == ["revised", "", "", "", "discordant"]
        assert result.myeloid_label.tolist() == ["DC2", "Unknown", "T cells", "DC", "DC2"]
        assert result.cell_type.tolist() == ["DC", "Unknown", "T cells", "DC", "DC"]
