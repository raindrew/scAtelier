"""The review must never change which cells trained a model or received a call."""

import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules import s03_doublets
from scatelier.engine.shared import stable_review as review
from scatelier.engine.shared.doublet_review import cross_scores
from scatelier.engine.shared.samples import apply_cell_metadata


def test_excluded_queries_cannot_train_pair_model():
    counts = sparse.csr_matrix(np.random.default_rng(9).poisson(.8, (230, 75)))
    ids = np.arange(220).astype(str)
    primary = cross_scores(counts[:220], ids)
    fitted, scores = cross_scores(counts[:220], ids, queries=counts[220:])
    again, reversed_scores = cross_scores(counts[:220], ids, queries=counts[229:219:-1])
    np.testing.assert_array_equal(primary, fitted)
    np.testing.assert_array_equal(primary, again)
    np.testing.assert_array_equal(scores, reversed_scores[::-1])
    assert scores.shape == (10,) and np.all((scores >= 0) & (scores <= 1))


def test_only_adaptive_mt_inside_guardrails():
    data = ad.AnnData(np.zeros((9, 1)))
    data.uns["scatelier_qc"] = dict(method="adaptive", batch_key="batch")
    obs = data.obs
    obs["batch"] = "a"
    obs["total_counts"] = [1200, 1200, 1200, 1200, 1200, 1200, 2000, 810, 1200]
    obs["n_genes_by_counts"] = [500] * 5 + [499, 600, 500, 500]
    obs["pct_counts_mt"] = [15, 16] + [10] * 7
    obs["pct_counts_hb"] = [20] * 8 + [21]
    obs["qc_reason"] = "pct_counts_mt"
    obs["qc_pass"] = obs.index == "2"
    obs["qc_adaptive_only"] = obs.index != "3"
    obs.loc["4", "qc_reason"] = "pct_counts_mt;total_counts"
    assert np.flatnonzero(review.review_mask(data, "batch")).tolist() == [0]
    assert not review.review_mask(data, "other").any()
    for method in ("adaptive_mt", "manual", "fixed"):
        data.uns["scatelier_qc"]["method"] = method
        assert not review.review_mask(data, "batch").any()


def test_projection_rejects_missing_panel_and_blank_query():
    rng = np.random.default_rng(1)
    source = sparse.csr_matrix(rng.poisson(1, (500, 240)))
    target = sparse.vstack([source[:1], sparse.csr_matrix((1, 240))])
    assert not list(review._neighbors(source, target, np.ones(240, bool)))
    votes = list(review._neighbors(source, target, np.zeros(240, bool)))
    assert len(votes) == 2
    for indices, valid in votes:
        assert indices.shape == (2, 15) and not valid[1]


@pytest.fixture
def core(monkeypatch):
    data = ad.AnnData(sparse.csr_matrix((1006, 250)))
    data.var[["mt", "ribo", "hb"]] = False
    data.uns["scatelier_qc"] = dict(method="adaptive", batch_key="sample")
    data.uns["scatelier_doublets"] = dict(batch_key="sample", stable_pair_scored=6)
    obs = data.obs
    obs["sample"] = ["a"] * 500 + ["b"] * 500 + ["a"] * 5 + ["b"]
    obs["total_counts"] = 1200
    obs["n_genes_by_counts"] = 610
    obs["pct_counts_mt"] = 9
    obs["qc_reason"] = "pct_counts_mt"
    obs["qc_pass"] = np.arange(len(obs)) < 1000
    obs["qc_adaptive_only"] = ~obs.qc_pass
    obs["qc_pair_max"] = [np.nan] * 1000 + [.04, .03, .06, .1, .01, .05]
    obs["HTO_classification.global"] = pd.Categorical(
        [None] * 1000 + ["Singlet", "Doublet", "Negative", "Singlet", None, "SINGLET"])
    obs["doublet_status"] = np.where(obs.qc_pass, "tested", "qc_excluded")
    obs["doublet_cross_score"] = .1
    for col in ["doublet_candidate", "doublet_watch", "predicted_doublet", "qc_rna_review"]:
        obs[col] = False
    kept = data[obs.qc_pass].copy()
    kept.uns["scatelier_filter"] = {}

    def neighbors(source, target, exclude):
        assert source.shape == (500, 250)
        for start in (0, 15):
            yield np.tile(np.arange(start, start + 15), (target.shape[0], 1)), np.ones(target.shape[0], bool)

    monkeypatch.setattr(review, "_neighbors", neighbors)
    stats = review.prepare_review(data, kept, np.ones(250, bool))
    assert stats == {"stable_queries": 6, "stable_neighbors": 5}
    kept.obs["leiden"] = ["0"] * 500 + ["1"] * 500
    kept.obs["cell_type"] = ["Monocytes"] * 500 + ["T Cells"] * 500
    return kept


def test_projection_roundtrip_is_separate_and_revotes(core, tmp_path):
    path = tmp_path / "review.h5ad"
    core.write_h5ad(path)
    data = ad.read_h5ad(path)
    before = data.obs.copy()
    report = review.report_review(data, tmp_path)
    pd.testing.assert_frame_equal(data.obs, before)
    assert report["stable_suggested"] == 5 and report["stable_tagged"] == 2 and report["stable_conflicts"] == 1
    summary = pd.read_csv(tmp_path / "stable_composition.csv").set_index("library")
    assert summary.cell_type.to_dict() == {"a": "Monocytes", "b": "T Cells"}
    assert summary.primary.sum() == data.n_obs and summary.sensitivity_only.sum() == data.n_obs + 2
    results = pd.read_csv(tmp_path / "stable_review.csv").set_index("cell_id")
    assert results.review_status.to_dict() == {
        1000: "supported", 1001: "tag_conflict", 1002: "rna_only",
        1003: "pair_risk", 1004: "rna_only", 1005: "supported",
    }
    links = data.uns["scatelier_filter"]["stable_review"]["neighbors"]
    data.obs["leiden"] = data.obs.leiden.astype(str)
    data.obs.loc[data.obs_names[links[0, 0, :4]], "leiden"] = "2"
    data.obs["cell_type"] = data.obs.cell_type.astype(str)
    data.obs.loc[data.obs["sample"] == "b", "cell_type"] = "Unknown"
    assert review.report_review(data, tmp_path)["stable_suggested"] == 0
    assert pd.read_csv(tmp_path / "stable_composition.csv").tag_supported.sum() == 0


def test_conflicting_or_missing_hash_never_adds_counts(core, tmp_path):
    saved = core.uns["scatelier_filter"]["stable_review"]
    saved["tags"][:] = "unavailable"
    report = review.report_review(core, tmp_path)
    assert report["stable_suggested"] == 5 and report["stable_tagged"] == 0
    saved["tags"][:] = "singlet"
    saved["neighbors"][0, 0] = 0
    saved["neighbors"][1] = saved["neighbors"][-1]
    saved["neighbors"][2, 0, 0] = -1
    saved["pair_max"][4] = np.nan
    assert review.report_review(core, tmp_path)["stable_tagged"] == 1


def test_stale_or_incomplete_checkpoint_does_not_issue_suggestions(core, tmp_path):
    assert not review.report_review(core[::-1].copy(), tmp_path)
    saved = core.uns["scatelier_filter"]["stable_review"]
    saved["ids"][0] = saved["ids"][1]
    assert not review.report_review(core, tmp_path)
    del saved["state"]
    assert not review.report_review(core, tmp_path)
    del core.uns["scatelier_filter"]
    assert not review.report_review(core, tmp_path)
    assert not list(tmp_path.glob("*.csv"))


def test_incomplete_tag_metadata_survives_filter(tmp_path):
    data = ad.AnnData(np.ones((3, 2)))
    csv = tmp_path / "hash.csv"
    csv.write_text("id,HTO_classification.global\n2,Singlet\n1,\n0,\n")
    apply_cell_metadata(data, csv)
    assert data.obs["HTO_classification.global"].iloc[2] == "Singlet"
    checkpoint = tmp_path / "filtered.h5ad"
    data[:2].copy().write_h5ad(checkpoint)
    assert ad.read_h5ad(checkpoint).obs["HTO_classification.global"].isna().all()


@pytest.mark.parametrize("mode", ["automatic", "manual", "failed", "weak"])
def test_held_out_is_not_a_negative_or_a_training_cell(monkeypatch, tmp_path, mode):
    observed = np.linspace(.01, .09, 500)

    class Primary:
        threshold_ = .15
        doublet_scores_sim_ = np.linspace(.1, .3, 500) if mode != "weak" else np.linspace(.01, .09, 500)

        def scrub_doublets(self, **kwargs):
            return observed, observed > self.threshold_

        def call_doublets(self, threshold):
            return observed > threshold

    def fit(counts, ids, queries=None):
        assert counts.shape[0] == len(ids) == 500
        if queries is None:
            return np.zeros(500)
        assert mode == "automatic" or mode == "failed"
        if mode == "failed":
            raise ValueError("projection unavailable")
        assert queries.shape == (1, 600)
        return np.zeros(500), np.array([.01])

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=lambda *a, **k: Primary()))
    monkeypatch.setattr(s03_doublets, "cross_scores", fit)
    data = ad.AnnData(sparse.csr_matrix(np.full((501, 600), 2, dtype=int)))
    data.uns["scatelier_qc"] = dict(method="adaptive", batch_key="sample")
    obs = data.obs
    obs["sample"] = "a"
    obs["total_counts"] = 1200
    obs["n_genes_by_counts"] = 600
    obs["pct_counts_mt"] = 9
    obs["qc_pass"] = np.arange(len(obs)) < 500
    obs["qc_adaptive_only"] = ~obs.qc_pass
    obs["qc_reason"] = np.where(obs.qc_pass, "", "pct_counts_mt")
    params = {"score_threshold": .15} if mode == "manual" else {}
    monkeypatch.setattr("scatelier.engine.shared.lineage_qc.lineage_mask",
                        lambda a, batch: ~a.obs.qc_pass.to_numpy())
    result = s03_doublets.S03DoubletDetection().run(data, params, str(tmp_path))
    assert result.success and result.artifacts["tested_cells"] == 500
    assert pd.isna(obs.doublet_coex_call.iloc[-1])
    assert result.artifacts["coex_recovered"] == obs.doublet_coex_call.sum() == 0
    assert obs.doublet_status.iloc[-1] == "qc_excluded" and pd.isna(obs.predicted_doublet.iloc[-1])
    assert result.artifacts["stable_pair_scored"] == int(mode == "automatic")
    assert obs.qc_pair_max.isna().sum() == (500 if mode == "automatic" else 501)
    if mode == "failed":
        assert result.warnings and obs.doublet_cross_score.notna().sum() == 500


def test_methods_distinguish_hypothetical_counts():
    info = dict(method="score_cluster", stable_version=review.VERSION, stable_queries=8,
                stable_suggested=3, stable_tagged=1, stable_conflicts=2)
    snap = {"step_results": {"s10_annotation": {"status": "success", "artifacts": info}},
            "completed_steps": ["s10_annotation"]}
    assert "hypothetical counts" in render_methods(snap, {}, lang="en")
    assert "主分析细胞、邻接图和注释均未改变" in render_methods(snap, {}, lang="zh")
