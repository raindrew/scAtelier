import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.research_evidence import step_line
from scatelier.engine.shared import boundary_filter as bf
from scatelier.engine.shared import refilter_guard as guard
from scatelier.engine.shared.annotation_state import cluster_basis


@pytest.fixture
def capture():
    a = ad.AnnData(sparse.csr_matrix(np.ones((1001, 3))))
    o = a.obs
    o["sample"] = "a"
    o["qc_pass"] = np.arange(len(o)) < 1000
    o["qc_adaptive_only"] = o["qc_mt_candidate"] = ~o.qc_pass
    o["qc_reason"] = np.where(o.qc_pass, "", "pct_counts_mt")
    o["total_counts"] = 1200
    o["n_genes_by_counts"] = 720
    o["pct_counts_mt"] = np.where(o.qc_pass, 9.5, 10.)
    o["qc_pair_max"] = np.where(o.qc_pass, np.nan, .03)
    o["doublet_status"] = np.where(o.qc_pass, "tested", "qc_excluded")
    o["predicted_doublet"] = pd.array([False]*1000 + [None], dtype="boolean")
    o["doublet_candidate"] = np.arange(len(o)) == 0
    o["doublet_cross_score"] = .8
    o["doublet_sim_pct"] = 60
    o["doublet_coex_pct"] = 97
    a.uns["scatelier_qc"] = dict(method="adaptive", batch_key="sample")
    stats = pd.DataFrame([dict(sample="a", n_cells=1000, call_source="scrublet",
                               cross_status="tested", threshold_review=False, simulation_auc=.84, threshold=.2)])
    a.uns["scatelier_doublets"] = dict(batch_key="sample", boundary_ready=True,
        boundary_basis=cluster_basis(a, "sample")["sha256"],
        expected_doublet_rate=.05, n_prin_comps=30, sample_summary=stats)
    return a


def test_boundary_is_opt_in_and_primary_calls_survive(capture, monkeypatch, tmp_path):
    calls = []

    def fake(counts, core, query, rate, pcs, threshold):
        assert core.tolist() == list(range(1000)) and query.tolist() == [1000]
        calls.append((rate, pcs, threshold))
        return np.array([.03]), .05

    monkeypatch.setattr(bf, "_retest", fake)
    monkeypatch.setattr(guard, "preview", lambda a, counts, keep, progress: pd.DataFrame(
        "T Cells", index=a.obs_names[keep], columns=[str(k) for k, _ in guard.PROBES]))
    assert bf.has_boundary_pair(capture, "sample", capture.uns["scatelier_doublets"]["sample_summary"])
    obs = capture.obs.copy()
    run = S04FilterCells().run
    initial = run(capture, {}, str(tmp_path))
    assert initial.success and not calls and "boundary_retained" not in initial.adata.obs
    result = run(capture, {"boundary_review": True}, str(tmp_path))
    assert result.success, result.errors
    assert calls == [(.05, 30, .2)]
    pd.testing.assert_frame_equal(obs, capture.obs)
    o = result.adata.obs
    assert o.index.equals(obs.index[1:]) and o.boundary_retained.sum() == 1
    assert o.doublet_status.iloc[-1] == "qc_excluded" and pd.isna(o.predicted_doublet.iloc[-1])
    audit = pd.read_csv(tmp_path/"01-qc"/"cell_filter_decisions.csv")
    assert audit.boundary_removed.sum() == 1 and audit.boundary_retained.sum() == 1
    assert audit.reason.iloc[0] == "boundary_doublet" and audit.reason.iloc[-1] == "boundary_retained"
    assert result.artifacts["excluded_qc"] == result.artifacts["untested_qc"] == 0
    assert result.artifacts["graph_guard_status"] == "accepted"
    preview = pd.read_csv(tmp_path/"01-qc"/"graph_guard_cells.csv", index_col=0)
    assert pd.isna(preview.loc[0, "proposed_k9"]) and pd.isna(preview.loc[1000, "before_k9"])
    assert preview.loc[1, "before_k9"] == preview.loc[1, "proposed_k9"] == "T Cells"
    assert "proposed_admission" not in o
    assert step_line("s04_filter", result.artifacts)
    with pytest.raises(ValueError):
        step_line("s04_filter", dict(result.artifacts, boundary_removed=0))


@pytest.mark.parametrize("status", ["blocked", "unavailable"])
def test_graph_abstention_keeps_both_sides_and_primary_evidence(capture, monkeypatch, tmp_path, status):
    monkeypatch.setattr(bf, "_retest", lambda *args: (np.array([.03]), .05))

    def variable(a, counts, keep, progress):
        f = pd.DataFrame("T Cells", index=a.obs_names[keep], columns=[str(k) for k, _ in guard.PROBES])
        if keep[-1]:
            f.iloc[1, 0] = "Unknown"
        return f

    if status == "blocked":
        monkeypatch.setattr(guard, "preview", variable)
    # Without the mock, three genes cannot support a PCA preview.
    result = S04FilterCells().run(capture, {"boundary_review": True}, str(tmp_path))
    assert result.success, result.errors
    assert result.adata.obs_names.equals(capture.obs_names[:-1])
    audit = pd.read_csv(tmp_path/"01-qc"/"cell_filter_decisions.csv")
    assert not audit.boundary_removed.any() and not audit.boundary_retained.any()
    assert audit.proposed_removal.iloc[0] and audit.proposed_admission.iloc[-1]
    assert (tmp_path/"01-qc"/"graph_guard_cells.csv").exists() == (status == "blocked")
    info = result.artifacts
    assert info["graph_guard_status"] == status and info["excluded_qc"] == info["untested_qc"] == 1
    assert info["excluded_doublets"] == 0 and info["boundary_removed"] == info["boundary_retained"] == 0
    assert step_line("s04_filter", info)
    for overrides in (dict(graph_guard_status="accepted"), dict(proposed_admissions=2),
                      dict(proposed_removals=0), dict(graph_guard="unknown")):
        with pytest.raises(ValueError):
            step_line("s04_filter", dict(info, **overrides))
    snapshot = dict(step_results={"s04_filter": dict(status="success", artifacts=info)}, completed_steps=["s04_filter"])
    assert status in render_methods(snapshot, {}, lang="en")
    assert "沿用默认过滤" in render_methods(snapshot, {}, lang="zh")


@pytest.mark.parametrize("reason", ["high_score", "other_library", "fallback", "weak", "too_many",
                                    "high_mt", "pair_score", "low_rank", "manual_cutoff"])
def test_no_unilateral_change(capture, reason, monkeypatch):
    o = capture.obs
    stats = capture.uns["scatelier_doublets"]["sample_summary"]
    if reason == "other_library":
        o.loc[o.index[-1], "sample"] = "b"
        capture.uns["scatelier_doublets"]["boundary_basis"] = cluster_basis(capture, "sample")["sha256"]
    if reason == "fallback":
        stats["call_source"] = "fallback"
    if reason == "weak":
        stats["simulation_auc"] = .79
    if reason == "too_many":
        o.loc[o.index[:3], "doublet_candidate"] = True
    if reason == "high_mt":
        o.loc[o.index[-1], "pct_counts_mt"] = 11.
    if reason == "pair_score":
        o.loc[o.index[-1], "qc_pair_max"] = .05
    if reason == "low_rank":
        o["doublet_coex_pct"] = 92
    if reason == "manual_cutoff":
        stats["threshold_review"] = True

    def fake(*args):
        assert reason == "high_score"
        return np.array([.05]), .05

    monkeypatch.setattr(bf, "_retest", fake)
    assert bf.has_boundary_pair(capture, "sample", stats) == (reason == "high_score")
    result = bf.boundary_filter(capture, o.qc_pass.to_numpy())
    assert not result.boundary_retained.any() and not result.boundary_removed.any()


def test_expanded_tail_requires_both_stronger_scores(capture):
    from scatelier.engine.shared.lineage_qc import VERSION
    o = capture.obs
    capture.uns["scatelier_qc"]["lineage_version"] = VERSION
    o["qc_lineage_candidate"] = ~o.qc_pass
    o.loc["1000", ["pct_counts_mt", "qc_pair_max"]] = [17., .1]
    o.loc[o.index[1:74], "n_genes_by_counts"] = 900
    stats = capture.uns["scatelier_doublets"]["sample_summary"]
    assert not bf.has_boundary_pair(capture, "sample", stats)
    o.loc["0", "doublet_coex_pct"] = 98
    assert bf.has_boundary_pair(capture, "sample", stats)
    o.loc["0", "doublet_cross_score"] = .79
    assert not bf.has_boundary_pair(capture, "sample", stats)
    o.loc["0", "doublet_cross_score"] = .8
    o.loc["1000", "qc_pair_max"] = .15
    assert not bf.has_boundary_pair(capture, "sample", stats)


def test_retest_rejects_stale_library_membership_even_with_same_counts(capture):
    o = capture.obs
    o.loc[o.index[0], "sample"] = "b"
    capture.uns["scatelier_doublets"]["boundary_basis"] = cluster_basis(capture, "sample")["sha256"]
    o.loc[o.index[:2], "sample"] = ["a", "b"]
    with pytest.raises(ValueError):
        bf.boundary_filter(capture, o.qc_pass.to_numpy())


def test_retest_failure_returns_no_partial_filter(capture, monkeypatch, tmp_path):
    def fail(*args):
        raise ValueError("no usable scores")

    monkeypatch.setattr(bf, "_retest", fail)
    run = S04FilterCells().run
    options = {"boundary_review": True}
    for kw in ({}, {"filter_candidates": True}, {"filter_mixture": "false"}, {"boundary_review": "true"}):
        assert not run(capture, {**options, **kw}, str(tmp_path)).success
    capture.uns["scatelier_qc"]["batch_key"] = "other"
    with pytest.raises(ValueError):
        bf.boundary_filter(capture, capture.obs.qc_pass.to_numpy())
    assert not list(tmp_path.rglob("cell_filter_decisions.csv"))


def test_constant_or_invalid_refit_is_not_evidence(monkeypatch):
    import scrublet

    monkeypatch.setattr(scrublet.Scrublet, "scrub_doublets", lambda *a, **kw: ([.01]*3, None))
    with pytest.raises(ValueError, match="Invalid boundary"):
        bf._retest(sparse.eye(3, format="csr"), [0, 1], [2], .05, 10, .2)
