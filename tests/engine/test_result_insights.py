"""Interpret recorded evidence, not optimistic prose, raw logs or model arguments."""

import numpy as np
import pytest

from scatelier.engine.agent import local_assist, run_agent_skill
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.shared import i18n
from scatelier.engine.shared.result_insights import explain_step, latest_step


@pytest.fixture
def ctx(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    return AnalysisContext()


def test_record_time_not_module_order_and_no_model_supplied_facts(ctx, monkeypatch):
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 7}})
    ctx.mark_complete("s02_qc", {"artifacts": {"n_flagged": 9, "n_cells_before": 90, "qc_mt_available": False}})
    assert not latest_step(ctx)
    attempts = ctx.plugin_data["analysis_attempts"] = {
        "s08_clustering": {"started_at": "2026-04-20T11:15:00+02:00"},
        "s02_qc": {"started_at": "2026-04-20T10:15:00+00:00"},
    }
    bridge = LLMBridge(provider="offline")
    bridge.load_context(ctx)
    action = bridge.local_response("interpret my results").action
    action.arguments.update(last_step="s13_deg", n_clusters=512, interpretations={"s02_qc": "misleading"})
    answer = run_agent_skill(action, bridge.ctx)
    assert "9 of 90" in answer and "10.0%" in answer and "removed none" in answer and "not zero" in answer
    assert "misleading" not in answer and "512" not in answer
    assert "removed none" not in bridge.ctx.to_summary()
    assert "7 clusters" in run_agent_skill(local_assist("explain the clustering results").action, bridge.ctx)
    assert "7 clusters" in run_agent_skill(local_assist("/explain UMAP").action, bridge.ctx)
    assert "9 of 90" not in run_agent_skill(local_assist("/explain missing").action, bridge.ctx)
    attempts["s08_clustering"]["started_at"] = attempts["s02_qc"]["started_at"]
    assert not latest_step(ctx)
    monkeypatch.setattr(i18n, "_current_language", "zh")
    bridge.load_context(ctx)
    assert "没有删除" in run_agent_skill(bridge.local_response("如何解读质控结果？").action, bridge.ctx)
    bridge.load_context(AnalysisContext())
    assert not bridge.ctx.interpretations


@pytest.mark.parametrize("status", ["failed", "interrupted", "running", "cancelled", "invalidated"])
def test_attempt_supersedes_stale_saved_result(ctx, status):
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 17}})
    ctx.plugin_data["analysis_attempts"] = {"s08_clustering": {"status": status, "error": "/private/data"}}
    text = explain_step(ctx, "s08_clustering")
    assert "17" not in text and "private" not in text and "Leiden" not in text


def test_bridge_drops_old_outcomes_and_private_retry_errors(ctx, mini_adata):
    ctx.adata = mini_adata
    step = "s10_annotation"
    mini_adata.obs["cell_type"] = "Old label"
    ctx.mark_complete(step, {"messages": ["Old label summary"]})
    ctx.plugin_data["analysis_attempts"] = {
        step: {"status": "failed", "started_at": "2026-04-20T10:15:00+00:00", "errors": ["private text"]}}
    bridge = LLMBridge()
    bridge.update_context(step, "Old results")
    bridge.load_context(ctx)
    summary = bridge.ctx.to_summary()
    assert "Old label" not in summary and "private text" not in summary
    assert "Latest attempt: s10_annotation" in summary
    assert step not in bridge.ctx.completed_steps and not bridge.ctx.current_step


def test_invalid_values_skips_and_different_run(ctx):
    ctx.mark_complete("s07_batch", {"status": "skipped", "metrics": {"n_batches": 3}})
    assert "No correction" in explain_step(ctx)
    step = "s08_clustering"
    for value in (-1, True, "/private/data", float("nan")):
        ctx.mark_complete(step, {"metrics": {"n_clusters": value}})
        assert "lacks sufficient" in explain_step(ctx, step)
    ctx.mark_complete(step, {"metrics": {"n_clusters": 17, "analysis_run_id": "old"}})
    ctx.plugin_data["analysis_attempts"] = {step: {"run_id": "new", "status": "success"}}
    assert "different run" in explain_step(ctx, step)


def test_only_report_measured_reference_gaps_and_complete_size_ranges(ctx):
    ctx.mark_complete("s02_qc", {"metrics": {"n_flagged": 8, "n_cells_before": 100, "qc_retention_gap_pp": 13.5}})
    assert "13.5 percentage points" in explain_step(ctx)
    ctx.mark_complete("s08_clustering", {"artifacts": {"n_clusters": 2, "cluster_sizes": {"a": 4, "b": 96}}})
    assert "4 to 96" in explain_step(ctx, "s08_clustering")
    ctx.step_results["s08_clustering"]["artifacts"]["cluster_sizes"].pop("b")
    assert "Cluster sizes" not in explain_step(ctx, "s08_clustering")
    assert local_assist("Explain the differential expression results").action.arguments["step"] == "s13_deg"


def test_ambient_correction_refreshes_qc_without_reusing_old_run(ctx):
    ctx.plugin_data["analysis_attempts"] = {
        "s02_qc": {"run_id": "initial", "status": "success"},
        "s02_ambient": {"run_id": "corrected", "status": "success"},
    }
    ctx.mark_complete("s02_qc", {"metrics": {"n_flagged": 7, "n_cells_before": 100,
                                             "analysis_run_id": "corrected"}})
    assert "7 of 100" in explain_step(ctx, "s02_qc")
    ctx.latest_attempt("s02_qc").update(status="interrupted")
    assert "7 of 100" not in explain_step(ctx, "s02_qc")


def test_detection_and_filter_use_different_denominators(ctx):
    ctx.mark_complete("s03_doublets", {"metrics": {"total_doublets": 5, "tested_cells": 50, "untested_cells": 20}})
    ctx.mark_complete("s04_filter", {"metrics": {"n_before": 70, "n_after": 61, "excluded_qc": 6,
                                                 "excluded_doublets": 3}})
    doublets = explain_step(ctx, "s03_doublets")
    assert "10.0%" in doublets and "20 untested" in doublets
    assert "total to 70" in doublets and "donor genotypes" in doublets
    assert "9 excluded" in explain_step(ctx, "s04_filter")


def test_no_invented_significance_and_honor_test_type(ctx):
    step = "s13_deg"
    ctx.mark_complete(step, {"params": {"test_method": "wilcoxon"},
                             "artifacts": {"n_comparisons": 2, "total_up": 0, "total_down": 0,
                                           "summaries": [{"error": "/private/sample"}]}})
    result = explain_step(ctx)
    assert "does not establish equivalence" in result and "not independent" in result
    assert "1 failed" in result and "private" not in result
    ctx.mark_complete(step, {"params": {"test_method": "cell_proportions"},
                             "metrics": {"tested_cell_types": 6, "significant_cell_types": 1}})
    assert "1 of 6" in explain_step(ctx) and "up," not in explain_step(ctx)
    assert "includes Unknown" in explain_step(ctx)
    ctx.mark_complete("s14_gsea", {"params": {"fdr_threshold": 0.01}, "status": "warning",
                                   "metrics": {"tested_terms": 99, "passing_terms": 0, "failed_comparisons": 3}})
    result = explain_step(ctx, "s14_gsea")
    assert "0.01" in result and "0.25" not in result and "3 comparisons failed" in result and "warnings" in result


def test_highlight_missing_values_and_stale_labels(ctx, mini_adata):
    ctx.adata = mini_adata
    mini_adata.obs["cell_type"] = "Type A"
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 2}})
    ctx.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 1, "unassigned_cells": 0}})
    values = np.full(mini_adata.n_obs, np.nan)
    values[:4] = [0, 0, 1, 5]
    result = explain_step(ctx, "s08_clustering", highlight=("GENE", values))
    assert "2/4" in result and "50.0%" in result and "Type A 2" in result and "Missing" in result
    ctx.plugin_data["analysis_attempts"] = {"s10_annotation": {"status": "failed"}}
    assert "Type A" not in explain_step(ctx, "s08_clustering", highlight=("GENE", values))
    values[:4] = 0
    assert "does not prove absence" in explain_step(ctx, "s08_clustering", highlight=("GENE", values))


@pytest.mark.parametrize("language", ["en", "zh"])
def test_label_fractions_count_unknown_but_not_missing_measurements(ctx, mini_adata, monkeypatch, language):
    monkeypatch.setattr(i18n, "_current_language", language)
    ctx.adata = mini_adata
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 3}})
    ctx.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 2}})
    labels = np.full(mini_adata.n_obs, "Other", dtype=object)
    labels[:8] = ["X", "X", "Unknown", " ", "X", "Y", None, "X"]
    mini_adata.obs["cell_type"] = labels
    values = np.full(mini_adata.n_obs, np.nan)
    values[:8] = [2, 1, 1, 2, 0, 0, 0, np.inf]

    def summary():
        return explain_step(ctx, "s08_clustering", highlight=("GENE", values))

    result = summary()
    assert "2/4 (50.0%)" in result and "1/3 (33.3%)" in result
    assert ("independent cell-type labels" if language == "en" else "独立的细胞类型标签") in result
    assert ("include unassigned" if language == "en" else "包含未分配") in result
    values[4:7] = 1
    assert ("no measured comparison" if language == "en" else "没有其他有效读数") in summary()
    values[:] = np.nan
    assert "%" not in summary()


def test_highlight_does_not_select_a_winner_on_ties(ctx, mini_adata):
    ctx.adata = mini_adata
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 2}})
    ctx.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 2}})
    mini_adata.obs["cell_type"] = ["X", "Y"] + ["Unknown"] * (mini_adata.n_obs - 2)
    values = np.zeros(mini_adata.n_obs)
    values[:2] = 1
    text = explain_step(ctx, "s08_clustering", highlight=("ANY", values))
    assert "X 1" in text and "Y 1" in text and "of positives" not in text
    assert "cannot establish annotation accuracy" in text


def test_perfect_expression_overlap_is_not_independent_accuracy(ctx, mini_adata):
    ctx.adata = mini_adata
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 2}})
    ctx.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 2}})
    expr = np.arange(mini_adata.n_obs) % 2
    mini_adata.obs["cell_type"] = np.where(expr, "X", "Y")
    independent = np.where(expr, "Y", "X")
    assert not mini_adata.obs.cell_type.eq(independent).any()
    text = explain_step(ctx, "s08_clustering", highlight=("GENE", expr))
    assert "50/50 (100.0%) of positives" in text and "0/50 (0.0%) of other" in text
    assert "cannot establish annotation accuracy" in text
