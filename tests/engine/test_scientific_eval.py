"""Offline tests of benchmark mechanics. No API access or public files required."""

import importlib.util
import json
from pathlib import Path

import httpx
import pytest

from scatelier.engine.agent import AgentResponse, local_assist, parse_agent_response
from scatelier.engine.context import AnalysisContext


path = Path(__file__).resolve().parents[2] / "scripts/evaluate_assistant.py"
spec = importlib.util.spec_from_file_location("evaluate_assistant", path)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def test_fixed_suite_contains_no_local_model_shortcuts():
    items = bench.questions()
    assert len({q["id"] for q in items}) == len(items) == 12
    for q in items:
        assert q["dataset"] in {"pbmc3k", "nextgem"}
        assert q["rubric"] and local_assist(q["question"]) is None
        assert ("params" in q) == (q["category"] == "execution")
    assert {q["id"] for q in items if "params" in q} == set(bench.EXECUTABLE)


def test_numbers_never_automatically_pass_scientific_reasoning():
    q = bench.questions()[0]
    wrong = AgentResponse("5,527 cells, 4,326 excluded, 1,201 retained, 1,113 QC, 88 additional")
    assert bench.check_answer(q, wrong)["status"] == "review"
    incomplete = bench.check_answer(q, AgentResponse("5,527 cells, 4,326 retained; 1,201 excluded."))
    assert incomplete["missing_numbers"] == [1113, 88] and incomplete["status"] == "fail"
    missing = next(q for q in bench.questions() if q["id"] == "missing")
    assert bench.check_answer(missing, AgentResponse("The NES is 4.2"))["status"] != "pass"


def test_recalculate_qc_from_counts_not_stale_obs():
    import anndata
    import numpy as np

    data = anndata.AnnData(np.full((4, 200), 2, dtype=int))
    data.var_names = ["MT-X", *(f"G{i}" for i in range(199))]
    data.X[1, 0] = 100
    data.X[2, :21] = 0
    data.X[2, 25] = 100
    data.X[3, 10] = 1
    data.obs["qc_pass"] = True
    assert bench.expected_qc(data).tolist() == [True, False, False, False]


def test_marker_check_includes_all_qualifying_cluster_gene_pairs():
    import pandas as pd

    ranked = pd.DataFrame({"group": [1, 1, 1, 2, 2, 2], "names": ["A", "B", "C", "A", "D", "LOC1"],
                           "pvals_adj": [.01, .02, .01, .001, .01, .01], "pct_nz_group": [.2, .4, .1, .9, .2, .2],
                           "logfoldchanges": [.25, 1, 1, 1, -.6, .7]})
    params = {"min_pct": .2, "padj_threshold": .01}
    rows = bench.expected_markers(ranked, params)
    assert rows.group.tolist() == [1, 2] and rows.names.tolist() == ["A", "A"]
    assert bench.expected_markers(ranked, {**params, "only_pos": False}).names.tolist() == ["A", "A", "D"]


def test_budget_counts_failed_requests_and_restarts(tmp_path):
    for n in range(1, 26):
        assert bench.reserve(tmp_path) == n
    with pytest.raises(RuntimeError, match="budget"):
        bench.reserve(tmp_path)
    with pytest.raises(RuntimeError, match="budget"):
        bench.reserve(Path(str(tmp_path)))


def test_exact_approval_rejects_extra_operations_and_changed_limits(mini_adata):
    item = next(q for q in bench.questions() if q["id"] == "qc")
    ctx = AnalysisContext(adata=mini_adata, completed_steps={"s01_load"})
    step = {"module": "s02_qc", "params": item["params"]}
    def response(*steps):
        return parse_agent_response(json.dumps({"action": "execute_plan", "plan": steps}))
    assert bench.approved_steps(item, response(step), ctx)
    assert not bench.approved_steps(item, response(step, {"module": "s04_filter", "params": {}}), ctx)
    assert not bench.approved_steps(item, response({**step, "params": {**item["params"], "min_ncount": 500}}), ctx)


def test_public_suite_refuses_out_of_scope_payloads():
    item = bench.questions()[0]
    turn = {"question": item["question"].split("：", 1)[1], "previous_turns": [], "recorded_project": {"cells": 4326}}
    def check(payload, url="https://api.deepseek.com/chat/completions"):
        body = {"model": bench.MODEL, "messages": [{"content": json.dumps(payload)}]}
        bench.request_guard(httpx.Request("POST", url, json=body), item, "test-credential")
    check(turn)
    check({**turn, "recorded_project": {"input_profile": {"assay": "plate"}}})
    for payload in ({**turn, "previous_turns": ["private"]}, {**turn, "question": "unregistered"},
                    {**turn, "recorded_project": {"input_profile": {"assay": "private"}}},
                    {**turn, "recorded_project": {"metadata": "private"}},
                    {**turn, "recorded_project": {"review": str(Path("/") / "Volumes" / "dataset" / "file")}},
                    {**turn, "recorded_project": {"review": "ACGTACGTACGTACGT-1"}}):
        with pytest.raises(ValueError):
            check(payload)
    with pytest.raises(ValueError):
        check(turn, "https://example.invalid")


def test_cancelled_key_prompt_costs_nothing(tmp_path, monkeypatch):
    monkeypatch.setattr(bench, "load_sources", lambda root: {})
    monkeypatch.setattr(httpx.Client, "send", lambda *a, **kw: pytest.fail("Unexpected model request"))
    with pytest.raises(ValueError, match="No key"):
        bench.evaluate(tmp_path, tmp_path, True, secret=lambda: "")
    assert not list(tmp_path.glob("request-*"))


def test_rejected_probe_consumes_one_attempt_and_halts(tmp_path, monkeypatch):
    monkeypatch.setattr(bench, "load_sources", lambda root: {})
    def reject(client, request, **kwargs):
        return httpx.Response(401, request=request, json={"error": {"message": "private provider details"}})
    monkeypatch.setattr(httpx.Client, "send", reject)
    with pytest.raises(bench.ProviderError) as err:
        bench.evaluate(tmp_path, tmp_path, True, secret=lambda: "test-credential")
    assert err.value.code == "auth"
    assert len(list(tmp_path.glob("request-*"))) == 1
    report = next(tmp_path.glob("live/*/report.json")).read_text()
    assert "private provider details" not in report and "test-credential" not in report
    assert json.loads(report)["probe_error"] == "auth"
