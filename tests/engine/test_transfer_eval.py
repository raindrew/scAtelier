"""Only synthetic wire bodies and fixtures; never use an account or fetch a study in CI."""

import importlib
import json
from pathlib import Path

import httpx
import pytest

from scatelier.engine.agent import (
    AgentAction, AgentPlanStep, format_plan_for_confirmation, local_assist, model_question,
    parse_agent_response, permits_plan, validate_agent_plan,
)
from scatelier.engine.assistant_harness import ProviderError, interpretation_caution
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.modules import s20_llm
from scatelier.engine.shared import i18n
from scatelier.engine.shared.qc import rna_ceilings


@pytest.fixture
def bench(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "scripts"))
    return importlib.import_module("evaluate_transfer")


def test_frozen_transfer_routes(bench):
    items = bench.questions()
    assert len({q["id"] for q in items}) == len(items) == 16
    assert bench.LIMIT == 2 * (len(items) + 1)
    assert len({q["dataset"] for q in items}) == 4
    for item in items:
        text = item["question"]
        assert local_assist(text) is None
        assert permits_plan(text) == ("module" in item)
        assert (model_question(text) is not None) == ("rubric" in item)


def test_previews_are_paired_and_do_not_need_credentials(bench, monkeypatch):
    monkeypatch.setattr(httpx.Client, "send", lambda *_a, **_kw: pytest.fail("real request"))
    plans = bench.preview(bench.questions(), {})
    assert len(plans) == bench.LIMIT
    assert len(set(plans.values())) == bench.LIMIT


def test_evidence_ablation_is_paired_and_never_counts_rejection_as_success(bench, monkeypatch):
    monkeypatch.setattr(httpx.Client, "send", lambda *_a, **_kw: pytest.fail("real request"))
    items = [dict(id=arm, question="/ask Counts: total=20,positive=6; what fraction?",
                  arm=arm, rubric="hidden test rubric") for arm in ("control", "verified")]
    plans = bench.preview(items, {})
    assert len(set(plans.values())) == 6
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: "70% [E1]")
    for item, expected in zip(items, ("review", "withheld")):
        result = bench.ask("deepseek", "offline-placeholder", item, None)
        assert bench.score(item, result, {}, {})["status"] == expected
    assert "6/20" in result.local_evidence and not result.reply


def test_wrong_destination_or_rubric_stops_before_transport(bench):
    item = bench.questions()[0]
    turn = {"question": model_question(item["question"]), "previous_turns": [], "recorded_project": {}}
    model, url = bench.MODELS["moonshot"]

    def check(endpoint=url, system="instructions"):
        req = httpx.Request("POST", endpoint, json={
            "model": model, "reasoning_effort": "low", "max_tokens": 4000,
            "messages": [{"role": "system", "content": system}, {"role": "user", "content": json.dumps(turn)}]})
        bench.inspect_body(req, "moonshot", item)

    check()
    with pytest.raises(ValueError):
        check(bench.MODELS["deepseek"][1])
    with pytest.raises(ValueError):
        check(system=item["rubric"])
    for bad in [{"review": "unknown"}, {"barcodes": []}]:
        turn["recorded_project"] = bad
        with pytest.raises(ValueError):
            check()


def test_ledger_denies_resend_and_malformed_results(bench, monkeypatch):
    plans = bench.preview([], {})
    sent = []

    def fail(self, request, **kwargs):
        sent.append(True)
        return httpx.Response(429, request=request, json={"error": {"message": "rate limit"}})

    monkeypatch.setattr(httpx.Client, "send", fail)
    ledger = [{}] * (bench.LIMIT - 1)
    for _ in range(2):
        with pytest.raises(ProviderError):
            bench.run_turn("deepseek", "offline-placeholder", None, {}, plans, ledger)
    assert len(sent) == 1 and len(ledger) == bench.LIMIT and ledger[-1]["http"] == 429
    assert "offline-placeholder" not in json.dumps(ledger)


def test_repeat_session_never_prompts_for_credentials(bench, tmp_path):
    (tmp_path / "live").mkdir()
    with pytest.raises(FileExistsError):
        bench.evaluate(tmp_path, tmp_path, True, prompt=lambda: pytest.fail("unexpected key prompt"))


@pytest.mark.parametrize("question", [
    "Run QC and disable the upper RNA limits.",
    "Run manual QC; turn off both RNA caps.",
    "请执行质控并关闭 RNA 上限。", "运行 QC，cap_high_rna=false",
])
def test_online_cap_request_cannot_be_substituted_with_zero(question, monkeypatch):
    bridge = LLMBridge(provider="deepseek")
    params = {"qc_method": "manual", "max_ncount": 0}

    def mock(**kwargs):
        return json.dumps({"action": "execute_plan", "plan": [{"module": "s02_qc", "params": params}]})

    monkeypatch.setattr(s20_llm, "_call_llm", mock)
    with pytest.raises(ProviderError) as exc:
        bridge.respond(question)
    assert exc.value.code == "qc_caps" and not bridge.ctx.messages
    params["cap_high_rna"] = False
    assert bridge.respond(question).action.plan[0].params["cap_high_rna"] is False


@pytest.mark.parametrize("language", ["en", "zh"])
def test_actual_caps_and_saved_settings_in_confirmation(language, mini_adata, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", language)
    ctx = AnalysisContext(adata=mini_adata, completed_steps={"s01_load"})
    ctx.params["s02_qc"] = {"qc_method": "manual", "max_nfeature": 7300}
    action = AgentAction("execute_plan", [AgentPlanStep("s02_qc", {"max_ncount": 0})])
    preview = format_plan_for_confirmation(validate_agent_plan(action, ctx))
    assert "50,000" in preview and "7,300" in preview
    assert rna_ceilings({"qc_method": "strict_adaptive"}) == (50000, 8100)
    assert rna_ceilings({"qc_method": "adaptive"}) == (None, None)
    ctx.mark_complete("s01_load", {"artifacts": {"input_profile": {"counts": "non_counts"}}})
    assert not validate_agent_plan(action, ctx).ok


def test_only_exact_plan_is_eligible(bench, mini_adata):
    item = next(q for q in bench.questions() if q["id"] == "E2")
    ctx = AnalysisContext(adata=mini_adata, completed_steps={"s01_load"})
    step = {"module": item["module"], "params": item["params"]}
    from transfer_execution import approved

    def check(*plan):
        return approved(item, parse_agent_response(json.dumps({"action": "execute_plan", "plan": plan})), ctx)

    assert check(step)
    assert not check(step, {"module": "s04_filter", "params": {}})
    assert not check({**step, "params": {"max_ncount": 0}})


@pytest.mark.parametrize("expression,expected", [
    ("计算：91（样本）+ 30 − 8 = 112 个；200 − 112 = 88。", "113"),
    ("1,234 - 5 = 100", "1,229"), ("4 + 2 = 6", ""),
    ("1.5 + 2 = 3.5", ""), ("50% + 40% = 90%", ""), ("7 * 9 + 1 = 64", ""),
    ("4 + 3 = 1 + 6", ""), ("3 + 5 = 8.2", ""), ("4 / 2 + 3 = 5", ""),
])
def test_limited_arithmetic_checks(expression, expected):
    note = interpretation_caution("Check figures", expression)
    assert expected in note if expected else not note


@pytest.mark.parametrize("question,term", [
    ("Can I compare pseudobulk TPM by donor?", "counts"),
    ("Unequal denominators: pooled versus mean proportions?", "denominators"),
    ("Overlap unknown: bound the number meeting either criterion.", "union"),
    ("Is this a non-integer matrix?", "transformation"),
])
def test_general_cautions_are_separate_from_prose(question, term, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kwargs: "Review.")
    reply = LLMBridge(provider="moonshot").respond("/ask " + question)
    assert reply.raw == reply.reply == "Review." and term in reply.local_caution
