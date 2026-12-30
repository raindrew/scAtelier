"""Use small enumerated sets rather than a second copy of the production formulas."""
import itertools
import json

import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge, ConversationTurn
from scatelier.engine.modules import s20_llm
from scatelier.engine.research_evidence import project_lines, supplied, union
from scatelier.engine.shared import i18n


@pytest.fixture(autouse=True)
def english(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")


def test_all_small_overlaps_and_attainable_endpoints():
    for size in range(1, 8):
        for a, b in itertools.product(range(size+1), repeat=2):
            first = set(range(a))
            values = set()
            for subset in itertools.combinations(range(size), b):
                second = set(subset)
                exact = union(size, a, b, len(first & second))
                values.add(len(first | second))
                assert f"Either: {len(first | second)}/{size}" in exact[0]
                assert f"A only: {len(first-second)};" in exact[1]
            assert f"Either: {min(values)} to {max(values)} / {size}" in union(size, a, b, None)[0]


@pytest.mark.parametrize("block", [
    "total=10,A=7,B=6,both=2", "total=10,A=7,B=1,both=2", "total=0,positive=0",
    "total=10,positive=9,unknown=2", "total=5,positive=-1", "total=10,positive=1.2",
    "total=1,positive=0,阳性=1", "A=1,B=2", "total=100,A=40,B=20,both=9,other=42",
    "total=1,000,positive=9", "total=10,positive=2; Counts: total=7,positive=1",
])
def test_invalid_counts_do_not_reach_provider(block, monkeypatch):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("blocked"))
    answer = LLMBridge(provider="deepseek").respond("/ask Counts: " + block)
    assert "Check one set" in answer.reply and not answer.action


def test_weighting_and_unresolved():
    assert "25.00%" in supplied("Groups: 1/2, 1/6;").report
    assert "33.33%" in supplied("Groups: 1/2, 1/6;").report
    assert "guarantee" in supplied("Groups: 1/4, 2/4;").report
    assert "may still coincide" in supplied("Groups: 1/4, 2/8;").report
    assert supplied("Groups: 0/0,1/2").blocked
    assert supplied("Groups: 1/2,3/2").blocked
    assert supplied("Groups: " + ",".join(["1/2"]*33)).blocked
    assert "undefined" in supplied("Counts: total=11,positive=0,unknown=11").report
    obs = supplied("Counts: total=11,positive=4,unknown=3;").report
    assert all(s in obs for s in ["4/8", "4/11", "7/11"])
    assert supplied("Should I use raw counts: yes or no?") is None


def test_project_by_step_and_language(monkeypatch):
    ctx = AnalysisContext()
    for step, metrics in {
        "s02_qc": dict(n_cells_before=200, n_flagged=12),
        "s03_doublets": dict(total_doublets=10, tested_cells=150, untested_cells=50),
        "s04_filter": dict(n_before=200, n_after=180, excluded_qc=12, excluded_doublets=8),
        "s10_annotation": dict(unassigned_cells=5, composition={"private": 175, "Unknown": 5}),
        "s14_gsea": dict(passing_terms=8, tested_terms=81),
    }.items():
        ctx.mark_complete(step, {"artifacts": metrics})
    bridge = LLMBridge()
    bridge.load_context(ctx)
    reply = bridge.respond("How many were filtered? What fraction of QC and doublets?").reply
    assert all(s in reply for s in ["12/200", "10/150", "150/200", "180/200", "excluded: 20"])
    assert "private" not in str(project_lines(ctx))
    assert "8/81" in bridge.respond("GSEA percentage?").reply
    monkeypatch.setattr(i18n, "_current_language", "zh")
    bridge.load_context(ctx)
    assert "5/180" in bridge.respond("未分配比例？").reply
    assert "任一：252/1,301" in bridge.respond("计数：总数=1301，A=82，B=224，交集=54；并集？").reply


@pytest.mark.parametrize("value", [True, -1, 101, 5.5, None, "10", 10**15])
def test_bad_record_is_not_coerced(value):
    ctx = AnalysisContext()
    ctx.mark_complete("s02_qc", {"metrics": {"n_cells_before": 100, "n_flagged": value}})
    assert not project_lines(ctx)["s02_qc"]


def test_stale_conflicting_and_unreconciled_results(monkeypatch):
    ctx = AnalysisContext()
    ctx.mark_complete("s04_filter", {"metrics": dict(n_before=100, n_after=80, excluded_qc=16, excluded_doublets=12)})
    ctx.mark_complete("s02_qc", {"artifacts": {"n_flagged": 3}, "metrics": {"n_cells_before": 100, "n_flagged": 1}})
    assert not any(project_lines(ctx).values())
    ctx.step_results["s02_qc"]["artifacts"].clear()
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(ctx)
    assert "1/100" in bridge.respond("my QC percentage?").reply
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("no current evidence"))
    for status in ("failed", "invalidated", "running", "cancelled", "interrupted"):
        ctx.plugin_data["analysis_attempts"] = {"s02_qc": {"status": status}}
        bridge.load_context(ctx)
        assert "missing" in bridge.respond("/ask recalculate QC percentage").reply


@pytest.mark.parametrize("text", [
    "I agree.", "Check [E8].", "Check [E1] and [E3].", "[E1] 251 cells.", "[E1] ２５１", "[E1] 百分之十。",
    "[E1] + [E2]", '{"action":"skill","skill":"project_status","arguments":{}}',
])
def test_untrusted_answers_are_never_replayed(monkeypatch, text):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: text)
    bridge = LLMBridge(provider="moonshot")
    result = bridge.respond("/ask Counts: total=1301,A=82,B=224,both=54; How many?")
    assert result.local_caution and not result.reply and not result.action
    assert "252/1,301" in result.local_evidence
    assert bridge.ctx.messages == []


def test_independent_prompt_and_no_action(monkeypatch):
    calls = []
    def answer(**kw):
        calls.append(kw)
        return "Review the unequal group sizes [E2]."

    bridge = LLMBridge(provider="deepseek")
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    bridge.ctx.n_cells = 9999
    bridge.ctx.messages.append(ConversationTurn("user", "private history"))
    message = "Groups: 1/2, 1/6; compare rates"
    assert "25.00%" in bridge.respond(message).reply and not calls
    result = bridge.respond("/ask " + message)
    call, = calls
    assert "25.00%" in call["system"] and "private history" not in str(call)
    assert json.loads(call["prompt"]) == {"question": message, "previous_turns": [], "recorded_project": {}}
    assert result.local_evidence and result.reply == result.raw and not result.action
    assert len(bridge.ctx.messages) == 1


def test_no_unsupported_numbers_or_unknown_references_in_excerpts():
    evidence = supplied("Counts: total=20,positive=4;")
    q = "Does CD3D establish cell identity?"
    text = "CD3D alone does not establish lineage [E1]."
    assert evidence.explanation(text, q) == text
    assert not evidence.explanation(text, "Why?")
    for claim in ["twenty percent", "one hundred", "一百三十", "三成八", "二〇二", "4/20", "⅓", "５０％"]:
        assert not evidence.explanation(f"{claim} [E1].", q)
    ending = "These counts do not establish cell identity."
    assert evidence.explanation(f"Wrong 90% [E1]. {ending}", q) == ending
    assert not evidence.explanation(f"Wrong 90% [E1][E9]. {ending}", q)
    assert not evidence.explanation(f"Wrong 90%. {ending}", q)
    assert not evidence.explanation(f"Wrong 90% [E1]. {ending} Definitely 99%.", q)


def test_explicit_external_context_does_not_reuse_project_or_conversation(monkeypatch):
    bridge = LLMBridge(provider="deepseek")
    ctx = AnalysisContext()
    ctx.mark_complete("s02_qc", {"metrics": {"n_flagged": 17, "n_cells_before": 70}})
    bridge.load_context(ctx)
    assert bridge._evidence("/ask Suppose the QC rate is higher?") is None
    assert bridge._evidence("/ask What was the QC rate in another dataset?") is None
    turn = "/ask Counts: total=10,positive=2; Is this an RPKM matrix?"
    assert "Normalized expression" in bridge._evidence(turn).report
    assert "17/70" not in bridge._evidence(turn).report
    assert "A is contained in B" in union(12, 5, 7, None)[1]
    assert "B is contained in A" in union(12, 7, 5, None)[1]
    with pytest.raises(ValueError):
        union(3, False, 2, None)


def test_failed_connection_still_gives_local_result(monkeypatch):
    from scatelier.engine.assistant_harness import ProviderError
    def down(**kw):
        raise ProviderError("timeout")
    monkeypatch.setattr(s20_llm, "_call_llm", down)
    reply = LLMBridge(provider="moonshot").respond("/ask Groups: 1/2,1/4; mean?")
    assert not reply.reply and reply.local_caution and "37.50%" in reply.local_evidence


def test_failed_step_does_not_fall_through_to_model(monkeypatch):
    ctx = AnalysisContext()
    ctx.plugin_data["analysis_attempts"] = {"s02_qc": {"status": "failed"}}
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(ctx)
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("stale"))
    assert "missing" in bridge.respond("/ask What is the QC rate?").reply
