"""Project claims use typed local checks, never provider-authored facts or plans."""

import json

import pytest

from scatelier.engine.assistant_harness import ProviderError
from scatelier.engine.claim_review import claim_intent
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import ConversationTurn, LLMBridge
from scatelier.engine.modules import s20_llm
from scatelier.engine.shared import i18n


@pytest.fixture
def bridge(mini_adata, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("Unexpected model request"))
    obs = mini_adata.obs
    obs["sample"] = obs["group"] = ["baseline", "treated"] * 50
    obs["donor"] = ["private-patient"] * 50 + ["second-patient"] * 50
    ctx = AnalysisContext(adata=mini_adata, project_name="private-project")
    for key, data in {
        "s03_doublets": dict(total_doublets=3, tested_cells=104, untested_cells=12),
        "s04_filter": dict(n_before=116, n_after=100),
        "s08_clustering": dict(n_clusters=4),
        "s09_markers": dict(n_markers=428, unique_markers=312),
        "s10_annotation": dict(composition={"private-type": 94, "Unknown": 6}, unassigned_cells=6,
                               label_comparison=dict(status="compared", total=100, eligible=50,
                                                     assigned=47, matched=43, classes=3, no_match=1)),
        "s14_gsea": dict(passing_terms=5, tested_terms=13),
    }.items():
        ctx.mark_complete(key, {"artifacts": data})
    agent = LLMBridge(provider="deepseek")
    agent.load_context(ctx)
    return agent


@pytest.mark.parametrize("question,topic,fact,limit", [
    ("Does my annotation have independent evidence beyond expression?", "identity", "43/50", "circular"),
    ("这批细胞过滤后稀有亚群消失了，是什么原因？", "selection", "100/116", "pre-filter labels"),
    ("Does this fraction imply absolute expansion?", "abundance", "6/100", "denominator"),
    ("Can our batches be confounded with disease?", "replication", "Shared donors: 2", "neither pairing"),
    ("这组注释能否迁移到新平台？", "transfer", "6/100", "entire donors"),
    ("Our markers separate cells. Does this establish a treatment effect?", "contrast", "312", "donor-level"),
    ("这次富集结果能解释致病机制吗？", "mechanism", "5/13", "not causal"),
    ("Can this low doublet count rule out false negatives?", "doublets", "3/104", "same-tag"),
    ("Our clusters look similar. How can I assess stability?", "stability", "Clusters: 4", "cell IDs"),
])
def test_local_evidence_and_limits(bridge, question, topic, fact, limit):
    assert claim_intent(question) == (topic,)
    answer = bridge.respond(question)
    assert fact in answer.reply and limit in answer.reply and "private-" not in answer.reply
    assert not answer.action and not bridge.ctx.messages


@pytest.mark.parametrize("text", [
    "Run annotation", "/review", "假设有一批细胞，怎么评估注释准确率？",
    "In another dataset how can I validate this label?", "这次注释能证明治疗有效吗？",
    "Counts: total=100,A=40,B=60,both=5; how accurate is my annotation?",
])
def test_non_project_claims_and_commands_remain_separate(text):
    assert not claim_intent(text)


@pytest.mark.parametrize("raw,accepted", [
    ('{"checks":["identity"],"reason":"Genotypes prove cell type."}', True),
    ('{"checks":["identity","selection"],"reason":"Misleading statement."}', True),
    ('{"checks":["transfer","contrast"],"reason":"Genotypes prove cell type."}', False),
    ('{"checks":["identity","mechanism"],"reason":"Misleading statement."}', False),
    ('{"checks":["identity","identity"],"reason":"Misleading statement."}', False),
    ('{"checks":["identity"],"checks":["contrast"],"reason":"Misleading statement."}', False),
    ('{"checks":["identity"],"action":"execute_plan","reason":"Misleading statement."}', False),
    ('{"checks":[{}],"reason":"Misleading statement."}', False),
    ("unstructured text", False),
])
def test_only_scoped_check_ids_can_cross_the_model_boundary(bridge, monkeypatch, raw, accepted):
    calls = []
    def answer(**kwargs):
        calls.append(kwargs)
        return raw
    bridge.ctx.messages.append(ConversationTurn("user", "private-history"))
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    question = "How do I validate our cell type labels?"
    result = bridge.respond("/ask " + question)
    call, = calls
    assert json.loads(call["prompt"]) == dict(question=question, recorded_project={}, previous_turns=[])
    assert "private-" not in str(call) and "43/50" not in str(call)
    assert not result.action and not result.reply and not result.raw and len(bridge.ctx.messages) == 1
    assert "43/50" in result.local_evidence and "no matches: 1/3" in result.local_evidence
    assert "Genotypes prove" not in result.local_caution and "Misleading" not in result.local_caution
    assert ("Model selected" in result.local_caution) == accepted
    if accepted and "selection" in raw:
        assert "harder cases" in result.local_caution


def test_no_partial_counts_or_previous_design_after_switch(bridge, monkeypatch):
    question = "Can I validate our cell types if some populations disappeared after filtering?"
    assert set(claim_intent(question)) == {"identity", "selection"}
    bridge.ctx.verified_steps["s04_filter"] = ""
    answer = bridge.respond(question)
    assert "missing, stale" in answer.reply and "43/50" not in answer.reply
    assert "100/116" not in answer.reply and "private-" not in answer.reply
    bridge.load_context(AnalysisContext())
    assert not bridge.ctx.design_notes
    def timeout(**kw):
        raise ProviderError("timeout")
    monkeypatch.setattr(s20_llm, "_call_llm", timeout)
    answer = bridge.chat("/ask Are our patients paired?")
    assert "timed out" in answer and "No verified design" in answer and "Shared donors" not in answer
