"""Local evidence contracts and provider adapters. Never contact a real account."""

import json

import httpx
import pytest

from scatelier.engine.agent import local_assist, parse_agent_response, run_agent_skill
from scatelier.engine.assistant_harness import ProviderError, connection_test, provider_error
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.modules import s20_llm
from scatelier.engine.shared import i18n
from scatelier.engine.shared.project_insights import interpret_project, project_insights


PROBE = '{"action":"skill","skill":"project_status","arguments":{}}'
PLAN = '{"action":"execute_plan","plan":[{"module":"s02_qc","params":{"min_nfeature":180}}]}'


@pytest.fixture(autouse=True)
def english(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")


def project():
    ctx = AnalysisContext(project_name="private-cohort")
    for step, metrics in {
        "s02_qc": {"n_flagged": 15, "n_cells_before": 200},
        "s03_doublets": {"tested_cells": 180, "untested_cells": 20},
        "s04_filter": {"n_before": 200, "n_after": 181, "excluded_qc": 15, "excluded_doublets": 4},
        "s08_clustering": {"n_clusters": 5},
        "s09_markers": {"unique_markers": 42},
        "s10_annotation": {"n_cell_types": 3, "unassigned_cells": 10, "mixed_clusters": ["private-cluster"]},
    }.items():
        ctx.mark_complete(step, {"metrics": metrics, "messages": ["private-log"], "warnings": ["private-warning"]})
    return ctx


def test_ranked_cross_step_checks_use_observed_denominators(monkeypatch):
    ctx = project()
    items = project_insights(ctx)
    assert items[0].steps == ("s08_clustering", "s09_markers", "s10_annotation")
    text = interpret_project(ctx)
    assert "42 distinct" in text and "1 mixed" in text and "10 cells unassigned" in text
    assert "15/200" in text and "excluded 19" in text and "retained 181" in text and "4 beyond" in text
    assert "20 cells were not tested" in text and "Surviving cells" in text and "private" not in text
    ctx.step_results["s10_annotation"]["metrics"]["mixed_clusters"] = ["4", 7]
    assert "4, 7" in interpret_project(ctx)
    ctx.step_results["s02_qc"]["metrics"]["qc_retention_gap_pp"] = 15.6
    assert "15.6 pp" in interpret_project(ctx)
    ctx.step_results["s04_filter"]["metrics"]["n_before"] = 199
    assert "denominators differ" in interpret_project(ctx) and "excluded 19" not in interpret_project(ctx)
    ctx.plugin_data["analysis_attempts"] = {"s03_doublets": {"status": "interrupted"}}
    assert "interrupted" in interpret_project(ctx) and "mixed" not in interpret_project(ctx)
    monkeypatch.setattr(i18n, "_current_language", "zh")
    assert "中断" in interpret_project(ctx) and "验证：" in interpret_project(ctx)


def test_untested_counts_follow_the_retained_population(mini_adata):
    ctx = project()
    ctx.adata = mini_adata
    ctx.step_results["s04_filter"]["metrics"]["n_after"] = mini_adata.n_obs
    mini_adata.obs["doublet_status"] = "tested"
    assert "not tested" not in interpret_project(ctx)
    mini_adata.obs.loc[mini_adata.obs.index[:2], "doublet_status"] = None
    assert "2/100 retained" in interpret_project(ctx)


def test_composition_never_combines_pathways_and_rejects_stale_attempts():
    ctx = project()
    ctx.mark_complete("s13_deg", {"params": {"test_method": "wilcoxon"},
                                  "metrics": {"comparison_run_id": "contrast", "n_comparisons": 1,
                                              "total_up": 16, "total_down": 28}})
    ctx.mark_complete("s14_gsea", {"params": {"fdr_threshold": .07},
                                   "metrics": {"comparison_run_id": "contrast", "passing_terms": 2, "tested_terms": 500}})
    text = interpret_project(ctx)
    assert "16 up" in text and "FDR ≤ 0.07" in text and "exploratory" in text
    ctx.step_results["s14_gsea"]["metrics"]["comparison_run_id"] = "other"
    assert "FDR" not in interpret_project(ctx) and "not linked" in interpret_project(ctx)
    ctx.mark_complete("s13_deg", {"params": {"test_method": "cell_proportions"},
                                  "metrics": {"tested_cell_types": 8, "significant_cell_types": 1}})
    text = interpret_project(ctx)
    assert "1 of 8" in text and "FDR" not in text and "denominator" in text
    ctx.plugin_data["analysis_attempts"] = {"s10_annotation": {"status": "invalidated"}}
    assert "mixed clusters" not in interpret_project(ctx)


@pytest.mark.parametrize("provider", ["openai", "deepseek", "qwen", "zhipu", "moonshot", "anthropic"])
def test_actual_sdk_probe_sends_only_fixed_request(monkeypatch, provider):
    seen = []
    def intercept(self, request, **kwargs):
        body = json.loads(request.content)
        seen.append((request, body))
        if provider == "anthropic":
            payload = {"type": "message", "role": "assistant", "stop_reason": "end_turn",
                       "content": [{"type": "thinking", "thinking": "internal"}, {"type": "text", "text": PROBE}]}
        else:
            payload = {"choices": [{"index": 0, "finish_reason": "stop", "message": {"role": "assistant", "content": PROBE}}]}
        return httpx.Response(200, request=request, json=payload)

    monkeypatch.setattr(httpx.Client, "send", intercept)
    connection_test(provider, api_key="test-placeholder")
    assert len(seen) == 1
    request, body = seen[0]
    assert request.url.scheme == "https"
    assert body["model"] == s20_llm.PROVIDERS[provider]["default_model"]
    assert "project_status" in str(body) and "private-cohort" not in str(body) and "test-placeholder" not in str(body)
    assert "temperature" not in body
    if provider == "openai":
        assert body["max_completion_tokens"] == 512 and "max_tokens" not in body
    elif provider == "deepseek":
        assert body["thinking"]["type"] == "disabled"
    elif provider == "moonshot":
        assert body["reasoning_effort"] == "low"


@pytest.mark.parametrize("provider", ["openai", "deepseek", "moonshot", "anthropic", "qwen", "zhipu"])
@pytest.mark.parametrize("mode", ["normal", "refusal", "partial", "tools"])
def test_only_complete_text_can_propose_a_plan(monkeypatch, provider, mode):
    def reply(self, request, **kwargs):
        if provider == "anthropic":
            reason = dict(normal="end_turn", refusal="refusal", partial="max_tokens", tools="tool_use")[mode]
            payload = {"type": "message", "role": "assistant", "stop_reason": reason,
                       "content": [{"type": "text", "text": PLAN}]}
        else:
            msg = {"role": "assistant", "content": PLAN}
            if mode == "refusal":
                msg["refusal"] = "No"
            reason = dict(normal="stop", refusal="stop", partial="length", tools="tool_calls")[mode]
            payload = {"choices": [{"index": 0, "finish_reason": reason, "message": msg}]}
        return httpx.Response(200, request=request, json=payload)

    monkeypatch.setattr(httpx.Client, "send", reply)
    bridge = LLMBridge(provider=provider, api_key="test-placeholder")
    question = "Run QC with minimum gene count 180"
    if mode == "normal":
        assert bridge.respond(question).action.plan[0].params == {"min_nfeature": 180}
    else:
        with pytest.raises(ProviderError) as error:
            bridge.respond(question)
        assert error.value.code == ("truncated" if mode == "partial" else "format")
        assert not bridge.ctx.messages


@pytest.mark.parametrize("done,reason", [(False, "stop"), (True, "length"), (True, "load")])
def test_local_incomplete_response_is_not_an_action(monkeypatch, done, reason):
    import requests

    def post(*args, **kwargs):
        response = requests.Response()
        response.status_code = 200
        response._content = json.dumps({"done": done, "done_reason": reason,
                                        "message": {"role": "assistant", "content": PROBE}}).encode()
        return response

    monkeypatch.setattr(requests.Session, "post", post)
    with pytest.raises(ProviderError):
        connection_test("ollama", "installed")


def test_input_hints_send_only_fixed_categories():
    bridge = LLMBridge(provider="moonshot")
    bridge.ctx.input_profile = {"species": "mouse", "assay": "plate", "counts": "unchecked",
                                "libraries": "private", "sample": "private"}
    assert bridge.ctx.provider_summary()["input_profile"] == {
        "species": "mouse", "assay": "plate", "counts": "unchecked"}
    bridge.ctx.input_profile = {"species": "private", "assay": ["plate"], "counts": "raw"}
    assert bridge.ctx.provider_summary()["input_profile"] == {}


def test_local_model_uses_loopback_and_rejects_redirects(monkeypatch):
    import requests

    def intercept(self, url, **kwargs):
        assert self.trust_env is False and kwargs["allow_redirects"] is False
        assert url == "http://localhost:11434/api/chat"
        response = requests.Response()
        response.status_code = 302
        response.headers["Location"] = "https://example.invalid"
        return response
    monkeypatch.setattr(requests.Session, "post", intercept)
    with pytest.raises(ProviderError):
        connection_test("ollama", "installed")


@pytest.mark.parametrize(("code", "kind"), [(401, "auth"), (403, "access"), (404, "model"), (429, "limit"),
                                            (503, "unavailable"), (408, "timeout")])
def test_provider_failures_do_not_leak_or_retry(monkeypatch, code, kind):
    calls = []
    def reject(self, request, **kwargs):
        calls.append(request)
        return httpx.Response(code, request=request, json={"error": {"message": "private-raw-body"}})
    monkeypatch.setattr(httpx.Client, "send", reject)
    with pytest.raises(ProviderError) as caught:
        connection_test("openai", api_key="test-placeholder")
    assert caught.value.code == kind and "private" not in str(caught.value) and len(calls) == 1
    assert provider_error(TimeoutError()).code == "timeout"


@pytest.mark.parametrize("reply", [
    PLAN + PLAN, PLAN[:-2], PLAN.replace("180", "NaN"), PLAN.replace("180", "0.8"),
    PLAN.replace("180", "true"), PLAN.replace("180", "null"), PLAN.replace("180", '180,"min_nfeature":190'),
    PLAN.replace("180", "180.1"), PLAN.replace("s02_qc", "s01_load"), PLAN.replace("s02_qc", "s20_llm"),
    PLAN.replace("min_nfeature", "invalid"), PLAN.replace("}]", "}, {}]"),
    '{"action":"skill","skill":"project_status","arguments":{"n_cells":134}}',
    '{"action":"execute_plan","plan":[{"module":"s14_gsea","params":{"gmt_path":"local.gmt"}}]}',
])
def test_partial_or_ambiguous_plan_fails_as_a_unit(reply):
    with pytest.raises(ProviderError):
        parse_agent_response(reply)


def test_local_and_remote_turns_and_project_revisions_are_separate(monkeypatch):
    ctx = project()
    bridge = LLMBridge(provider="deepseek", api_key="test-placeholder")
    bridge.load_context(ctx)
    bridge.ctx.focused_step = "s08_clustering"
    calls = []
    def answer(**kwargs):
        calls.append(json.loads(kwargs["prompt"]))
        return "A cautious answer"
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    assert "15/200" in run_agent_skill(bridge.respond("综合解读").action, bridge.ctx)
    assert not calls and not bridge.ctx.messages
    assert bridge.respond("What might cause my clustering to differ between donors?").reply == "A cautious answer"
    assert "private" not in str(calls)
    assert "5 clusters" in calls[0]["recorded_project"]["evidence"]["s08_clustering"]
    assert "4 beyond" in calls[0]["recorded_project"]["review"]
    assert "previous_turns" in calls[0] and not calls[0]["previous_turns"]
    ctx.revision = "another"
    bridge.load_context(ctx)
    assert not bridge.ctx.messages
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: PLAN)
    for question in ["Do not run anything", "How do I change the settings?", "不用执行，只看设置"]:
        with pytest.raises(ProviderError):
            bridge.respond(question)
        assert not bridge.ctx.messages
    assert bridge.respond("Run QC with a 180 gene threshold").action.plan[0].params["min_nfeature"] == 180
    assert local_assist("Key findings across steps").action.skill == "project_insights"


@pytest.mark.parametrize("message", ["/ask Explain my QC results", "问模型：综合解读有什么局限？"])
def test_read_only_model_turns_skip_local_keywords_but_cannot_act(monkeypatch, message):
    calls = []
    def answer(**kwargs):
        calls.append(kwargs)
        return ["Check the denominator.", PLAN, PROBE][len(calls) - 1]
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    assert LLMBridge(provider="offline").respond(message).action is None and not calls
    bridge = LLMBridge(provider="openai")
    assert bridge.respond(message).reply == "Check the denominator."
    prompt = calls[0]["system"]
    assert "read-only" in prompt and "execute_plan" not in prompt and "Action Schema" not in prompt
    assert "literal Unknown" in prompt and "donor genotypes" in prompt
    assert "s13_deg" in prompt and "celltype_col" in prompt
    expected = message.removeprefix("/ask ").removeprefix("问模型：")
    assert json.loads(calls[0]["prompt"])["question"] == expected
    for _ in range(2):
        with pytest.raises(ProviderError):
            bridge.respond(message)
        assert not bridge.ctx.messages


@pytest.mark.parametrize(("question", "standalone"), [
    ("/ask Hypothetical: each donor is from a different lab. How would we compare labs?", True),
    ("问模型：假如每个文库只有一种处理，怎样区分技术和处理效应？", True),
    ("问模型：假设有三组，结合当前项目应该如何分层？", False),
    ("/ask Suppose we apply this to my project. Which steps are missing?", False),
    ("/ask How does my QC compare with the hypothetical design?", False),
])
def test_hypothetical_turns_omit_unrelated_project_and_history(monkeypatch, question, standalone):
    from scatelier.engine.llm_bridge import ConversationTurn
    seen = []
    def answer(**kwargs):
        seen.append(kwargs)
        return "Check the design."

    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    bridge.ctx.messages.append(ConversationTurn("user", "Earlier project question"))
    assert bridge.respond(question).action is None
    assert len(seen) == 1
    payload = json.loads(seen[0]["prompt"])
    assert (payload["recorded_project"] == {}) is standalone
    assert (payload["previous_turns"] == []) is standalone
    assert ("hypothetical design, not a project review" in seen[0]["system"]) is standalone
    assert "execute_plan" not in seen[0]["system"]


@pytest.mark.parametrize(("question", "reply", "expected"), [
    ("Can I make more donors by splitting cells?", "It always produces false positives.", "Pseudoreplication"),
    ("同一供体分成两组呢？", "这样做必然产生显著差异。", "Pseudoreplication"),
    ("同一个供体拆开分析？", "这会系统性地低估供体间方差，夸大显著性。", "Pseudoreplication"),
    ("Does batch correction fix confounding?", "It would remove all disease signal.", "confounding"),
    ("Batch confounding?", "Correction cannot separate effects\u2014it would erase the difference.", "confounding"),
    ("批次混杂怎么办？", "校正必定消除真实差异。", "confounding"),
    ("怎么判断细胞类型？", "可以用供体基因型验证。", "genotypes"),
    ("怎么判断细胞类型？", "用基因型确认供体，另用独立标签验证细胞类型。", ""),
    ("What does a donor genotype reveal?", "It identifies the sample.", ""),
    ("一个供体够吗？", "伪重复不一定会产生假阳性。", ""),
    ("Batch confounding?", "We cannot say correction will remove the effect.", ""),
    ("Can expression confirm cell type?", "Verify with an independent protein panel.", ""),
])
def test_local_cautions_keep_the_raw_reply_and_do_not_call_again(monkeypatch, question, reply, expected):
    calls = []
    def answer(**kwargs):
        calls.append(kwargs)
        return reply
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    bridge = LLMBridge(provider="deepseek")
    response = bridge.respond("/ask " + question)
    assert len(calls) == 1 and response.raw == response.reply == bridge.ctx.messages[-1].content == reply
    if expected:
        assert expected in response.local_caution
    else:
        assert not response.local_caution


@pytest.mark.parametrize(("language", "question", "expected"), [
    ("en", "Does high expression of a marker establish cell-type accuracy?", "independent cell-type labels"),
    ("zh", "某基因阳性细胞全部标为一种类型，注释正确率是百分之百吗？", "独立的类型标签"),
    ("en", "Are donor genotypes useful for identifying sample origin?", ""),
    ("zh", "阳性表达细胞占多少？", ""),
])
def test_expression_is_not_an_accuracy_reference(language, question, expected, monkeypatch):
    from scatelier.engine.assistant_harness import interpretation_caution
    monkeypatch.setattr(i18n, "_current_language", language)
    note = interpretation_caution(question, "100%")
    if expected:
        assert expected in note
    else:
        assert not note


def test_reject_credential_in_model_or_question_before_sending(monkeypatch):
    monkeypatch.setattr(httpx.Client, "send", lambda *a, **kw: pytest.fail("Sent a credential in the body"))
    with pytest.raises(ProviderError, match="rejected"):
        connection_test("openai", model="test-placeholder", api_key="test-placeholder")
    with pytest.raises(ProviderError, match="rejected"):
        LLMBridge(provider="openai", api_key="test-placeholder").respond("/ask My key is test-placeholder")


def test_foreign_token_cannot_be_sent_as_a_model_or_chat_message(monkeypatch):
    monkeypatch.setattr(httpx.Client, "send", lambda *a, **kw: pytest.fail("Credential sent"))
    token = "sk-" + "z" * 32
    with pytest.raises(ProviderError, match="Nothing was sent"):
        connection_test("deepseek", model=token, api_key="different-key")
    with pytest.raises(ProviderError, match="Nothing was sent"):
        LLMBridge(provider="deepseek", api_key="different-key").respond("/ask " + token)
    with pytest.raises(ProviderError, match="Nothing was sent"):
        LLMBridge(provider="deepseek", api_key="different-key").chat("Bearer " + "x" * 30)


def test_live_manual_only_advertises_permitted_parameters():
    from scatelier.engine.agent import build_dynamic_module_catalog
    manual = build_dynamic_module_catalog(include_advanced=True)
    assert "min_nfeature:int" in manual and "leiden_resolution:float" in manual
    for forbidden in ("- s01_load |", "- s20_llm |", "gmt_path:", "raw_data_path:", "api_key:", "gene_sets_gmt:"):
        assert forbidden not in manual
