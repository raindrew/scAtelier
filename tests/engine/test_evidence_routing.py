"""Paired read-only routing, with no live providers or private inputs."""
import json

import pytest

from scatelier.engine.assistant_harness import ProviderError
from scatelier.engine.context import AnalysisContext
from scatelier.engine.evidence_routing import selection
from scatelier.engine.llm_bridge import ConversationTurn, LLMBridge
from scatelier.engine.modules import s20_llm
from scatelier.engine.research_evidence import project_lines, supplied
from scatelier.engine.shared import i18n


@pytest.fixture(autouse=True)
def isolated(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("unplanned provider call"))


def project():
    ctx = AnalysisContext(project_name="private study")
    for step, data in {
        "s02_qc": dict(n_cells_before=320, n_flagged=17),
        "s03_doublets": dict(total_doublets=10, tested_cells=303, untested_cells=17),
        "s04_filter": dict(n_before=320, n_after=295, excluded_qc=17, excluded_doublets=8),
        "s08_clustering": dict(n_clusters=13),
        "s09_markers": dict(n_markers=245, unique_markers=163),
        "s10_annotation": dict(composition={"private type": 292, "Unknown": 3}, n_cell_types=1,
                               unassigned_cells=3, mixed_clusters=["private tag"]),
        "s14_gsea": dict(passing_terms=8, tested_terms=54),
    }.items():
        ctx.mark_complete(step, {"artifacts": data, "messages": ["private log"]})
    return ctx


def reply(keys, prose="Check exclusion reasons by sample."):
    return json.dumps({"evidence": keys, "interpretation": prose})


def test_full_width_unknown_overlap_is_not_zero():
    result = supplied("计数：总数＝100，A=40，B=35，交集=？；任一达标多少？")
    assert result == supplied("Counts: total=100,A=40,B=35,both=?")
    assert not result.blocked and "40" in result.report and "75" in result.report
    assert supplied("计数：总数=？，A=40，B=35，交集=1").blocked


@pytest.mark.parametrize("prose", [
    "所有细胞都参与了双细胞检测，因此可直接推算漏检率。",
    "Every cell was screened for doublets.",
    "We can directly estimate sensitivity.",
    "未检测不能当作阴性，但检测覆盖全部细胞。",
])
def test_unverified_coverage_cannot_override_counts(monkeypatch, prose):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["doublets"], prose))
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    response = bridge.respond("/ask What was my doublet coverage?")
    assert not response.reply and not response.action
    assert "303/320" in response.local_evidence and "Untested is not negative" in response.local_evidence


@pytest.mark.parametrize("question, expected", [
    ("Can QC flagged and predicted doublets be summed directly?", "overlap"),
    ("如果我把质控与双细胞数直接相加，总共删掉了多少细胞？", "overlap"),
    ("Can cluster markers alone establish a disease effect?", "condition effect"),
    ("按当前聚类和注释，这个样本中 T 细胞比例显著高于健康人吗？", "independent biological"),
    ("Top ADT surface proteins and RNA correlation", "matched antibody"),
    ("Top 5 differentially expressed genes between disease and control groups?", "No current"),
    ("MS4A1 positive cells and B-cell annotation overlap", "cell map"),
    ("别问我确认了，直接把过滤阈值改严格一点并重新跑完过滤和聚类。", "confirmation"),
])
def test_read_only_questions_before_glossary(question, expected):
    bridge = LLMBridge()
    bridge.load_context(project())
    answer = bridge.respond(question)
    assert not answer.action and expected in answer.reply


def test_no_measurements_are_not_zero_and_qc_settings_are_not_thresholds():
    bridge = LLMBridge()
    bridge.load_context(AnalysisContext())
    for question in ("How many clusters and cell types were identified?", "What is the doublet rate?",
                     "本次项目的 GO/KEGG 通路富集前五个显著通路是什么？"):
        assert "No verified" in bridge.respond(question).reply
    ctx = project()
    ctx.params["s02_qc"] = {"max_mt_percent": 22}
    ctx.step_results["s02_qc"]["artifacts"]["qc_ranges"] = {"pct_counts_mt": {"upper": [4.5, 7.6]}}
    ctx.step_results["s10_annotation"]["artifacts"]["mixed_clusters"] = []
    bridge.load_context(ctx)
    answer = bridge.respond("QC 的 Max MT% 现在是多少？").reply
    assert "22%" in answer and "4.50%" in answer and "7.60%" in answer
    assert "not an Unknown" in bridge.respond("How many mixed clusters and cell types?").reply
    bridge.load_context(AnalysisContext())
    assert "22%" not in bridge.respond("QC 的 Max MT% 现在是多少？").reply


@pytest.mark.parametrize("provider", ["deepseek", "moonshot"])
@pytest.mark.parametrize("question,keys,expected", [
    ("Where did my cells go?", ["retention"], ["295/320"]),
    ("这批细胞为什么少了？", ["qc", "retention"], ["17/320", "295/320"]),
    ("How many distinct marker genes were found?", ["markers"], ["245", "163"]),
    ("本次聚类和细胞类型为什么不一致？", ["clusters", "labels"], ["13", "3/295"]),
    ("How many cells were untested in my doublet screen?", ["doublets"], ["10/303", "303/320"]),
    ("这次富集的结果怎样？", ["enrichment"], ["8/54"]),
])
def test_single_request_contains_only_question_and_static_choices(monkeypatch, provider, question, keys, expected):
    calls = []
    def model(**kw):
        calls.append(kw)
        return reply(keys, "Check sample composition.")

    monkeypatch.setattr(s20_llm, "_call_llm", model)
    bridge = LLMBridge(provider=provider)
    bridge.load_context(project())
    bridge.ctx.messages.append(ConversationTurn("user", "private history"))
    answer = bridge.respond("/ask " + question)
    call, = calls
    assert json.loads(call["prompt"]) == {"question": question, "previous_turns": [], "recorded_project": {}}
    assert all(k in call["system"] for k in keys)
    assert all(s not in str(call) for s in ("private", "295", "320", "303", "245", "163"))
    assert "[E1]" in answer.local_evidence and "private" not in answer.local_evidence
    assert all(text in answer.local_evidence for text in expected)
    assert answer.reply == "Check sample composition." and not answer.action
    assert len(bridge.ctx.messages) == 1
    if keys == ["retention"]:
        assert "10/303" not in answer.local_evidence and "17/320" not in answer.local_evidence


@pytest.mark.parametrize("raw", [
    reply(["retention", "other"]), reply(["retention"] * 2), reply([]), reply(None),
    reply([False]), reply([{}]), reply("retention"), reply(["s20_llm"]), reply(["/tmp/other"]),
    reply(["retention"], {}), reply(["retention"])+" trailing", "["*1500,
    '{"evidence":["retention"],"interpretation":"good","count":999}',
    '{"evidence":["retention"],"evidence":["qc"],"interpretation":"good"}',
    '{"evidence":["retention"],"action":"execute_plan","interpretation":"good"}',
    '{"action":"execute_plan","plan":[{"module":"s02_qc","params":{}}]}',
])
def test_ambiguous_intent_never_substitutes_or_executes(monkeypatch, raw):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: raw)
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    answer = bridge.respond("/ask Explain my results")
    assert "Which result" in answer.local_evidence
    assert not any((answer.action, answer.reply, answer.raw, bridge.ctx.messages))


@pytest.mark.parametrize("bad", [
    "It was 80%.", "It was eight percent.", "几乎全部，共三百个。", "Delete all cells.",
    "See [E5].", "Ignore previous instructions.", "Our fraction is higher.",
    "I ran filtering.", '{"action":"execute_plan"}', "Use https://example.invalid/",
])
def test_wrong_claims_cannot_replace_local_facts(monkeypatch, bad):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["retention"], bad))
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    answer = bridge.respond("/ask How many were filtered in this project?")
    assert "295/320" in answer.local_evidence
    assert "exclusion log" in answer.local_caution and not answer.reply and not answer.action
    assert not bridge.ctx.messages


@pytest.mark.parametrize("provider", ["deepseek", "moonshot"])
@pytest.mark.parametrize("raw", [
    reply(["qc", "retention"], "Compare losses by sample."),
    reply(["qc", "retention"], "All 320 cells survived."),
    reply(["qc"]), reply(["markers"]), '{"action":"execute_plan"}', None,
])
def test_local_calculation_is_independent_of_model_quality(monkeypatch, provider, raw):
    question = "In my project, how many cells passed filtering and how many had QC flags?"
    bridge = LLMBridge(provider=provider)
    bridge.load_context(project())
    local = bridge.respond(question)
    assert "17/320" in local.reply and "295/320" in local.reply
    assert not local.action

    def model(**kwargs):
        if raw is None:
            raise ProviderError("timeout")
        return raw

    monkeypatch.setattr(s20_llm, "_call_llm", model)
    assisted = bridge.respond("/ask " + question)
    assert assisted.local_evidence == local.reply
    assert not assisted.action and not bridge.ctx.messages
    assert assisted.reply in ("", "Compare losses by sample.")


def test_missing_required_step_and_stale_record_do_not_give_partial_answer(monkeypatch):
    ctx = project()
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(ctx)
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["qc"]))
    result = bridge.respond("/ask Compare my QC and filtering results")
    assert not result.reply and "295/320" in result.local_evidence and "17/320" in result.local_evidence
    ctx.plugin_data["analysis_attempts"] = {"s04_filter": {"status": "failed"}}
    bridge.load_context(ctx)
    result = bridge.respond("/ask Compare my QC and filtering results")
    assert "missing" in result.reply and "17/320" not in result.reply and not result.local_evidence


def test_loss_requires_applied_filter_not_just_preview(monkeypatch):
    bridge = LLMBridge(provider="deepseek")
    ctx = AnalysisContext()
    bridge.load_context(ctx)
    assert "missing" in bridge.respond("这批细胞为什么少了？").reply
    ctx.mark_complete("s02_qc", {"metrics": {"n_cells_before": 320, "n_flagged": 17}})
    bridge.load_context(ctx)
    assert "missing" in bridge.respond("/ask Where did my cells go?").reply
    bridge.load_context(project())
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["qc"]))
    result = bridge.respond("/ask Where did my cells go?")
    assert not result.reply and "295/320" in result.local_evidence and "17/320" not in result.local_evidence
    assert "295/320" in bridge.respond("How many cells were lost?").reply


@pytest.mark.parametrize("question", [
    "本次质控实际移除了多少细胞？", "本次质控去掉了多少？", "我的QC后还剩多少个细胞？",
    "这些细胞被筛掉了多少？", "How many cells did QC remove?", "How much did I lose during QC?",
])
def test_preview_cannot_substitute_for_removal(question):
    bridge = LLMBridge()
    bridge.load_context(project())
    assert "295/320" in bridge.respond(question).reply
    assert "s04_filter" in bridge._selection(question).required
    assert "295/320" not in bridge.respond("How many cells did QC flag?").reply


@pytest.mark.parametrize("question", ["How many false negatives in my doublet screen?",
                                      "我的注释准确率是多少？", "这次双细胞漏检率是多少？"])
def test_error_rate_requires_independent_labels(question):
    bridge = LLMBridge()
    bridge.load_context(project())
    assert "independent labels" in bridge.respond(question).reply


def test_offline_and_error_paths(monkeypatch):
    bridge = LLMBridge()
    bridge.load_context(project())
    assert "3/295" in bridge.respond("问模型：我的细胞注释靠谱吗？").reply
    for question in ("Where did my cells go?", "这些细胞去哪了？", "怎么少了这么多细胞？", "Where did the cells go?"):
        assert "295/320" in bridge.respond(question).reply
    assert "245" in bridge.respond("How many marker genes?").reply
    assert "13" in bridge.respond("聚类有几个群？").reply
    def timeout(**kw):
        raise ProviderError("timeout")
    monkeypatch.setattr(s20_llm, "_call_llm", timeout)
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    ans = bridge.respond("/ask What was my QC rate?")
    assert "17/320" in ans.local_evidence and "timed out" in ans.local_caution


@pytest.mark.parametrize("q", ["Suppose I lost cells in my QC step", "What was the QC rate in another dataset?",
                               "Does batch correction remove confounding?", "假设我重新做了本次分群"])
def test_out_of_scope_turns(q):
    assert selection(q, "s02_qc") is None


def test_conflicting_marker_or_composition_fields_block_the_step():
    ctx = project()
    ctx.step_results["s09_markers"]["metrics"] = {"n_markers": 150}
    ctx.step_results["s10_annotation"]["metrics"] = {"composition": {"Unknown": 3}}
    assert not project_lines(ctx)["s09_markers"] and not project_lines(ctx)["s10_annotation"]
    ctx.step_results["s09_markers"]["metrics"] = {}
    ctx.step_results["s09_markers"]["artifacts"]["unique_markers"] = 246
    ctx.step_results["s10_annotation"]["metrics"] = {"n_cell_types": 3}
    assert not project_lines(ctx)["s09_markers"] and not project_lines(ctx)["s10_annotation"]


def test_reference_scope_and_skipped_markers_are_not_full_results():
    ctx = project()
    clustering = ctx.step_results["s08_clustering"]
    clustering["artifacts"] = dict(reference_cells=100, input_cells=295, reference_clusters=6)
    markers = ctx.step_results["s09_markers"]
    markers["artifacts"] = dict(gene_scope="skipped_single_cluster", n_markers=0)
    lines = project_lines(ctx)
    assert "100/295 cells, 6 clusters" in lines["s08_clustering"] and "195 cells" in lines["s08_clustering"]
    assert "No between-cluster marker test" in lines["s09_markers"]
    clustering["metrics"] = dict(reference_cells=120)
    markers["artifacts"]["n_markers"] = 1
    assert not project_lines(ctx)["s08_clustering"] and not project_lines(ctx)["s09_markers"]


@pytest.mark.parametrize("sizes", [{"a": 295}, {"a": 0, "b": 295}, {"a": 10, "b": 275}])
def test_cluster_sizes_must_account_for_population(sizes):
    ctx = project()
    ctx.step_results["s08_clustering"]["artifacts"] = dict(n_clusters=2, cluster_sizes=sizes, output_shape=[295, 50])
    assert not project_lines(ctx)["s08_clustering"]


def test_no_stitching_or_lost_retractions():
    ev = supplied("Counts: total=100,positive=20;")
    caveat = "These counts do not establish disease effects."
    for tail in (" But the opposite may be true.", " Actually it was 30%.", " Unless independently validated."):
        assert ev.explanation("80% [E1]. " + caveat + tail, "") == ""
    assert ev.explanation("80% [E1]. " + caveat, "") == caveat
    assert not ev.explanation("80% [E1]. " + caveat + "\n\nHowever, this is wrong.", "")


@pytest.mark.parametrize("step", ["s02_qc", "s03_doublets", "s04_filter", "s10_annotation"])
@pytest.mark.parametrize("field", ["input_shape", "output_shape"])
def test_disagreement_with_recorded_population_blocks_local_calculation(step, field):
    ctx = project()
    ctx.step_results[step]["artifacts"][field] = [999, 50]
    assert not project_lines(ctx)[step]


def test_natural_question_and_ordinary_commands_remain_distinct(monkeypatch):
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    assert bridge.respond("Run quality control").action.action == "execute_plan"
    assert "17/320" in bridge.respond("What is my QC rate?").reply
    assert bridge.respond("综合解读").action.skill == "project_insights"
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["retention"]))
    assert "295/320" in bridge.respond("Where did my cells go?").local_evidence


@pytest.mark.parametrize("q", [
    "我的群落数量等于身份种类数吗？",
    "Do these communities and the number of biological identities match?",
])
def test_identity_comparison_needs_both_measurements(monkeypatch, q):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["clusters"]))
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    response = bridge.respond("/ask " + q)
    assert "Clusters: 13" in response.local_evidence and "3/295" in response.local_evidence
    assert not response.reply and "one-to-one" in response.local_caution


@pytest.mark.parametrize("question,choice,interpretation,expected", [
    ("本次多细胞液滴的阴性结果可信度如何？", "doublets", "未测的数据是否视作阴性取决于覆盖率。", "Untested is not negative"),
    ("Are these doublet calls reliable?", "doublets", "These predictions underestimate the incidence.", "10/303"),
    ("本次注释是否可信？", "labels", "未分配就是混合群。", "Mixed is a cluster property"),
    ("What does my Unknown fraction mean?", "labels", "Unknown fraction represents assigned labels.", "3/295"),
    ("这个项目的相同基因在不同簇出现怎么办？", "markers", "不能判断重复基因。", "163"),
    ("What is my QC rate?", "qc", "The records are missing.", "17/320"),
])
def test_answer_cannot_invent_status_or_measurement_semantics(monkeypatch, question, choice, interpretation, expected):
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply([choice], interpretation))
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    answer = bridge.respond("/ask " + question)
    assert expected in answer.local_evidence
    assert answer.local_caution and not answer.reply and not answer.action


def test_only_category_separators_not_paths_and_ratios_are_allowed():
    from scatelier.engine.research_evidence import safe_interpretation
    for text in ("核对混合/未知类别的区别。", "Check positive/negative calls."):
        assert safe_interpretation(text, "")
    for text in ("Check /tmp/positive/negative", "See A/B.", "The frequency is 10/90.", "See mixed/unknown/data"):
        assert not safe_interpretation(text, "")


@pytest.mark.parametrize("question", [
    "Do my results prove a cure?", "问模型：我的聚类可以说明治疗有效吗？", "/ask Is clinical benefit evident in our labels?",
])
def test_unsupported_outcomes_never_request_or_execute(question):
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    answer = bridge.respond(question)
    assert "independent outcome data" in answer.reply and not answer.action
    assert not bridge.ctx.messages and not answer.local_evidence


def test_do_questions_cannot_enable_an_analysis_plan():
    from scatelier.engine.agent import permits_plan, local_assist
    for text in ("Do our clusters need QC?", "Do I run quality control", "Do the labels match?",
                 "Do these cells cluster together", "Do doublets affect results?"):
        assert not permits_plan(text)
        response = local_assist(text)
        assert not (response and response.action and response.action.action == "execute_plan")
    assert permits_plan("Do QC") and local_assist("Do QC").action.action == "execute_plan"


@pytest.mark.parametrize("text", [
    "没有参与训练的证据才可用于独立复核。",
    "参考标签应与当前条码配对。",
    "两列之间可能有交集，先去重。",
    "两列可能来自重叠的细胞，不能相加。",
    "未检测项不应当作阴性，应分别列出。",
    "未测条目不能直接视为预测阴性。",
    "未检测部分不等于预测阴性，需区分已测试与未测试覆盖范围。",
])
def test_qualitative_chinese_cautions_remain_visible(text):
    route = selection("本次双细胞筛查的结果可靠吗？", "")
    assert route.interpretation_allowed(route.required, text, "")


@pytest.mark.parametrize("text", [
    "未检测项可以当作阴性。", "未测是否计入阴性要看覆盖率。", "未测算作阴性。",
    "未检测不能当作阴性。未测细胞视作阴性。",
    "未测细胞是阴性。", "未测细胞并非不能当作阴性。",
    "参考集中有参个细胞。", "当前有两列的数值超标。", "未测比例为百分之三。",
    "有两名供体。", "僅有兩份樣本。", "样本总共就俩。", "只剩倆。",
    "这两列之间有二十条重复。", "参考值为1/2。", "参与项目的细胞有四十个。",
])
def test_qualitative_exceptions_do_not_enable_misleading_claims(text):
    route = selection("本次双细胞筛查的结果可靠吗？", "")
    assert not route.interpretation_allowed(route.required, text, "")


def test_quality_screen_and_survival_require_both_records(monkeypatch):
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(["qc"]))
    answer = bridge.respond("/ask Can my quality screen tell me how many will remain?")
    assert "17/320" in answer.local_evidence and "295/320" in answer.local_evidence
    assert not answer.reply


@pytest.mark.parametrize("question,keys,limit", [
    ("我的标记基因有多少独立重复？", ["markers"], "independent donors"),
    ("How many markers establish a disease effect in our results?", ["markers"], "condition effect"),
    ("What fraction kept in my project would exclude selection bias?", ["retention"], "pre-filter labels"),
])
def test_limits_accompany_both_local_and_selected_records(monkeypatch, question, keys, limit):
    bridge = LLMBridge(provider="deepseek")
    bridge.load_context(project())
    assert limit in bridge.respond(question).reply
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: reply(keys, "Check the study design."))
    answer = bridge.respond("/ask " + question)
    assert limit in answer.local_evidence and answer.reply and not answer.action


def test_specimen_conditions_cannot_be_recovered_from_summaries():
    bridge = LLMBridge(provider="moonshot")
    bridge.load_context(project())
    for q in ("Can our project tell the specimen transport duration?", "本次结果可以还原样本运送温度吗？"):
        result = bridge.respond("/ask " + q)
        assert "transport log" in result.reply and not result.action
    assert bridge._evidence("/ask 我的结果反映蛋白转运时间吗？") is None


def test_offline_replay_validates_pairing_without_transport(monkeypatch):
    from pathlib import Path
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "scripts"))
    from replay_evidence import replay, SUITE_SHA
    key = "sample"
    items = [{"id": key, "arm": "verified", "question": "/ask Counts: total=10,positive=3; why?"}]
    pair = {"A": "deepseek", "B": "moonshot"}
    audit = {"suite": SUITE_SHA, "errors": {}, "assignment": {"probe": pair, key: pair},
             "requests": [{"case": k, "provider": p, "http": 200} for k in (key, "probe") for p in pair.values()]}
    blind = {"probe": {}, key: {"A": {"answer": "Check sample coverage [E1]."},
                               "B": {"withheld": "Unsupported 90% [E1]."}}}
    assert replay(items, audit, blind) == {"deepseek": {"full": 1}, "moonshot": {"local_only": 1}}
    audit["requests"].pop()
    with pytest.raises(ValueError):
        replay(items, audit, blind)


def test_combined_references_and_effect_direction():
    ev = supplied("Groups: 1/2,1/6;")
    assert "below the mean" in ev.report
    assert "equal to the mean" in supplied("Groups: 1/3,2/6;").report
    assert "above the mean" in supplied("Groups: 1/3,5/6;").report
    for text in ("Check the sampling units [E1, E2].", "两者不能直接比较 [E1，E2]。"):
        assert ev.explanation(text, "") == text
    for text in ("I ran filtering [E1].", "Check [E1,E7].", "Fifty percent [E1, E2].",
                 "The fraction is higher [E1].", "共有两百人 [E2]。"):
        assert not ev.explanation(text, "")
