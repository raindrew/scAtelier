"""Tests for the scAtelier LLM agent orchestration layer."""

import copy

import pytest

from scatelier.engine.agent import (
    AgentAction,
    AgentPlanStep,
    local_assist,
    parse_agent_response,
    run_agent_skill,
    validate_agent_plan,
)
from scatelier.engine.context import AnalysisContext
from scatelier.engine.registry import clear_registry, get_module, load_builtin_modules


def test_parse_execute_plan_from_fenced_json():
    response = parse_agent_response(
        "I will prepare QC first.\n```json\n"
        '{"action":"execute_plan","plan":[{"module":"s02_qc","params":{"min_nfeature":200},"reason":"QC first"}]}'
        "\n```"
    )

    assert "prepare QC" in response.reply
    assert response.action is not None
    assert response.action.action == "execute_plan"
    assert response.action.plan[0].module_id == "s02_qc"
    assert response.action.plan[0].params["min_nfeature"] == 200


def test_local_beginner_question_uses_basics_skill():
    response = local_assist("QC 是什么？")

    assert response is not None
    assert response.action is not None
    assert response.action.action == "skill"
    assert response.action.skill == "single_cell_basics"
    assert "qc" in response.action.arguments["topic"]


def test_local_run_request_maps_to_executable_plan():
    response = local_assist("帮我运行 QC")

    assert response is not None
    assert response.action is not None
    assert response.action.action == "execute_plan"
    assert [step.module_id for step in response.action.plan] == ["s02_qc"]


def test_plan_validation_inserts_missing_dependencies(mini_adata):
    load_builtin_modules()
    ctx = AnalysisContext(adata=mini_adata)
    ctx.completed_steps.update({"s01_load", "s02_qc", "s03_doublets"})
    action = AgentAction(
        "execute_plan",
        plan=[AgentPlanStep("s05_normalize", {}, "Normalize after filtering")],
    )

    validation = validate_agent_plan(action, ctx)

    assert validation.ok, validation.errors
    assert [step.module_id for step in validation.action.plan] == ["s04_filter", "s05_normalize"]


def test_single_cell_basics_skill_returns_local_knowledge():
    text = run_agent_skill(AgentAction("skill", skill="single_cell_basics", arguments={"topic": "annotation"}))

    assert "annotation" in text.lower()
    assert "marker" in text.lower()


def test_load_builtin_modules_restores_registry_after_clear():
    load_builtin_modules()
    assert get_module("s02_qc") is not None
    clear_registry()
    assert get_module("s02_qc") is None
    load_builtin_modules()
    assert get_module("s02_qc") is not None


def test_backed_reference_plan_does_not_insert_unsupported_preprocessing(tmp_path, mini_adata):
    from scatelier.engine.storage import BackedExpression
    source = tmp_path / "counts.h5ad"
    mini_adata.write_h5ad(source)
    data = BackedExpression(source)
    context = AnalysisContext(adata=data, completed_steps={"s01_load"})
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s08_clustering", {}, "Reference projection")])
    validation = validate_agent_plan(action, context)
    assert validation.ok, validation.errors
    assert [step.module_id for step in validation.action.plan] == ["s08_clustering"]
    assert validation.warnings
    data.close()


def test_backed_composition_plan_does_not_insert_preprocessing(tmp_path, mini_adata):
    from scatelier.engine.storage import BackedExpression
    source = tmp_path / "counts.h5ad"
    mini_adata.write_h5ad(source)
    data = BackedExpression(source)
    context = AnalysisContext(adata=data, completed_steps={"s01_load"})
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s13_deg", {"test_method": "cell_proportions"}, "Compare donor fractions")])
    validation = validate_agent_plan(action, context)
    assert validation.ok, validation.errors
    assert [step.module_id for step in validation.action.plan] == ["s13_deg"]
    data.close()


def test_agent_rejects_gsea_after_composition(mini_adata):
    context = AnalysisContext(adata=mini_adata, completed_steps={"s10_annotation"})
    action = AgentAction("execute_plan", plan=[
        AgentPlanStep("s13_deg", {"test_method": "cell_proportions"}, "Compare fractions"),
        AgentPlanStep("s14_gsea", {}, "Invalid enrichment"),
    ])
    validation = validate_agent_plan(action, context)
    assert not validation.ok
    assert any("proportion" in error for error in validation.errors)


def test_local_integration_assessment_request_never_runs_correction():
    response = local_assist("帮我运行整合评估")
    assert response.action.plan[0].module_id == "s07_assess"


def test_explicit_completed_step_reruns_with_saved_settings_without_changing_state(mini_adata):
    context = AnalysisContext(adata=mini_adata, completed_steps={"s01_load", "s02_qc", "s08_clustering"},
        params={"s02_qc": {"species": "mouse", "max_mt_percent": 17.0}}, checkpoint_paths={"s08_clustering": "existing.h5ad"})
    snapshot = copy.deepcopy(context.to_dict())
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s02_qc", {"max_mt_percent": 12.0}, "Rerun QC")])
    validation = validate_agent_plan(action, context)
    assert validation.ok, validation.errors
    assert [step.module_id for step in validation.action.plan] == ["s02_qc"]
    assert validation.action.plan[0].params == {"species": "mouse", "max_mt_percent": 12.0}
    assert any("s08_clustering" in warning for warning in validation.warnings)
    assert context.to_dict() == snapshot
    assert action.plan[0].params == {"max_mt_percent": 12.0}


def test_plan_rebuilds_invalidated_dependencies_and_uses_explicit_later_settings(mini_adata):
    completed = {"s01_load", "s02_qc", "s03_doublets", "s04_filter", "s05_normalize"}
    context = AnalysisContext(adata=mini_adata, completed_steps=completed,
        params={"s02_qc": {"species": "mouse"}, "s03_doublets": {"expected_doublet_rate": .06},
                "s04_filter": {"filter_doublets": True}, "s05_normalize": {"n_hvg": 2500}})
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s05_normalize"), AgentPlanStep("s02_qc", {"max_mt_percent": 15.0})])
    validation = validate_agent_plan(action, context)
    assert validation.ok, validation.errors
    steps = validation.action.plan
    assert [step.module_id for step in steps] == ["s02_qc", "s03_doublets", "s04_filter", "s05_normalize"]
    assert steps[0].params == {"species": "mouse", "max_mt_percent": 15.0}
    assert steps[1].params == {"expected_doublet_rate": .06}
    assert steps[-1].params == {"n_hvg": 2500}
    assert context.completed_steps == completed


def test_saved_filter_settings_do_not_insert_unwanted_doublet_detection(mini_adata):
    context = AnalysisContext(adata=mini_adata, completed_steps={"s01_load", "s02_qc"},
        params={"s04_filter": {"filter_doublets": False}})
    validation = validate_agent_plan(AgentAction("execute_plan", plan=[AgentPlanStep("s05_normalize")]), context)
    assert validation.ok, validation.errors
    assert [step.module_id for step in validation.action.plan] == ["s04_filter", "s05_normalize"]
    assert validation.action.plan[0].params["filter_doublets"] is False


def test_agent_plan_rejects_unknown_parameters_instead_of_running_defaults(mini_adata):
    context = AnalysisContext(adata=mini_adata, completed_steps={"s01_load", "s07_batch"})
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s08_clustering", {"resolution": .8})])
    validation = validate_agent_plan(action, context)
    assert not validation.ok
    assert any("Unsupported parameter(s): resolution" in error for error in validation.errors)


@pytest.mark.parametrize("steps", [[], [AgentPlanStep("s02_qc"), AgentPlanStep("s02_qc", {"max_pct_mt": 15.0})]])
def test_empty_or_duplicate_plan_cannot_silently_succeed(mini_adata, steps):
    context = AnalysisContext(adata=mini_adata, completed_steps={"s01_load"})
    assert not validate_agent_plan(AgentAction("execute_plan", plan=steps), context).ok


def test_cyclic_plugin_dependencies_return_a_validation_error(mini_adata, monkeypatch):
    load_builtin_modules()
    monkeypatch.setattr(get_module("s02_qc"), "required_steps", lambda _data: ["s02_qc"])
    validation = validate_agent_plan(AgentAction("execute_plan", plan=[AgentPlanStep("s02_qc")]), AnalysisContext(adata=mini_adata))
    assert not validation.ok
    assert any("Cyclic dependency" in error for error in validation.errors)


@pytest.mark.parametrize("text", ["What does doublet detection do?", "How do I run QC?", "QC 分析是什么？", "Don't run QC", "不要运行QC"])
def test_questions_and_negative_requests_never_become_executable(text):
    response = local_assist(text)
    assert response is None or response.action is None or response.action.action != "execute_plan"


@pytest.mark.parametrize("text", ["Run QC with max_pct_mt=5", "重新运行聚类，把分辨率改为0.8", "Run QC and normalize", "Run QC without filtering", "运行QC然后标准化",
    "Run QC excluding red blood cells", "Run QC fast", "运行QC排除红细胞", "帮我运行聚类分辨率更高一点", "Run QC; normalize"])
def test_local_shortcut_does_not_discard_parameter_changes_or_constraints(text):
    assert local_assist(text) is None


def test_parameter_request_reaches_configured_model_instead_of_default_shortcut(monkeypatch):
    from scatelier.engine.llm_bridge import LLMBridge

    bridge = LLMBridge(provider="openai", api_key="test-placeholder")
    seen = []
    def chat(text):
        seen.append(text)
        return '{"action":"execute_plan","plan":[{"module":"s08_clustering","params":{"leiden_resolution":0.8}}]}'
    monkeypatch.setattr(bridge, "chat", chat)
    response = bridge.respond("重新运行聚类，把分辨率改为0.8")
    assert seen == ["重新运行聚类，把分辨率改为0.8"]
    assert response.action.plan[0].params == {"leiden_resolution": .8}
    offline = LLMBridge(provider="offline").respond(seen[0])
    assert offline.action is None
    assert "no analysis was run" in offline.reply


def test_subcluster_command_never_runs_whole_dataset_clustering():
    assert local_assist("Run subcluster analysis").action.plan[0].module_id == "s12_subcluster"


def test_backed_assessment_rerun_preserves_saved_representations(tmp_path, mini_adata):
    from scatelier.engine.storage import BackedExpression
    source = tmp_path / "source.h5ad"
    mini_adata.obsm["X_pca"] = mini_adata.X[:, :4].copy()
    mini_adata.write_h5ad(source)
    data = BackedExpression(source)
    try:
        context = AnalysisContext(adata=data, completed_steps={"s01_load", "s07_assess"},
            params={"s07_assess": {"before_rep": "X_pca", "after_rep": "X_pca_harmony", "label_key": "reviewed", "batch_key": "patient_id"}})
        validation = validate_agent_plan(AgentAction("execute_plan", plan=[AgentPlanStep("s07_assess")]), context)
        assert validation.ok, validation.errors
        assert len(validation.action.plan) == 1
        assert validation.action.plan[0].params == context.params["s07_assess"]
        from scatelier.engine.llm_bridge import LLMBridge
        bridge = LLMBridge()
        bridge.load_context(context)
        assert "X_pca" in bridge.ctx.available_embeddings
        assert "X_pca" not in data.obsm
    finally:
        data.close()


def test_assistant_discards_other_project_and_branch_conversation(mini_adata):
    from scatelier.engine.llm_bridge import ConversationTurn, LLMBridge
    from scatelier.engine.base import StepResult

    bridge = LLMBridge()
    first = AnalysisContext(project_dir="/example/one", adata=mini_adata)
    first.record_step_result("s08_clustering", StepResult.ok(messages=["Old clusters"]))
    bridge.load_context(first)
    bridge.update_context("s08_clustering", "Old clusters")
    bridge.ctx.messages.append(ConversationTurn("assistant", "Old project interpretation"))
    bridge.load_context(first)
    assert bridge.ctx.last_result == "Old clusters"
    assert bridge.ctx.messages
    first.invalidate_downstream("s02_qc")
    bridge.load_context(first)
    assert not bridge.ctx.last_result and not bridge.ctx.current_step
    second = AnalysisContext(project_dir="/example/two", adata=mini_adata)
    bridge.load_context(second)
    assert not bridge.ctx.messages
    bridge.ctx.messages.append(ConversationTurn("user", "Second project"))
    second.active_branch = "alternative"
    bridge.load_context(second)
    assert not bridge.ctx.messages


def test_live_model_manual_includes_advanced_parameters_and_all_supported_choices():
    from scatelier.engine.agent import build_agent_system_prompt
    load_builtin_modules()
    manual = build_agent_system_prompt()
    for module_id in ("s07_assess", "s08_clustering", "s13_deg"):
        for key in get_module(module_id).parameters():
            assert f"{key}:" in manual


def test_redacted_saved_credential_is_not_reused_and_confirmation_hides_secrets(mini_adata):
    from scatelier.engine.agent import format_plan_for_confirmation
    context = AnalysisContext(adata=mini_adata, params={"s20_llm": {"api_key": "[redacted]", "provider": "offline"}})
    action = AgentAction("execute_plan", plan=[AgentPlanStep("s20_llm")])
    validation = validate_agent_plan(action, context)
    assert validation.ok, validation.errors
    assert "api_key" not in validation.action.plan[0].params
    validation.action.plan[0].params["api_key"] = "private-placeholder"
    assert "private-placeholder" not in format_plan_for_confirmation(validation)


def test_network_destinations_cannot_be_selected_by_agent(mini_adata):
    context = AnalysisContext(adata=mini_adata)
    for settings in [{"provider": "openai"}, {"base_url": "https://example.invalid"}, {"api_key": "dummy"}]:
        action = AgentAction("execute_plan", plan=[AgentPlanStep("s20_llm", settings)])
        assert not validate_agent_plan(action, context).ok


def test_provider_credentials_are_scoped_and_custom_routes_require_explicit_keys(monkeypatch):
    from scatelier.engine.modules import s20_llm
    from scatelier.engine.llm_bridge import LLMBridge

    calls = []
    monkeypatch.setattr(s20_llm, "_call_openai", lambda *args: calls.append(args) or "ok")
    monkeypatch.setenv("OPENAI_API_KEY", "fixture-one")
    monkeypatch.delenv("DEEPSEEK_API_KEY", raising=False)
    with pytest.raises(RuntimeError):
        s20_llm._call_llm("question", provider="deepseek")
    with pytest.raises(RuntimeError):
        LLMBridge(provider="openai", base_url="https://example.invalid").chat("question")
    with pytest.raises(ValueError):
        s20_llm._call_llm("question", provider="openai", api_key="fixture", base_url="http://example.invalid")
    with pytest.raises(ValueError):
        s20_llm._call_llm("question", provider="unknown")
    assert not calls
    monkeypatch.setenv("DEEPSEEK_API_KEY", "fixture-two")
    bridge = LLMBridge(provider="deepseek")
    bridge.ctx.step_results["s01_load"] = "input: /private/fixture.h5ad"
    bridge.chat("question")
    assert calls[0][3] == "fixture-two"
    assert "fixture.h5ad" not in calls[0][0]
