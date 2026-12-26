"""Approved assistant plans must obey live project state and truthful statuses."""

from types import SimpleNamespace

import pytest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.agent import AgentAction, AgentPlanStep
from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow
from scatelier.gui.workers import AgentPlanWorker


def test_worker_blocks_a_dependent_after_skipped_prerequisite(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.registry import get_module, load_builtin_modules

    app = QApplication.instance() or QApplication([])
    load_builtin_modules()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load", "s02_qc"})
    calls, errors, finished = [], [], []
    def skip(*args, **kwargs):
        calls.append("s03_doublets")
        return StepResult.skipped("Skipped by the backend")
    monkeypatch.setattr(get_module("s03_doublets"), "run", skip)
    monkeypatch.setattr(get_module("s04_filter"), "run", lambda *args, **kwargs: calls.append("s04_filter"))
    worker = AgentPlanWorker([AgentPlanStep("s03_doublets"), AgentPlanStep("s04_filter")], context)
    worker.step_error.connect(lambda mid, error: errors.append((mid, error)))
    worker.plan_finished.connect(finished.append)
    worker.run()
    assert calls == ["s03_doublets"]
    assert errors and errors[0][0] == "s04_filter"
    assert "Doublet" in errors[0][1]
    assert context.step_status("s03_doublets") == "skipped"
    assert not context.is_complete("s04_filter") and not finished
    app.processEvents()


def test_worker_exception_retains_saved_results_even_if_failure_save_fails(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.registry import get_module, load_builtin_modules

    app = QApplication.instance() or QApplication([])
    load_builtin_modules()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load", "s02_qc", "s08_clustering"})
    context.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    context.mark_complete("s02_qc", {})
    context.mark_complete("s08_clustering", {"messages": ["Previously saved clusters"]})
    context.save_project_file()
    def broken(*args, **kwargs):
        raise RuntimeError("Calculation stopped unexpectedly")
    def unwritable():
        raise OSError("Project folder is read-only")
    monkeypatch.setattr(get_module("s02_qc"), "run", broken)
    monkeypatch.setattr(context, "save_project_file", unwritable)
    worker = AgentPlanWorker([AgentPlanStep("s02_qc")], context)
    errors, logs, finished = [], [], []
    worker.step_error.connect(lambda mid, error: errors.append(error))
    worker.log_message.connect(logs.append)
    worker.plan_finished.connect(finished.append)
    worker.run()
    assert errors == ["Calculation stopped unexpectedly"]
    assert any("Project folder is read-only" in log for log in logs)
    assert context.step_status("s02_qc") == "failed"
    assert context.is_complete("s08_clustering")
    assert context.step_results["s08_clustering"]["messages"] == ["Previously saved clusters"]
    assert not finished
    app.processEvents()


def test_worker_rechecks_dependencies_before_using_old_graph(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.registry import get_module, load_builtin_modules

    app = QApplication.instance() or QApplication([])
    load_builtin_modules()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load"})
    calls, errors = [], []
    monkeypatch.setattr(get_module("s08_clustering"), "run", lambda *args, **kwargs: calls.append("unsafe run"))
    worker = AgentPlanWorker([AgentPlanStep("s08_clustering")], context)
    worker.step_error.connect(lambda mid, error: errors.append(error))
    worker.run()
    assert not calls and errors
    assert "Batch Correction" in errors[0]
    app.processEvents()


def test_assistant_does_not_carry_sensitive_state_to_another_provider_or_project(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr("scatelier.gui.pages.save_config", lambda cfg: None)
    window = MainWindow()
    home = window._pages["home"]
    home._llm_provider.setCurrentText("openai")
    home._api_key.setText("fixture-only")
    window._llm_panel.show_response("previous response")
    home._llm_provider.setCurrentText("deepseek")
    assert not home._api_key.text()
    assert not window._llm_panel._chat_display.toPlainText()
    window._llm_panel._input.setText("private draft")
    window._llm_panel.show_response("another response")
    window._set_context(AnalysisContext(), "Test")
    assert not (tmp_path / "outputs").exists() and not window.context.output_dir
    assert not window._llm_panel._input.text()
    assert "another response" not in window._llm_panel._chat_display.toPlainText()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_pubmed_request_only_sends_confirmed_plain_query(monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    sent = []
    monkeypatch.setattr("scatelier.engine.agent.run_agent_skill", lambda action, ctx: sent.append(action.arguments) or "done")
    payload = {"query": "example", "max_results": 100}
    for answer in [QMessageBox.No, QMessageBox.Yes]:
        def confirm(dialog):
            assert "example" in dialog.text()
            assert dialog.defaultButton() == dialog.button(QMessageBox.No)
            return answer
        monkeypatch.setattr(QMessageBox, "exec", confirm)
        window._handle_agent_action(AgentAction("skill", skill="search_literature", arguments=payload))
        assert sent == ([] if answer == QMessageBox.No else [{"query": "example"}])
    window.close()
    window.deleteLater()
    app.processEvents()


def test_warning_plan_is_not_displayed_as_unqualified_success(monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window._agent_plan_worker = SimpleNamespace(plan_stopped=False, plan_warnings=True, isRunning=lambda: False)
    statuses = []
    monkeypatch.setattr(window._progress_panel, "set_warning", lambda _message: statuses.append("warning"))
    monkeypatch.setattr(window._progress_panel, "set_complete", lambda _message: statuses.append("complete"))
    window._on_agent_plan_finished("Completed with warnings")
    assert statuses == ["warning"]
    window.close()
    window.deleteLater()
    app.processEvents()


def test_canceling_rerun_confirmation_never_starts_worker(tmp_path, mini_adata, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load", "s02_qc"})
    window._set_context(context, "Test")
    confirmations, executions = [], []
    def cancel(_parent, _title, preview, *args):
        confirmations.append(preview)
        return QMessageBox.No
    monkeypatch.setattr(QMessageBox, "question", cancel)
    monkeypatch.setattr(window, "_run_agent_plan", lambda steps: executions.append(steps))
    window._handle_agent_action(AgentAction("execute_plan", plan=[AgentPlanStep("s02_qc")]))
    assert confirmations and "s02_qc" in confirmations[0]
    assert not executions
    assert context.is_complete("s02_qc")
    window.close()
    window.deleteLater()
    app.processEvents()


def test_empty_worker_plan_cannot_write_implicit_output_or_report_success(tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    worker = AgentPlanWorker([], context)
    errors, finished = [], []
    worker.step_error.connect(lambda mid, error: errors.append(error))
    worker.plan_finished.connect(finished.append)
    worker.run()
    assert errors and not finished
    assert not (tmp_path / "project.scatelier").exists()
    app.processEvents()


def test_skipped_step_does_not_become_completed_in_assistant_context(tmp_path, mini_adata):
    from scatelier.engine.llm_bridge import LLMBridge

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load"})
    window._set_context(context, "Test")
    window._llm_bridge = LLMBridge()
    result = StepResult.skipped("No doublet results available")
    context.record_step_result("s03_doublets", result)
    window._on_agent_plan_step_finished("s03_doublets", result)
    assert "s03_doublets" not in window._llm_bridge.ctx.completed_steps
    window.close()
    window.deleteLater()
    app.processEvents()


def test_successful_worker_records_warning_flag_and_persists_parameters(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.registry import get_module, load_builtin_modules

    app = QApplication.instance() or QApplication([])
    load_builtin_modules()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata,
                              completed_steps={"s01_load"})
    monkeypatch.setattr(get_module("s02_qc"), "run", lambda **kwargs: StepResult.ok(adata=kwargs["adata"], warnings=["Review thresholds"]))
    worker = AgentPlanWorker([AgentPlanStep("s02_qc", {"max_mt_percent": 15.0})], context)
    finished, errors = [], []
    worker.plan_finished.connect(finished.append)
    worker.step_error.connect(lambda mid, error: errors.append(error))
    worker.run()
    assert finished and not errors and worker.plan_warnings
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.params["s02_qc"] == {"max_mt_percent": 15.0}
    assert restored.step_status("s02_qc") == "warning"
    app.processEvents()


def test_agent_result_updates_visible_parameter_values(tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata)
    window._set_context(context, "Test")
    page = window._pages["s08_clustering"]
    assert page.get_params()["leiden_resolution"] == .5
    result = StepResult.ok(messages=["Clustering rerun"])
    context.record_step_result("s08_clustering", result, params={"leiden_resolution": .8})
    window._on_agent_plan_step_finished("s08_clustering", result)
    assert page.get_params()["leiden_resolution"] == .8
    batch = window._pages["s07_batch"]
    context.record_step_result("s07_assess", result, params={"max_cells": 1200})
    window._on_agent_plan_step_finished("s07_assess", result)
    assert batch._views[1].get_params()["max_cells"] == 1200
    window.close()
    window.deleteLater()
    app.processEvents()


def test_chinese_assistant_controls_and_typing_indicator_are_translated(monkeypatch):
    from scatelier.engine.shared import i18n
    from scatelier.gui.widgets.llm_panel import LLMPanel

    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "zh")
    panel = LLMPanel()
    assert panel._send_btn.text() == "发送"
    assert panel._input.placeholderText() == "输入问题…"
    panel._show_typing()
    panel.show_response("质控用于检查数据质量。")
    assert "正在思考" not in panel._chat_display.toPlainText()
    assert not panel._typing and panel._send_btn.isEnabled()
    panel.close()
    panel.deleteLater()
    app.processEvents()


@pytest.mark.parametrize("language", ["zh", "en"])
def test_send_button_text_fits_the_actual_application_style(monkeypatch, language):
    from scatelier.engine.shared import i18n

    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", language)
    window = MainWindow()
    window._llm_panel.show()
    window.show()
    app.processEvents()
    button = window._llm_panel._send_btn
    assert button.width() >= button.fontMetrics().horizontalAdvance(button.text()) + 42
    window.close()
    window.deleteLater()
    app.processEvents()
