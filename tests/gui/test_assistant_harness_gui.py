"""Exercise settings, provider worker, local review and plan confirmation via Qt."""

import json

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules import s20_llm
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


@pytest.fixture
def window(monkeypatch, tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "en")
    monkeypatch.setattr("scatelier.gui.pages.save_config", lambda config: None)
    w = MainWindow()
    w.resize(1000, 690)
    ctx = AnalysisContext(adata=mini_adata, project_dir=str(tmp_path), project_name="secret-study")
    ctx.mark_complete("s01_load", {"metrics": {"n_cells": 100, "n_genes": 50}})
    w._set_context(ctx, "Test")
    w.show()
    home = w._pages["home"]
    home._settings_toggle.setChecked(True)
    home._llm_provider.setCurrentText("offline")
    app.processEvents()
    yield w
    wait_for_reply(w)
    w.close()
    w.deleteLater()
    app.processEvents()


def wait_for_reply(window):
    for _ in range(500):
        QApplication.processEvents()
        if window._llm_thread is None:
            return
        QTest.qWait(10)
    pytest.fail("Assistant did not release its worker")


def send(window, message):
    field = window._llm_panel._input
    field.setText(message)
    QTest.keyClick(field, Qt.Key_Return)
    wait_for_reply(window)


@pytest.mark.parametrize("language,notice", [("en", "Experimental"), ("zh", "实验性功能")])
def test_experimental_status_survives_transcript_reset(monkeypatch, language, notice):
    from scatelier.gui.widgets.llm_panel import LLMPanel

    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", language)
    panel = LLMPanel()
    panel.setFixedWidth(300)
    panel.show()
    panel.clear_conversation()
    app.processEvents()
    title, = [label for label in panel.findChildren(QLabel) if notice in label.text()]
    assert title.isVisible() and title.width() >= title.minimumSizeHint().width()
    assert panel._explain_btn.geometry().right() < panel._close_btn.x()
    panel.close()
    panel.deleteLater()


def test_model_setup_question_confirm_and_reset(window, monkeypatch):
    home = window._pages["home"]
    assert not home._model_settings.isVisible()
    home._llm_provider.setCurrentText("openai")
    home._model_name.setText("account-model")
    home._api_key.setText("test-placeholder")
    calls = []
    def answer(**kwargs):
        calls.append(kwargs)
        if len(calls) == 1:
            return '{"action":"skill","skill":"project_status","arguments":{}}'
        if len(calls) == 2:
            return "Compare donors separately."
        return '{"action":"execute_plan","plan":[{"module":"s02_qc","params":{"min_nfeature":180}}]}'
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    home._test_model.click()
    wait_for_reply(window)
    assert "verified" in home._connection_status.text()
    assert "secret-study" not in calls[0]["prompt"] and "recorded_project" not in calls[0]["prompt"]
    assert calls[0]["model"] == "account-model"
    window._assistant_btn.click()
    send(window, "Why might clustering differ between donors?")
    assert "Compare donors separately" in window._llm_panel._chat_display.toPlainText()
    assert "OpenAI" in window._llm_panel._chat_display.toPlainText()
    assert json.loads(calls[1]["prompt"])["recorded_project"]["cells"] == 100
    assert "secret-study" not in calls[1]["prompt"]
    previews = []
    monkeypatch.setattr(QMessageBox, "question", lambda parent, title, text, *args: previews.append(text) or QMessageBox.No)
    monkeypatch.setattr(window, "_run_agent_plan", lambda steps: pytest.fail("Cancelled plan ran"))
    send(window, "Run QC with a minimum of 180 genes")
    assert len(previews) == 1 and "min_nfeature=180" in previews[0]
    assert window._llm_panel._input.isEnabled()
    assert not window.context.is_complete("s02_qc")
    home._llm_provider.setCurrentText("ollama")
    assert home._api_key.isHidden() and not home._api_key.text() and not home._model_name.text()
    assert home._connection_status.isHidden() and not window._llm_panel._chat_display.toPlainText()


def test_pasted_credentials_do_not_enter_transcript_or_outgoing_queue(window, monkeypatch):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("deepseek")
    home._api_key.setText("test-placeholder")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("Credential sent"))
    window._assistant_btn.click()
    token = "sk-" + "x" * 30
    sent = []
    window._llm_panel.message_sent.connect(sent.append)
    send(window, "问模型：" + token)
    transcript = window._llm_panel._chat_display.toPlainText()
    assert not sent and not window._llm_panel._input.text()
    assert token not in transcript and "Nothing was sent" in transcript


def test_overview_is_local_and_does_not_repeat_on_reopening(window, monkeypatch):
    def unexpected(**kwargs):
        pytest.fail("Local evidence sent to a provider")
    monkeypatch.setattr(s20_llm, "_call_llm", unexpected)
    window._pages["home"]._llm_provider.setCurrentText("deepseek")
    ctx = window.context
    ctx.mark_complete("s08_clustering", {"metrics": {"n_clusters": 5}})
    ctx.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 3, "unassigned_cells": 2}})
    window._assistant_btn.click()
    panel = window._llm_panel
    assert "5 clusters" in panel._chat_display.toPlainText()
    window._assistant_btn.click()
    window._assistant_btn.click()
    assert panel._chat_display.toPlainText().count("5 clusters") == 1
    send(window, "综合解读")
    assert panel._chat_display.toPlainText().count("5 clusters") == 2
    assert window._llm_thread is None


def test_old_response_cannot_act_on_new_revision(window, monkeypatch):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("openai")
    home._api_key.setText("test-placeholder")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: "Old response")
    window._on_llm_message("Give me a careful interpretation")
    window.context.revision = "new"
    wait_for_reply(window)
    text = window._llm_panel._chat_display.toPlainText()
    assert "Old response" not in text and "Project changed" in text


def test_model_overstatement_gets_separate_local_note(window, monkeypatch):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("deepseek")
    home._api_key.setText("test-placeholder")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: "Correction will remove the signal.")
    window._assistant_btn.click()
    send(window, "/ask How does batch confounding affect analysis?")
    text = window._llm_panel._chat_display.toPlainText()
    assert "Correction will remove the signal." in text
    assert "Local interpretation" in text and "does not guarantee signal loss" in text
    assert window._llm_panel._input.isEnabled()


def test_local_counts_precede_explanation_and_hide_fabricated_figures(window, monkeypatch):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("deepseek")
    home._api_key.setText("test-placeholder")
    replies = iter(["Review the overlap [E2].", "995 cells [E1]."])
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: next(replies))
    window._assistant_btn.click()
    for _ in range(2):
        send(window, "/ask Counts: total=100,A=30,B=20,both=7; how many?")
    text = window._llm_panel._chat_display.toPlainText()
    assert text.index("43/100") < text.index("Review the overlap")
    assert "995 cells" not in text and "withheld" in text


def test_chinese_evidence_stays_local(window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("local"))
    window.context.mark_complete("s02_qc", {"metrics": {"n_flagged": 8, "n_cells_before": 100}})
    window._assistant_btn.click()
    send(window, "质控标记比例是多少？")
    text = window._llm_panel._chat_display.toPlainText()
    assert "8/100" in text and "预览未删除" in text


def test_natural_question_uses_recorded_counts_and_cannot_run_a_plan(window, monkeypatch):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("deepseek")
    home._api_key.setText("test-placeholder")
    window.context.mark_complete("s04_filter", {"metrics": {"n_before": 107, "n_after": 100}})
    calls = []
    def answer(**kw):
        calls.append(kw)
        return json.dumps({"evidence": ["retention"], "interpretation": "Compare losses by sample."})
    monkeypatch.setattr(s20_llm, "_call_llm", answer)
    monkeypatch.setattr(window, "_run_agent_plan", lambda *a: pytest.fail("Read-only question executed"))
    window._assistant_btn.click()
    send(window, "Where did my cells go?")
    text = window._llm_panel._chat_display.toPlainText()
    assert text.index("100/107") < text.index("Compare losses by sample.")
    assert len(calls) == 1 and "107" not in str(calls) and "secret-study" not in str(calls)
    assert not window._llm_bridge.ctx.messages


def test_open_claim_precedes_generic_interpretation_and_never_runs(window, monkeypatch):
    window.context.mark_complete("s10_annotation", {"artifacts": {
        "composition": {"T": 90, "Unknown": 10}, "unassigned_cells": 10, "n_cell_types": 1}})
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: pytest.fail("Local only"))
    monkeypatch.setattr(window, "_run_agent_plan", lambda *a: pytest.fail("Unexpected plan"))
    window._assistant_btn.click()
    send(window, "Explain my results: can marker expression validate these cell types?")
    text = window._llm_panel._chat_display.toPlainText()
    assert "10/100" in text and "circular" in text and "Genotypes identify donors" in text


def test_bad_probe_and_missing_key_are_recoverable(window, monkeypatch):
    home = window._pages["home"]
    monkeypatch.delenv("DEEPSEEK_API_KEY", raising=False)
    home._llm_provider.setCurrentText("deepseek")
    home._test_model.click()
    assert "API key" in home._connection_status.text()
    home._api_key.setText("test-placeholder")
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: "Hello")
    home._test_model.click()
    wait_for_reply(window)
    assert "did not pass" in home._connection_status.text()
    assert home._test_model.isEnabled() and home._api_key.isEnabled()


def test_confirmed_model_plan_runs_real_qc_and_saves_it(window, monkeypatch, tmp_path):
    home = window._pages["home"]
    home._llm_provider.setCurrentText("openai")
    home._api_key.setText("test-placeholder")
    window.context.output_dir = str(tmp_path / "outputs")
    params = {"qc_method": "manual", "min_nfeature": 5, "min_ncount": 10}
    plan = {"action": "execute_plan", "plan": [{"module": "s02_qc", "params": params}]}
    monkeypatch.setattr(s20_llm, "_call_llm", lambda **kw: json.dumps(plan))
    errors = []
    monkeypatch.setattr(QMessageBox, "critical", lambda parent, title, text: errors.append(text))
    previews = []
    monkeypatch.setattr(QMessageBox, "question", lambda parent, title, text, *args: previews.append(text) or QMessageBox.Yes)
    window._assistant_btn.click()
    send(window, "Run QC with a fixed minimum of 5 genes and 10 counts")
    assert len(previews) == 1 and "min_nfeature=5" in previews[0]
    worker = window._agent_plan_worker
    for _ in range(1800):
        QApplication.processEvents()
        if worker.wait(50):
            break
    assert worker.isFinished()
    QApplication.processEvents()
    assert not errors
    assert "qc_pass" in window.context.adata.obs
    saved = AnalysisContext.load_project_file(str(tmp_path))
    assert saved.is_complete("s02_qc") and saved.params["s02_qc"] == params
