"""GUI navigation regressions for the main window."""

import os
import json
import subprocess
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

from scatelier.gui.main_window import MainWindow


def _app():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


def _select_page(window: MainWindow, page_key: str) -> None:
    nav = window._nav_tree
    for i in range(nav.topLevelItemCount()):
        item = nav.topLevelItem(i)
        if item.data(0, Qt.UserRole) == page_key:
            nav.setCurrentItem(item)
            QApplication.processEvents()
            return
    raise AssertionError(f"page not found: {page_key}")


def test_language_switch_cannot_restart_during_an_operation(monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    app = _app()
    window = MainWindow()
    lang = window._pages["home"]._ui_lang
    initial = lang.currentData()
    prompts = []
    def cancel_restart(dialog):
        prompts.append("restart")
        dialog.defaultButton().click()
    monkeypatch.setattr(QMessageBox, "exec", cancel_restart)
    monkeypatch.setattr(QMessageBox, "information", lambda *args: prompts.append("busy"))
    with monkeypatch.context() as busy:
        busy.setattr(window, "_active_workers", lambda include_llm=False: [object()] if include_llm else [])
        lang.setCurrentIndex(lang.findData("zh" if initial == "en" else "en"))
    assert lang.currentData() == initial
    assert prompts == ["busy"]
    lang.setCurrentIndex(lang.findData("zh" if initial == "en" else "en"))
    assert prompts == ["busy", "restart"] and lang.currentData() == initial
    window.close()
    window.deleteLater()
    app.processEvents()


def test_setup_page_is_not_treated_as_executable_analysis_step():
    app = _app()
    window = MainWindow()
    window.show()
    app.processEvents()

    _select_page(window, "setup")
    assert window._module_id_for_page_key("setup") is None
    assert not window._progress_panel.isVisible()
    assert not window._log_viewer.isVisible()

    _select_page(window, "s02_qc")
    assert window._module_id_for_page_key("s02_qc") == "s02_qc"
    assert window._progress_panel.isVisible()
    assert not window._log_viewer.isVisible()

    window.close()
    window.deleteLater()
    app.processEvents()


def test_home_starts_without_analysis_controls():
    app = _app()
    window = MainWindow()
    window.show()
    app.processEvents()

    assert window._get_current_page_key() == "home"
    assert not window._progress_panel.isVisible()
    assert not window._log_viewer.isVisible()
    home = window._pages["home"]
    assert home._scroll_area.verticalScrollBarPolicy() == Qt.ScrollBarAsNeeded
    assert home._scroll_area.horizontalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
    assert home._new_project_btn.height() >= 34
    assert home._open_project_btn.height() >= 34

    cellchat = window._pages["s17_cellchat"]._workspace
    assert cellchat.status_label.isHidden()
    assert cellchat.result_summary.isHidden()
    assert cellchat.figure_viewer.isHidden()

    window.close()
    window.deleteLater()
    app.processEvents()


def test_boolean_parameters_show_an_explicit_state():
    app = _app()
    window = MainWindow()
    page = window._pages["s17_cellchat"]

    use_r = page._workspace.param_editor._widgets["use_cellchat_r"]
    run_liana = page._workspace.param_editor._widgets["run_liana"]
    assert use_r.text() == "Off"
    assert run_liana.text() == "On"

    use_r.setChecked(True)
    assert use_r.text() == "On"
    window.close()
    window.deleteLater()
    app.processEvents()


def test_advanced_qc_controls_are_accessible_without_cluttering_basic_view():
    app = _app()
    window = MainWindow()
    window.show()
    _select_page(window, "s02_qc")
    editor = window._pages["s02_qc"]._param_editor
    mad = editor._widgets["n_mads"]
    assert not mad.isVisible()
    assert editor._advanced_toggle is not None
    editor._advanced_toggle.click()
    app.processEvents()
    assert mad.isVisible()
    mad.setValue(4.0)
    editor._advanced_toggle.click()
    assert editor.get_values()["n_mads"] == 4.0
    window.close()
    window.deleteLater()
    app.processEvents()


def test_translated_choices_keep_the_correct_engine_value(monkeypatch):
    from scatelier.engine.shared import i18n
    from scatelier.engine.modules.s02_qc import S02QC
    from scatelier.gui.widgets.param_editor import ParamEditor

    app = _app()
    monkeypatch.setattr(i18n, "_current_language", "zh")
    editor = ParamEditor("s02_qc")
    editor.set_definitions(S02QC().parameters())
    choice = editor._widgets["qc_method"]
    assert choice.currentText() == "自适应建议"
    assert editor.get_values()["qc_method"] == "adaptive"
    choice.setCurrentIndex(1)
    assert editor.get_values()["qc_method"] == "manual"
    choice.setCurrentIndex(choice.findData("adaptive_mt"))
    assert "线粒体复核" in choice.currentText()
    assert editor.get_values()["qc_method"] == "adaptive_mt"
    monkeypatch.setattr(i18n, "_current_language", "en")
    editor.set_definitions(S02QC().parameters())
    choice = editor._widgets["qc_method"]
    choice.setCurrentIndex(choice.findData("adaptive_mt"))
    assert "MT review" in choice.currentText()
    assert editor.get_values()["qc_method"] == "adaptive_mt"
    editor.deleteLater()
    app.processEvents()


def test_failed_analysis_displays_diagnostic_result(mini_adata, tmp_path):
    from scatelier.engine.base import BaseModule, StepResult
    from scatelier.engine.context import AnalysisContext
    from scatelier.gui.workers import PipelineWorker

    class FailedModel(BaseModule):
        module_id = "s03_doublets"
        name = "Failed doublet model"

        def parameters(self):
            return {}

        def run(self, **kwargs):
            result = StepResult.fail(["Threshold unresolved"])
            result.artifacts = {"tested_cells": 0, "untested_cells": 30}
            return result

    app = _app()
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path), adata=mini_adata)
    worker = PipelineWorker(FailedModel(), context, {})
    worker.step_diagnostics.connect(window._on_step_diagnostics)
    worker.run()
    app.processEvents()
    text = window._pages["s03_doublets"]._workspace.result_summary.toPlainText()
    assert "Threshold unresolved" in text
    assert "untested_cells: 30" in text
    assert context.step_status("s03_doublets") == "failed"
    window.close()
    window.deleteLater()
    app.processEvents()


def test_saved_language_is_loaded_before_navigation_is_built(tmp_path, source_env):
    config_dir = tmp_path / ".scatelier"
    config_dir.mkdir()
    (config_dir / "config.json").write_text(
        json.dumps({"language": "zh"}),
        encoding="utf-8",
    )
    output = subprocess.check_output(
        [
            sys.executable,
            "-c",
            "import os; from PySide6.QtWidgets import QLabel; "
            "from scatelier.gui.app import create_app, MainWindow; "
            "from scatelier.gui.main_window import PAGES; "
            "app=create_app(); window=MainWindow(); "
            "page=window._pages['s17_cellchat']; "
            "window._navigate_to_page('s17_cellchat'); window.show(); app.processEvents(); "
            "labels=[label.text() for label in window._forms.currentWidget().findChildren(QLabel) if label.isVisible()]; "
            "print('|'.join([PAGES[0][1], window._status_label.text(), "
            "page._workspace.param_editor._widgets['use_cellchat_r'].text(), "
            "str('细胞类型列' in labels)]), flush=True); os._exit(0)",
        ],
        env={**source_env, "HOME": str(tmp_path)},
        text=True,
    )

    assert output.strip() == "首页|就绪|关|True"


def test_unready_step_navigates_to_first_missing_dependency(monkeypatch, tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData
    from PySide6.QtWidgets import QMessageBox

    app = _app()
    window = MainWindow()
    window.show()
    app.processEvents()

    from scatelier.engine.context import AnalysisContext

    ctx = AnalysisContext(
        project_dir=str(tmp_path),
        project_name="nav",
        output_dir=str(tmp_path / "outputs"),
    )
    ctx.adata = AnnData(
        X=np.ones((6, 4), dtype=float),
        obs=pd.DataFrame(index=[f"cell_{i}" for i in range(6)]),
        var=pd.DataFrame(index=[f"gene_{i}" for i in range(4)]),
    )
    window._set_context(ctx, "Loaded test")

    monkeypatch.setattr(QMessageBox, "warning", lambda *args, **kwargs: QMessageBox.Ok)
    _select_page(window, "s05_normalize")
    window._on_run_step()
    app.processEvents()

    assert window._get_current_page_key() == "s04_filter"

    window.close()
    window.deleteLater()
    app.processEvents()


def test_pipeline_worker_cancel_before_start_does_not_run(mini_adata):
    from scatelier.engine.base import BaseModule, StepResult
    from scatelier.engine.context import AnalysisContext
    from scatelier.gui.workers import PipelineWorker

    class QuickModule(BaseModule):
        module_id = "quick"
        name = "Quick"
        dependencies = []

        def parameters(self):
            return {}

        def run(self, adata, params, output_dir, progress=None):
            return StepResult.ok(adata=adata)

    worker = PipelineWorker(QuickModule(), AnalysisContext(adata=mini_adata), {})
    cancelled = []
    completed = []
    worker.step_cancelled.connect(cancelled.append)
    worker.step_finished.connect(completed.append)
    worker.request_stop()
    worker.run()

    assert cancelled == ["Stopped before starting the operation"]
    assert completed == []


def test_pdf_result_is_resolved_inside_project_outputs(tmp_path):
    from matplotlib.figure import Figure
    from scatelier.engine.base import StepResult
    from scatelier.engine.context import AnalysisContext

    app = _app()
    window = MainWindow()
    output_dir = tmp_path / "outputs"
    figure_dir = output_dir / "16-trajectory"
    figure_dir.mkdir(parents=True)
    pdf_path = figure_dir / "PAGA.pdf"
    figure = Figure()
    figure.add_subplot(111).plot([0, 1], [0, 1])
    figure.savefig(pdf_path)

    window._set_context(
        AnalysisContext(project_dir=str(tmp_path), output_dir=str(output_dir)),
        "Loaded test",
    )
    workspace = window._pages["s16_trajectory"]._workspace
    result = StepResult.ok(artifacts={"figures": ["PAGA.pdf"]})
    resolved = workspace._figure_paths(result.artifacts)
    workspace.set_results(result)

    assert resolved == [str(pdf_path)]
    assert workspace.figure_viewer._figure.axes
    assert not workspace.figure_viewer.isHidden()
    assert not workspace.result_summary.isHidden()
    window.close()
    window.deleteLater()
    app.processEvents()
