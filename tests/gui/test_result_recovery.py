"""Results restore only when opened, and stopping never discards a completed operation."""

from types import SimpleNamespace
import time

from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow
from scatelier.gui.workers import PipelineWorker


def test_results_restore_lazily_and_clear_when_switching_projects(tmp_path, mini_adata, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path / "one"), adata=mini_adata)
    context.record_step_result("s13_deg", StepResult.ok(artifacts={"figures": ["volcano.pdf"]}, messages=["Stored result"]))
    page = window._pages["s13_deg"]
    calls = []
    monkeypatch.setattr(page._workspace, "_preview_first_figure", lambda paths: calls.append(paths) or False)
    window._set_context(context, "Open")
    assert not calls
    window._navigate_to_page("s13_deg")
    assert len(calls) == 1
    assert "Stored result" in page._workspace.result_summary.toPlainText()
    window._navigate_to_page("home")
    window._navigate_to_page("s13_deg")
    assert len(calls) == 1
    window._set_context(AnalysisContext(project_dir=str(tmp_path / "two"), adata=mini_adata), "Open")
    assert not page._workspace.result_summary.toPlainText()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_stopping_before_save_rolls_back_even_without_progress(tmp_path, mini_adata):
    class Operation(BaseModule):
        module_id = "operation"

        def parameters(self):
            return {}

        def run(self, adata, **kwargs):
            adata.obs["unfinished"] = True
            worker.request_stop()
            return StepResult.ok(adata=adata)

    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    worker = PipelineWorker(Operation(), context, {})
    events = []
    worker.step_finished.connect(lambda result: events.append("finished"))
    worker.step_cancelled.connect(lambda message: events.append("cancelled"))
    worker.run()
    assert events == ["cancelled"]
    restored = AnalysisContext.load_project_file(str(tmp_path))
    for state in (context, restored):
        assert not state.is_complete("operation")
        assert "unfinished" not in state.adata.obs
        assert not state.latest_attempt("operation")


def test_stop_during_atomic_save_reports_only_completion(tmp_path, mini_adata):
    class Operation(BaseModule):
        module_id = "operation"

        def parameters(self):
            return {}

        def run(self, adata, **kwargs):
            return StepResult.ok(adata=adata)

    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    worker = PipelineWorker(Operation(), context, {})
    worker.progress_updated.connect(lambda *_: worker.request_stop())
    worker.run()
    assert worker.saving and not worker.cancelled
    assert AnalysisContext.load_project_file(str(tmp_path)).is_complete("operation")


def test_window_waits_for_work_to_finish_instead_of_destroying_running_threads():
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    worker = SimpleNamespace(running=True, stop_requested=False)
    worker.isRunning = lambda: worker.running
    worker.request_stop = lambda: setattr(worker, "stop_requested", True)
    window._worker = worker
    window.show()
    app.processEvents()
    assert not window.close()
    assert worker.stop_requested
    worker.running = False
    deadline = time.monotonic() + 3
    while window.isVisible() and time.monotonic() < deadline:
        QTest.qWait(20)
    assert not window.isVisible()
    window.deleteLater()
    app.processEvents()


def test_stopped_agent_plan_is_not_presented_as_completed(monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window._agent_plan_worker = SimpleNamespace(plan_stopped=True, isRunning=lambda: False)
    states = []
    monkeypatch.setattr(window._progress_panel, "set_cancelled", lambda message: states.append("stopped"))
    monkeypatch.setattr(window._progress_panel, "set_complete", lambda message: states.append("complete"))
    window._on_agent_plan_finished("Stopped after saving the completed operation")
    assert states == ["stopped"]
    window.close()
    window.deleteLater()
    app.processEvents()


def test_result_preview_retains_space_and_exports_original_pdf(tmp_path):
    from matplotlib.figure import Figure

    app = QApplication.instance() or QApplication([])
    figure = Figure(figsize=(8, 5))
    figure.subplots().plot([0, 1], [0, 1])
    source = tmp_path / "result.pdf"
    figure.savefig(source)
    window = MainWindow()
    window.resize(1200, 800)
    window.show()
    window._navigate_to_page("s13_deg")
    page = window._pages["s13_deg"]
    page.set_results(StepResult.ok(artifacts={"figures": [str(source)]}))
    app.processEvents()
    assert page._fig_viewer._canvas.height() >= 180
    assert window._forms.currentWidget() is page._param_editor
    assert page._param_editor.height() > 300
    assert page._fig_viewer.mapToGlobal(page._fig_viewer.rect().topRight()).x() < page._param_editor.mapToGlobal(
        page._param_editor.rect().topLeft()).x()
    assert page._fig_viewer._open_btn.isEnabled()
    target = tmp_path / "exported.pdf"
    page._fig_viewer._export(target, ".pdf")
    assert target.read_bytes() == source.read_bytes()
    page._fig_viewer._export(source, ".pdf")
    page._workspace.clear_results()
    assert not page._fig_viewer._open_btn.isEnabled()
    assert page._param_editor.maximumHeight() > 10000
    window.close()
    window.deleteLater()
    app.processEvents()


def test_replacing_figure_preserves_canvas_dimensions():
    import numpy as np
    from matplotlib.figure import Figure
    from scatelier.gui.widgets.figure_viewer import FigureViewer

    app = QApplication.instance() or QApplication([])
    viewer = FigureViewer()
    viewer.resize(850, 330)
    viewer.show()
    app.processEvents()
    replacement = Figure(figsize=(8, 6))
    replacement.subplots().plot([0, 1], [1, 0])
    viewer.set_figure(replacement)
    canvas = viewer._canvas
    np.testing.assert_allclose(replacement.bbox.size,
                               np.asarray([canvas.width(), canvas.height()]) * canvas.device_pixel_ratio, atol=1)
    viewer.close()
    viewer.deleteLater()
    app.processEvents()


def test_project_conflict_does_not_flash_back_to_completed(tmp_path, mini_adata, monkeypatch):
    from PySide6.QtCore import QEventLoop, QTimer, Qt
    from PySide6.QtWidgets import QMessageBox
    from scatelier.engine.registry import get_module
    from scatelier.engine.shared.i18n import t

    app = QApplication.instance() or QApplication([])
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"))
    mini_adata.obs["leiden"] = ["0"] * 50 + ["1"] * 50
    context.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    context.record_step_result("s08_clustering", StepResult.ok(data_changed=False))
    context.record_step_result("s09_markers", StepResult.ok(data_changed=False, messages=["Previous valid markers"]))
    context.save_project_file()
    stale = AnalysisContext.load_project_file(str(tmp_path))
    context.save_project_file()
    manifest = (tmp_path / "project.scatelier").read_bytes()
    errors = []
    monkeypatch.setattr(QMessageBox, "critical", lambda parent, title, text: errors.append(text))
    monkeypatch.setattr(get_module("s09_markers"), "run", lambda **kwargs: (_ for _ in ()).throw(AssertionError("Stale operation started")))
    window = MainWindow()
    window._set_context(stale, "Open")
    window.show()
    window._navigate_to_page("s09_markers")
    app.processEvents()
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    loop = QEventLoop()
    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(loop.quit)
    worker = window._worker
    assert worker is not None
    worker.finished.connect(loop.quit)
    if worker.isRunning():
        timer.start(10000)
        loop.exec()
    timer.stop()
    app.processEvents()
    assert window._worker is None
    assert errors and "Stale operation started" not in errors[0]
    assert window._progress_panel._status_label.text() == t("Failed")
    assert stale.step_status("s09_markers") == "success"
    assert (tmp_path / "project.scatelier").read_bytes() == manifest
    window.close()
    window.deleteLater()
    app.processEvents()


def test_rerun_clears_annotation_preview_and_disables_obsolete_browser(tmp_path, mini_adata):
    import numpy as np

    app = QApplication.instance() or QApplication([])
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    mini_adata.obs["leiden"] = ["0"] * mini_adata.n_obs
    mini_adata.obsm["X_umap"] = np.ones((mini_adata.n_obs, 2))
    context.record_step_result("s10_annotation", StepResult.ok(messages=["Old annotation result"]))
    window = MainWindow()
    window._set_context(context, "Open")
    window.show()
    window._navigate_to_page("s10_annotation")
    app.processEvents()
    page = window._pages["s10_annotation"]
    assert "Old annotation result" in page._workspace.result_summary.toPlainText()
    assert page._cell_explorer_btn.isEnabled()
    window._navigate_to_page("s05_normalize")
    context.commit_result("s05_normalize", StepResult.ok(adata=mini_adata), persist=False)
    window._navigate_to_page("s10_annotation")
    app.processEvents()
    assert not page._workspace.result_summary.toPlainText()
    assert not page._cell_explorer_btn.isEnabled()
    assert "Complete" not in window._progress_panel._status_label.text()
    window.close()
    window.deleteLater()
    app.processEvents()
