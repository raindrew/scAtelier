"""One batch page and one Run button for distinct correction/assessment state."""

import anndata
import numpy as np
import pandas as pd
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QWheelEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow


def context(tmp_path):
    data = anndata.AnnData(np.ones((8, 4)), obs=pd.DataFrame({
        "patient": ["A", "B"] * 4, "reviewed": ["T"] * 4 + ["B"] * 4,
    }, index=[f"cell{i}" for i in range(8)]))
    data.obsm["X_pca_batch"] = np.zeros((8, 3))
    data.obsm["X_harmony"] = np.ones((8, 3))
    return AnalysisContext(project_dir=str(tmp_path), adata=data, params={
        "s07_batch": {"batch_key": "patient", "n_pcs": 20},
        "s07_assess": {"batch_key": "patient", "label_key": "reviewed", "max_cells": 400},
    })


def test_assessment_stays_inside_batch_page_and_uses_primary_run(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window._set_context(context(tmp_path), "Open")
    assert "s07_assess" not in window._pages
    window._navigate_to_page("s07_batch")
    window.show()
    app.processEvents()
    page = window._pages["s07_batch"]
    calls = []
    monkeypatch.setattr(window, "run_module", lambda module, params: calls.append((module, params)))
    QTest.mouseClick(page._mode_tabs, Qt.LeftButton, pos=page._mode_tabs.tabRect(1).center())
    assert window._module_id_for_page_key("s07_batch") == "s07_assess"
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    assert calls[0][0] == "s07_assess"
    assert calls[0][1]["label_key"] == "reviewed"
    assert calls[0][1]["max_cells"] == 400
    page._mode_tabs.setCurrentIndex(0)
    assert page.get_params()["n_pcs"] == 20
    window.close()
    window.deleteLater()
    app.processEvents()


def test_mode_results_restore_independently_and_clear_on_project_switch(tmp_path):
    app = QApplication.instance() or QApplication([])
    saved = context(tmp_path / "one")
    saved.record_step_result("s07_batch", StepResult.ok(messages=["Correction result"]))
    saved.record_step_result("s07_assess", StepResult.ok(messages=["Read-only assessment result"]))
    window = MainWindow()
    window._set_context(saved, "Open")
    window._navigate_to_page("s07_batch")
    page = window._pages["s07_batch"]
    assert "Correction result" in page._workspace.result_summary.toPlainText()
    page._mode_tabs.setCurrentIndex(1)
    assert "Read-only assessment result" in page._workspace.result_summary.toPlainText()
    window._on_step_diagnostics("s07_assess", StepResult.fail(["Bad labels"]))
    assert "Bad labels" in page._workspace.result_summary.toPlainText()
    page._mode_tabs.setCurrentIndex(0)
    assert "Correction result" in page._workspace.result_summary.toPlainText()
    other = AnalysisContext(project_dir=str(tmp_path / "two"), adata=saved.adata.copy())
    window._set_context(other, "New")
    page._mode_tabs.setCurrentIndex(1)
    assert page.get_params()["label_key"] == ""
    assert page.get_params()["max_cells"] == 2000
    assert not page._workspace.result_summary.toPlainText()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_mode_tabs_ignore_mouse_wheel(tmp_path):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window._set_context(context(tmp_path), "Open")
    tabs = window._pages["s07_batch"]._mode_tabs
    tabs.setCurrentIndex(1)
    event = QWheelEvent(QPointF(10, 10), QPointF(10, 10), QPoint(), QPoint(0, -120),
                        Qt.NoButton, Qt.NoModifier, Qt.NoScrollPhase, False)
    app.sendEvent(tabs, event)
    assert tabs.currentIndex() == 1
    window.close()
    window.deleteLater()
    app.processEvents()


def test_rerunning_correction_clears_stale_assessment_on_reentry(tmp_path):
    app = QApplication.instance() or QApplication([])
    saved = context(tmp_path)
    saved.record_step_result("s07_assess", StepResult.ok(messages=["Old assessment"]))
    window = MainWindow()
    window._set_context(saved, "Open")
    window._navigate_to_page("s07_batch")
    page = window._pages["s07_batch"]
    page._mode_tabs.setCurrentIndex(1)
    assert "Old assessment" in page._workspace.result_summary.toPlainText()
    saved.invalidate_downstream("s07_batch")
    page._mode_tabs.setCurrentIndex(0)
    page._mode_tabs.setCurrentIndex(1)
    assert not page._workspace.result_summary.toPlainText()
    window.close()
    window.deleteLater()
    app.processEvents()
