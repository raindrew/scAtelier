"""Minimal enrichment settings and explicit failure versus statistical null."""

from pathlib import Path
import time
from types import SimpleNamespace

import gseapy
import numpy as np
import pandas as pd
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QLineEdit

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.comparison_state import publish_comparison
from scatelier.gui.main_window import MainWindow


def test_enrichment_has_a_file_picker_and_collapsed_advanced_settings():
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    page = window._pages["s14_gsea"]
    editor = page._param_editor
    assert isinstance(editor._widgets["gmt_path"], QLineEdit)
    assert editor._widgets["gmt_path"].actions()
    assert editor._defs["ranking_metric"].advanced
    assert not editor._advanced_toggle.isChecked()
    assert page._scroll_area is not None
    window.close()
    window.deleteLater()
    app.processEvents()


def test_native_run_persists_a_computed_null_without_a_fake_failure(tmp_path, mini_adata, monkeypatch):
    app = QApplication.instance() or QApplication([])
    output = tmp_path / "outputs"
    (output / "13-deg").mkdir(parents=True)
    path = output / "13-deg/deg_current.csv"
    genes = ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "ACTB", "GAPDH"]
    pd.DataFrame({"gene": genes, "stat": np.arange(8)}).to_csv(path, index=False)
    artifacts = publish_comparison(output, [path])
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(output), adata=mini_adata)
    context.commit_result("s13_deg", StepResult.ok(adata=mini_adata, artifacts={**artifacts, "tables": [str(path)]}))
    monkeypatch.setattr(gseapy, "prerank", lambda **options: SimpleNamespace(res2d=pd.DataFrame({"Term": ["Interferon"], "NES": [1.], "FDR q-val": [.9]})))
    window = MainWindow()
    window._set_context(context, "Test")
    window.show()
    window._navigate_to_page("s14_gsea")
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    deadline = time.monotonic() + 30
    while window._worker is not None and time.monotonic() < deadline:
        app.processEvents()
        QTest.qWait(10)
    assert window._worker is None and context.is_complete("s14_gsea")
    assert context.step_results["s14_gsea"]["metrics"]["passing_terms"] == 0
    assert Path(context.step_results["s14_gsea"]["artifacts"]["provenance_json"]).exists()
    assert not window._pages["s14_gsea"]._fig_viewer.isVisible()
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.is_complete("s14_gsea")
    window.close()
    window.deleteLater()
    app.processEvents()
