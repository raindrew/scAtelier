"""Population choices, compact controls and read-only result restore."""

import time
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules import s18_knk as knk
from scatelier.gui.help_text import param_help
from scatelier.gui.main_window import MainWindow
from scatelier.gui.widgets.controls import NoWheelComboBox


@pytest.fixture
def knockout_window(mini_adata, tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    data = mini_adata
    data.layers["counts"] = data.X.copy()
    data.obs["reviewed"] = ["A"] * 60 + ["AA"] * 40
    data.obs["other"] = ["B"] * 50 + ["C"] * 50
    def fake(expr, targets, out_dir, **kwargs):
        return {gene: pd.DataFrame({"Gene": expr.index, "FC": np.arange(len(expr)), "adjusted p-value": .8}) for gene in targets}
    monkeypatch.setattr(knk, "run_knk_batch", fake)
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data,
        params={"s18_knk": {"annotation_col": "reviewed", "population": "A", "ko_genes": ",".join(data.var_names[:2])}})
    context.commit_result("s01_load", StepResult.ok(adata=data))
    window = MainWindow()
    window._set_context(context, "Test")
    window.show()
    window._navigate_to_page("s18_knk")
    yield window, context, window._pages["s18_knk"]
    if window._worker is not None:
        window._worker.wait(30000)
        app.processEvents()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_compact_click_only_controls_and_population_choices(knockout_window):
    _, _, page = knockout_window
    editor = page._param_editor
    assert not editor._advanced_toggle.isChecked()
    assert {key for key, value in editor._defs.items() if not value.advanced} == {"annotation_col", "population", "ko_genes", "volcano_padj_thr"}
    assert isinstance(editor._widgets["population"], NoWheelComboBox)
    assert isinstance(editor._widgets["annotation_col"], NoWheelComboBox)
    assert page.get_params()["population"] == "A"
    control = editor._widgets["annotation_col"]
    control.setCurrentIndex(control.findData("other"))
    assert page.get_params()["population"] == ""
    assert editor._widgets["population"].findData("A") < 0
    assert editor._widgets["population"].findData("B") >= 0


def test_network_help_does_not_call_fc_expression_fold_change(knockout_window):
    text = param_help("s18_knk", "volcano_fc_thr")
    assert "Not expression" in text or "不是表达" in text


def test_native_run_two_targets_views_and_project_reopen(knockout_window):
    window, context, page = knockout_window
    app = QApplication.instance()
    before = dict(context.checkpoint_paths)
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    deadline = time.monotonic() + 30
    while window._worker is not None and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(.01)
    assert window._worker is None and context.is_complete("s18_knk"), context.step_results.get("s18_knk")
    assert context.checkpoint_paths == before
    assert context.step_results["s18_knk"]["artifacts"]["n_ko_genes"] == 2
    selector = page._figure_selector
    assert selector.count() == 3
    selector.setCurrentIndex(2)
    assert page._fig_viewer._source_path.stem == "independent_ko_overlap"
    assert context.checkpoint_paths == before and window._worker is None
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s18_knk") and restored.params["s18_knk"]["population"] == "A"
    assert Path(restored.step_results["s18_knk"]["artifacts"]["provenance_json"]).is_file()


def test_result_selector_clears_when_switching_projects(knockout_window):
    window, context, page = knockout_window
    page._figure_selector.addItem("Old", "/missing/old.png")
    other = AnalysisContext(project_dir=context.project_dir, output_dir=context.output_dir, adata=context.adata)
    window._set_context(other, "Other")
    assert page._figure_selector.count() == 0
