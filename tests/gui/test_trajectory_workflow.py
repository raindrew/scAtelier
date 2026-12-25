"""Actual label choices, no implicit root and distinct DPT/PAGA settings."""

import time

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow
from scatelier.gui.widgets.controls import NoWheelComboBox


@pytest.fixture
def trajectory_window(mini_adata, tmp_path):
    app = QApplication.instance() or QApplication([])
    data = mini_adata
    data.obs["cell_type"] = ["A"] * 60 + ["B"] * 40
    data.obs["custom_annotation"] = ["Lineage"] * 100
    data.obs["leiden"] = [str(i // 20) for i in range(100)]
    data.obsm["X_pca"] = np.random.default_rng(2).normal(size=(100, 5))
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data,
        params={"s16_trajectory": {"n_genes_trend": 0}})
    context.save_project_file()
    window = MainWindow()
    window._set_context(context, "Test")
    window.show()
    window._navigate_to_page("s16_trajectory")
    yield window, context, window._pages["s16_trajectory"]
    window.close()
    window.deleteLater()
    app.processEvents()


def choose(page, key, value):
    widget = page._param_editor._widgets[key]
    assert widget.findData(value) >= 0
    widget.setCurrentIndex(widget.findData(value))


def test_minimal_choices_never_guess_a_root_and_accept_imported_label_columns(trajectory_window):
    _window, _context, page = trajectory_window
    editor = page._param_editor
    assert all(isinstance(editor._widgets[key], NoWheelComboBox) for key in ("annotation_col", "cell_type_subset", "root_celltype"))
    assert page.get_params()["root_celltype"] == ""
    assert not editor._advanced_toggle.isChecked()
    choose(page, "annotation_col", "custom_annotation")
    choose(page, "cell_type_subset", "Lineage")
    assert editor._widgets["root_celltype"].findData("Lineage") >= 0


def test_method_switch_hides_irrelevant_controls(trajectory_window):
    _window, _context, page = trajectory_window
    choose(page, "method", "PAGA")
    assert "root_celltype" in page._param_editor._hidden_keys
    assert "n_genes_trend" in page._param_editor._hidden_keys
    assert "paga_groups" not in page._param_editor._hidden_keys
    choose(page, "method", "DPT")
    assert "paga_groups" in page._param_editor._hidden_keys
    assert "root_celltype" not in page._param_editor._hidden_keys


def test_population_change_clears_an_unavailable_root(trajectory_window):
    _window, _context, page = trajectory_window
    choose(page, "root_celltype", "A")
    choose(page, "cell_type_subset", "B")
    assert page.get_params()["root_celltype"] == ""
    assert page._param_editor._widgets["root_celltype"].findData("A") < 0


def test_advanced_root_column_updates_groups_inside_the_selected_population(trajectory_window):
    _window, _context, page = trajectory_window
    choose(page, "cell_type_subset", "A")
    choose(page, "root_group_col", "leiden")
    selector = page._param_editor._widgets["root_celltype"]
    assert selector.findData("0") >= 0 and selector.findData("2") >= 0
    assert selector.findData("3") < 0


def test_native_run_preserves_labels_and_reopens_result(trajectory_window):
    window, context, page = trajectory_window
    app = QApplication.instance()
    before = context.adata.obs.cell_type.copy()
    choose(page, "root_celltype", "A")
    choose(page, "cell_type_subset", "A")
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    deadline = time.monotonic() + 30
    while window._worker is not None and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(.01)
    assert window._worker is None and context.is_complete("s16_trajectory")
    assert context.adata.obs.cell_type.astype(str).equals(before.astype(str))
    assert context.adata.obs.dpt_pseudotime.iloc[60:].isna().all()
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s16_trajectory")
    assert restored.params["s16_trajectory"]["root_celltype"] == "A"
    assert page._fig_viewer.isVisible()
