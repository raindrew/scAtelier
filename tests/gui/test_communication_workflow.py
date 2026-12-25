"""Minimal communication controls and metadata-only result persistence."""

import time

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.gui.help_text import param_help
from scatelier.gui.main_window import MainWindow
from scatelier.gui.widgets.controls import NoWheelComboBox


@pytest.fixture
def communication_window(mini_adata, tmp_path):
    app = QApplication.instance() or QApplication([])
    data = mini_adata
    names = data.var_names.tolist()
    names[:2] = ["CXCL12", "CXCR4"]
    data.var_names = names
    data.obs["reviewed_label"] = ["Immune"] * 60 + ["Stromal"] * 40
    data.obs["alternate_label"] = ["A"] * 50 + ["B"] * 50
    data.layers["lognorm"] = np.log1p(data.X.copy())
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data,
        params={"s17_cellchat": {"celltype_col": "reviewed_label", "run_liana": False, "n_permutations": 50}})
    context.commit_result("s01_load", StepResult.ok(adata=data))
    window = MainWindow()
    window._set_context(context, "Test")
    window.show()
    window._navigate_to_page("s17_cellchat")
    yield window, context, window._pages["s17_cellchat"]
    if window._worker is not None:
        window._worker.wait(30000)
        app.processEvents()
    window.close()
    window.deleteLater()
    app.processEvents()


def choose(page, key, value):
    control = page._param_editor._widgets[key]
    assert control.findData(value) >= 0
    control.setCurrentIndex(control.findData(value))


def test_common_fields_are_click_only_and_backend_settings_are_collapsed(communication_window):
    _, _, page = communication_window
    editor = page._param_editor
    assert isinstance(editor._widgets["celltype_col"], NoWheelComboBox)
    assert isinstance(editor._widgets["focus_celltype"], NoWheelComboBox)
    assert not editor._advanced_toggle.isChecked()
    assert editor._defs["run_liana"].advanced and editor._defs["use_cellchat_r"].advanced
    assert page.get_params()["celltype_col"] == "reviewed_label"


def test_focus_choices_follow_actual_annotation_values(communication_window):
    _, _, page = communication_window
    choose(page, "focus_celltype", "Immune")
    choose(page, "celltype_col", "alternate_label")
    assert page.get_params()["focus_celltype"] == ""
    assert page._param_editor._widgets["focus_celltype"].findData("Immune") < 0
    assert page._param_editor._widgets["focus_celltype"].findData("A") >= 0


def test_communication_fdr_help_is_not_gsea_help(communication_window):
    help_text = param_help("s17_cellchat", "fdr_threshold")
    assert "BH" in help_text and "GSEA" not in help_text


def test_native_run_reopens_without_duplicate_expression_checkpoint(communication_window):
    window, context, page = communication_window
    app = QApplication.instance()
    checkpoints = dict(context.checkpoint_paths)
    before = context.adata.obs.reviewed_label.astype(str).copy()
    choose(page, "focus_celltype", "Immune")
    QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
    deadline = time.monotonic() + 30
    while window._worker is not None and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(.01)
    assert window._worker is None and context.is_complete("s17_cellchat")
    assert context.checkpoint_paths == checkpoints
    assert context.adata.obs.reviewed_label.astype(str).equals(before)
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s17_cellchat")
    assert restored.params["s17_cellchat"]["focus_celltype"] == "Immune"
    assert page._fig_viewer.isVisible()


def test_saved_block_and_seed_survive_context_restore(communication_window):
    window, context, page = communication_window
    context.params["s17_cellchat"].update(block_col="sample", random_seed=17)
    window._set_context(context, "Restore")
    assert page.get_params()["block_col"] == "sample"
    assert page.get_params()["random_seed"] == 17


def test_result_selector_switches_methods_without_rerunning_and_clears_on_project_change(communication_window, tmp_path):
    from matplotlib.figure import Figure
    window, context, page = communication_window
    paths = []
    for name in ("LR_Dotplot.png", "LIANA-Consensus_Dotplot.png"):
        path = tmp_path / name
        figure = Figure()
        figure.subplots().plot([0, 1], [0, 1])
        figure.savefig(path)
        paths.append(str(path))
    checkpoints = dict(context.checkpoint_paths)
    page.set_results(StepResult.ok(adata=context.adata, data_changed=False, artifacts={"figures": paths, "liana_done": True}))
    assert page._fig_viewer._source_path.name.startswith("LIANA")
    selector = page._figure_selector
    selector.setCurrentIndex(selector.findData(paths[0]))
    assert str(page._fig_viewer._source_path) == paths[0]
    assert window._worker is None and context.checkpoint_paths == checkpoints
    other = AnalysisContext(project_dir=context.project_dir, output_dir=context.output_dir, adata=context.adata)
    window._set_context(other, "Other")
    assert selector.count() == 0


def test_missing_selected_figure_clears_the_previous_preview(communication_window, tmp_path):
    _, _, page = communication_window
    selector = page._figure_selector
    selector.addItem("Missing", str(tmp_path / "missing.pdf"))
    selector.setCurrentIndex(0)
    assert page._fig_viewer._source_path is None
    assert not page._fig_viewer._open_btn.isEnabled()
    assert not page._workspace.status_label.isHidden()
