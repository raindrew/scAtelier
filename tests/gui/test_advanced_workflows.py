"""Advanced analysis remains an explicit, low-noise native workflow."""

from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
from PySide6.QtWidgets import QApplication

from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow
from scatelier.gui.pages.cell_explorer import CellExplorer


def test_design_choices_use_metadata_and_preserve_user_selection():
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    data = anndata.AnnData(np.ones((4, 2)), obs=pd.DataFrame({
        "patient_id": ["p1", "p1", "p2", "p2"], "tissue_region": ["core", "peri"] * 2,
        "lineage_final": ["Fibroblast"] * 4,
    }, index=[f"c{i}" for i in range(4)]))
    window._context = SimpleNamespace(adata=data)
    page = window._pages["s13_deg"]
    page.refresh_data()
    editor = page._param_editor
    assert editor.get_values()["replicate_col"] == ""
    replicate = editor._widgets["replicate_col"]
    replicate.setCurrentIndex(replicate.findData("patient_id"))
    group = editor._widgets["group_1"]
    group.setCurrentIndex(group.findData("core"))
    page.refresh_data()
    assert editor.get_values()["replicate_col"] == "patient_id"
    assert editor.get_values()["group_1"] == "core"
    assert "core: 2" in page._design_status.text()
    other = editor._widgets["group_2"]
    other.setCurrentIndex(other.findData("peri"))
    assert "paired" in page._design_status.text() or "配对" in page._design_status.text()
    editor._widgets["paired_design"].setChecked(True)
    assert "paired" not in page._design_status.text() and "配对" not in page._design_status.text()
    assert "s02_ambient" not in window._pages
    assert window._pages["s02_qc"]._ambient_editor.get_values()["contamination"] == 0
    window.close()
    window.deleteLater()
    app.processEvents()


def test_application_owns_style_after_window_destruction():
    from PySide6.QtCore import QCoreApplication, QEvent
    from shiboken6 import isValid

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    style = app.style()
    # An application stylesheet adds Qt's proxy style around the base style.
    # The lifetime check below guards ownership, not the proxy's object name.
    assert style is app.style()
    window.close()
    window.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    assert isValid(style)
    assert app.style() is style


def test_sample_table_and_read_mode_choices_keep_identifiers_in_chinese(monkeypatch):
    from scatelier.gui.pages import SetupPage

    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "zh")
    page = SetupPage()
    page._data_type.setCurrentIndex(3)
    page._load_mode.setCurrentIndex(2)
    assert page._data_type.currentText() == "多样本表格 (.csv)"
    assert page._data_type.currentData() == "Sample table (.csv)"
    assert page._load_mode.currentData() == "backed"
    page.deleteLater()
    app.processEvents()


def test_late_gene_result_from_another_project_is_ignored():
    app = QApplication.instance() or QApplication([])
    page = CellExplorer()
    page._adata = object()
    page._current_gene = "COL1A1"
    page._on_gene_ready(object(), "COL1A1", np.ones(3))
    assert page._expression is None
    page.deleteLater()
    app.processEvents()


def test_reopened_design_parameters_restore_and_do_not_leak_to_another_project(tmp_path):
    from scatelier.engine.context import AnalysisContext

    app = QApplication.instance() or QApplication([])
    data = anndata.AnnData(np.ones((4, 2)), obs=pd.DataFrame({
        "patient": ["p1", "p1", "p2", "p2"], "condition": ["A", "B"] * 2,
        "cell_type": ["T"] * 4,
    }, index=[f"c{i}" for i in range(4)]))
    saved = {"replicate_col": "patient", "group_col": "condition", "group_1": "A", "group_2": "B",
             "celltype_1": "T", "paired_design": True, "padj_cutoff": 0.001}
    window = MainWindow()
    context = AnalysisContext(project_dir=str(tmp_path / "one"), adata=data, params={"s13_deg": saved})
    window._set_context(context, "Restored")
    values = window._pages["s13_deg"].get_params()
    assert all(values[key] == value for key, value in saved.items())
    window._set_context(AnalysisContext(project_dir=str(tmp_path / "two"), adata=data.copy()), "New")
    values = window._pages["s13_deg"].get_params()
    assert values["replicate_col"] == ""
    assert not values["paired_design"]
    assert values["padj_cutoff"] == 0.05
    window.close()
    window.deleteLater()
    app.processEvents()


def test_composition_and_program_methods_show_only_relevant_fields(monkeypatch):
    from scatelier.gui.pages import DEGPage, ModuleScorePage

    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "zh")
    composition = DEGPage()
    editor = composition._param_editor
    combo = editor._widgets["test_method"]
    combo.setCurrentIndex(combo.findData("cell_proportions"))
    assert combo.currentText() == "细胞比例比较"
    assert "celltype_1" in editor._hidden_keys
    assert "comparison_mode" in editor._hidden_keys
    assert "permutation_resamples" not in editor._hidden_keys
    combo.setCurrentIndex(combo.findData("pseudobulk"))
    assert "celltype_1" not in editor._hidden_keys
    assert "permutation_resamples" in editor._hidden_keys
    scores = ModuleScorePage()
    editor = scores._param_editor
    combo = editor._widgets["score_method"]
    combo.setCurrentIndex(combo.findData("aucell"))
    assert scores.get_params()["score_method"] == "aucell"
    assert "n_bins" in editor._hidden_keys
    assert "aucell_top_fraction" not in editor._hidden_keys
    assert "GMT" in editor._widgets["gene_sets_gmt"].toolTip()
    composition.deleteLater()
    scores.deleteLater()
    app.processEvents()


def test_restored_new_methods_keep_conditional_fields_correct(tmp_path):
    from scatelier.engine.context import AnalysisContext

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    data = anndata.AnnData(np.ones((4, 2)))
    context = AnalysisContext(project_dir=str(tmp_path), adata=data, params={
        "s11_modules": {"score_method": "aucell"},
        "s13_deg": {"test_method": "cell_proportions"},
    })
    window._set_context(context, "Restored")
    assert "celltype_1" in window._pages["s13_deg"]._param_editor._hidden_keys
    assert "n_bins" in window._pages["s11_modules"]._param_editor._hidden_keys
    window.close()
    window.deleteLater()
    app.processEvents()
