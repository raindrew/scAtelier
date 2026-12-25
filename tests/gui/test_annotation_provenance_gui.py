"""The existing annotation dialog must never show a stale name as a saved result."""

import numpy as np
import pandas as pd
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QDialogButtonBox, QMessageBox

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.gui.main_window import MainWindow
from scatelier.gui.pages.cell_explorer import CellExplorer


@pytest.fixture
def annotation_view(tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    mini_adata.obs["leiden"] = ["0"] * 50 + ["1"] * 50
    mini_adata.obsm["X_umap"] = np.arange(200).reshape(100, 2).astype(float)
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=mini_adata)
    context.commit_result("s08_clustering", StepResult.ok(adata=mini_adata))
    page = CellExplorer()
    page.set_context_getter(lambda: context)
    page.load_data()
    yield page, context
    page.close()
    page.deleteLater()
    app.processEvents()


def test_name_save_failure_is_visible_without_false_annotation_or_signal(annotation_view, monkeypatch):
    page, context = annotation_view
    dialogs, assigned = [], []
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData("0"))
    page._cluster_name_input.setText("T cells")
    page.annotation_assigned.connect(lambda *args: assigned.append(args))
    def fail():
        raise OSError("Disk is full")
    monkeypatch.setattr(context, "save_project_file", fail)
    monkeypatch.setattr(QMessageBox, "warning", lambda _parent, title, message: dialogs.append(message))
    page._assign_name()
    assert dialogs == ["Disk is full"]
    assert not page._cluster_names and not assigned
    assert "scatelier_cell_type" not in context.adata.obs


def test_old_dialog_cannot_assign_a_name_after_membership_changes(annotation_view, monkeypatch):
    page, context = annotation_view
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData("0"))
    page._cluster_name_input.setText("T cells")
    context.adata.obs.loc[context.adata.obs_names[0], "leiden"] = "1"
    dialogs = []
    monkeypatch.setattr(QMessageBox, "warning", lambda _parent, title, message: dialogs.append(message))
    page._assign_name()
    assert dialogs and "Clusters changed" in dialogs[0]
    assert not page._cluster_names and "scatelier_cell_type" not in context.adata.obs


def test_valid_saved_name_restores_and_outdated_names_require_review(annotation_view):
    page, context = annotation_view
    context.assign_cluster_name("leiden", "0", "Reviewed T cells", cluster_basis(context.adata, "leiden"))
    page.load_data()
    assert page._cluster_names == {"0": "Reviewed T cells"}
    context.adata.obs.loc[context.adata.obs_names[0], "leiden"] = "1"
    page.load_data()
    assert not page._cluster_names
    assert "need review" in page._status_bar.text()
    assert page._cluster_name_input.completer().completionCount() == 1


def test_ambiguous_symbols_are_not_resolved_to_the_first_feature(annotation_view):
    page, context = annotation_view
    context.adata.var["gene_symbols"] = ["AMBIG", "AMBIG", *context.adata.var_names[2:]]
    page.load_data()
    assert not page._resolve_gene_name("ambig")
    assert page._resolve_gene_name(context.adata.var_names[0]) == context.adata.var_names[0]
    page._gene_input.setText("AMBIG")
    page._on_gene_search()
    assert "Ambiguous" in page._status_bar.text()


def test_invalid_search_cancels_acceptance_of_an_old_gene_response(annotation_view):
    page, context = annotation_view
    page._current_gene = context.adata.var_names[0]
    old_gene = page._current_gene
    page._gene_input.setText("GENE_THAT_IS_NOT_PRESENT")
    page._on_gene_search()
    status = page._status_bar.text()
    page._on_gene_ready(context.adata, old_gene, np.ones(context.adata.n_obs))
    assert page._status_bar.text() == status
    assert not page._current_gene


def test_marker_panel_requires_matching_basis_and_escapes_display_names(annotation_view):
    page, context = annotation_view
    context.mark_complete("s09_markers", {})
    context.adata.uns["rank_genes_groups"] = {}
    page._show_markers_for_cluster("0")
    assert "current grouping" in page._marker_table.text()
    context.adata.uns["scatelier_marker_basis"] = cluster_basis(context.adata, "leiden")
    context.adata.uns["scatelier_marker_top"] = pd.DataFrame({"group": ["0"], "names": ["<GENE>"],
        "display_name": ["<GENE>"], "pvals_adj": [.001], "logfoldchanges": [2.]})
    page._show_markers_for_cluster("0")
    assert "&lt;GENE&gt;" in page._marker_table.text()
    context.adata.obs.loc[context.adata.obs_names[0], "leiden"] = "1"
    page._show_markers_for_cluster("0")
    assert "current grouping" in page._marker_table.text()


def test_long_marker_content_scrolls_without_forcing_an_oversize_window(annotation_view):
    page, _context = annotation_view
    page.resize(1200, 800)
    page.show()
    app = QApplication.instance()
    app.processEvents()
    assert page._express_hint.isHidden()
    assert page._named_list.height() == 110
    page._marker_table.setText("<br>".join(["Long marker evidence row"] * 40))
    QTest.qWait(50)
    assert page.height() == 800
    assert page._right_scroll.verticalScrollBar().maximum() > 0
    assert page._right_scroll.horizontalScrollBar().maximum() == 0


def test_annotation_window_blocks_concurrent_analysis_without_new_controls(tmp_path, mini_adata, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    mini_adata.obs["leiden"] = "0"
    mini_adata.obsm["X_umap"] = np.zeros((mini_adata.n_obs, 2))
    window._set_context(AnalysisContext(project_dir=str(tmp_path), adata=mini_adata), "Test")
    page = window._pages["s10_annotation"]
    warnings = []
    monkeypatch.setattr(window, "_active_workers", lambda **kwargs: [object()])
    monkeypatch.setattr(QMessageBox, "warning", lambda _parent, title, message: warnings.append(message))
    page._open_cell_explorer()
    assert warnings and page._cell_explorer_widget is None
    monkeypatch.setattr(window, "_active_workers", lambda **kwargs: [])
    page._open_cell_explorer()
    assert page._browser_dialog.windowModality() == Qt.WindowModal
    dialog = page._browser_dialog
    close, = dialog.findChild(QDialogButtonBox).buttons()
    assert close.isVisible() and not close.autoDefault()
    QTest.mouseClick(close, Qt.LeftButton)
    assert not dialog.isVisible()
    page._open_cell_explorer()
    assert dialog.isVisible()
    QTest.keyClick(dialog, Qt.Key_Escape)
    assert not dialog.isVisible()
    window.close()
    window.deleteLater()
    app.processEvents()
