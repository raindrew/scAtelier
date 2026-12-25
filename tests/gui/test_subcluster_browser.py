"""The subset page must show the subset's own data, not the global embedding."""

import numpy as np
import pandas as pd
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.annotation_state import annotation_column, cluster_basis
from scatelier.gui.main_window import MainWindow


@pytest.fixture
def subset_window(mini_adata, tmp_path):
    app = QApplication.instance() or QApplication([])
    data = mini_adata
    key, embedding = "leiden_sub_test", "X_umap_leiden_sub_test"
    data.obs["cell_type"] = ["T Cells"] * 60 + ["Other"] * 40
    data.obs["leiden"] = ["0"] * 50 + ["1"] * 50
    data.obs[key] = ["0"] * 30 + ["1"] * 30 + [None] * 40
    data.obsm["X_umap"] = np.arange(200).reshape(100, 2).astype(float)
    coords = np.full((100, 2), np.nan)
    coords[:60] = np.random.default_rng(3).normal(size=(60, 2))
    data.obsm[embedding] = coords
    data.uns["scatelier_subclusters"] = {key: {"population": "T Cells", "annotation_col": "cell_type",
        "cluster_key": key, "embedding_key": embedding, "basis": cluster_basis(data, key),
        "marker_top": pd.DataFrame({"group": ["0"], "names": ["CD3D"], "logfoldchanges": [2.], "pvals_adj": [.001]})}}
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data,
        params={"s12_subcluster": {"annotation_col": "cell_type", "lineages": "T Cells"}})
    context.commit_result("s12_subcluster", StepResult.ok(adata=data))
    window = MainWindow()
    window._set_context(context, "Test")
    window.show()
    window._navigate_to_page("s12_subcluster")
    yield window, context, key, embedding
    page = window._pages["s12_subcluster"]
    if hasattr(page, "_browser_dialog"):
        page._browser_dialog.close()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_subset_browser_uses_local_embedding_cells_clusters_and_markers(subset_window):
    window, context, key, embedding = subset_window
    page = window._pages["s12_subcluster"]
    page._open_cell_explorer()
    browser = page._cell_explorer_widget
    assert browser._adata.n_obs == 60 and browser._source_data is context.adata
    assert browser._cluster_key == key
    np.testing.assert_array_equal(browser._coords, context.adata.obsm[embedding][:60])
    browser._cluster_dropdown.setCurrentIndex(browser._cluster_dropdown.findData("0"))
    assert "CD3D" in browser._marker_table.text()


def test_gene_highlight_and_saved_subset_name_preserve_broad_labels(subset_window):
    window, context, key, _embedding = subset_window
    page = window._pages["s12_subcluster"]
    page._open_cell_explorer()
    browser = page._cell_explorer_widget
    before = context.adata.obs.cell_type.copy()
    browser._gene_input.setText("CD3D")
    QTest.keyClick(browser._gene_input, Qt.Key_Return)
    assert len(browser._expression) == 60
    browser._cluster_dropdown.setCurrentIndex(browser._cluster_dropdown.findData("0"))
    browser._cluster_name_input.setText("Reviewed subset")
    QTest.keyClick(browser._cluster_name_input, Qt.Key_Return)
    assert "Reviewed subset" in context.adata.obs[annotation_column(key)].values
    pd.testing.assert_series_equal(context.adata.obs.cell_type, before)
    assert browser._view_mode == "expression" and context.is_complete("s12_subcluster")


def test_unanalyzed_selection_does_not_fall_back_to_global_annotation(subset_window, monkeypatch):
    window, _context, _key, _embedding = subset_window
    page = window._pages["s12_subcluster"]
    selector = page._param_editor._widgets["lineages"]
    selector.setCurrentIndex(selector.findData("Other"))
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda _parent, title, message: warnings.append(message))
    page._open_cell_explorer()
    assert warnings and page._cell_explorer_widget is None


def test_stale_subset_names_are_refused_after_cluster_membership_changes(subset_window, monkeypatch):
    window, context, key, _embedding = subset_window
    page = window._pages["s12_subcluster"]
    page._open_cell_explorer()
    browser = page._cell_explorer_widget
    context.adata.obs.loc[context.adata.obs_names[0], key] = "1"
    browser._cluster_dropdown.setCurrentIndex(browser._cluster_dropdown.findData("0"))
    browser._cluster_name_input.setText("Must not save")
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda _parent, title, message: warnings.append(message))
    browser._assign_name()
    assert warnings and annotation_column(key) not in context.adata.obs


def test_changing_label_column_does_not_keep_an_unavailable_old_population(subset_window):
    window, context, _key, _embedding = subset_window
    context.adata.obs["lineage_final"] = "Fibroblast"
    page = window._pages["s12_subcluster"]
    page.refresh_data()
    selector = page._param_editor._widgets["annotation_col"]
    selector.setCurrentIndex(selector.findData("lineage_final"))
    population = page._param_editor._widgets["lineages"]
    assert population.findData("T Cells") == -1
    assert population.currentData() == "Fibroblast"
