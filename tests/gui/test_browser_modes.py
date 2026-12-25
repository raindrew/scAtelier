"""Gene queries, displayed mode and asynchronous reads have separate lifetimes."""

from types import SimpleNamespace

import numpy as np
import pytest
from PySide6.QtCore import QPoint, QPointF, QThreadPool, Qt
from PySide6.QtGui import QWheelEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QDialog, QVBoxLayout

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.storage import BackedExpression
from scatelier.gui.pages.cell_explorer import CellExplorer


@pytest.fixture
def viewer(tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    mini_adata.layers["lognorm"] = np.log1p(mini_adata.X)
    mini_adata.obs["leiden"] = ["0"] * 50 + ["1"] * 50
    mini_adata.obsm["X_umap"] = np.random.default_rng(9).normal(size=(100, 2))
    context = AnalysisContext(project_dir=str(tmp_path / "project"),
        output_dir=str(tmp_path / "project/outputs"), adata=mini_adata)
    context.commit_result("s08_clustering", StepResult.ok(adata=mini_adata))
    page = CellExplorer()
    page.set_context_getter(lambda: context)
    page.load_data()
    yield page, context
    page._gene_search_timer.stop()
    page.close()
    page.deleteLater()
    app.processEvents()


def search(page, gene):
    page._gene_input.setText(gene)
    page._on_gene_search()


def use_backed(page, context, tmp_path, monkeypatch):
    filename = tmp_path / "source.h5ad"
    context.adata.write_h5ad(filename)
    data = BackedExpression(filename)
    context.adata = data
    page.load_data()
    jobs = []
    monkeypatch.setattr(QThreadPool, "globalInstance", lambda: SimpleNamespace(start=jobs.append))
    return data, jobs


def test_empty_expression_mode_is_disabled_and_cluster_button_is_stable(viewer):
    page, _context = viewer
    assert not page._expression_mode_btn.isEnabled()
    QTest.mouseClick(page._show_clusters_btn, Qt.LeftButton)
    QTest.mouseClick(page._show_clusters_btn, Qt.LeftButton)
    assert page._view_mode == "clusters" and page._show_clusters_btn.isChecked()
    assert not page._expression_mode_btn.isChecked()
    assert ":checked" in page._show_clusters_btn.styleSheet()


def test_return_in_a_dialog_only_runs_the_focused_input_action(viewer):
    _original, context = viewer
    app = QApplication.instance()
    dialog = QDialog()
    layout = QVBoxLayout(dialog)
    page = CellExplorer(dialog)
    page.set_context_getter(lambda: context)
    layout.addWidget(page)
    page.load_data()
    dialog.show()
    app.processEvents()
    page._gene_input.setText(str(context.adata.var_names[0]))
    page._gene_input.setFocus()
    QTest.keyClick(page._gene_input, Qt.Key_Return)
    assert page._view_mode == "expression" and page._expression_positive_mask is not None
    page._cluster_name_input.setText("Keyboard reviewed label")
    page._cluster_name_input.setFocus()
    QTest.keyClick(page._cluster_name_input, Qt.Key_Return)
    assert "Keyboard reviewed label" in page._cluster_names.values()
    assert page._view_mode == "expression" and dialog.isVisible()
    dialog.close()
    dialog.deleteLater()
    app.processEvents()


def test_mode_round_trip_keeps_gene_cached_values_selection_and_zoom(viewer):
    page, context = viewer
    gene = str(context.adata.var_names[0])
    search(page, gene)
    cached = page._expression
    page._ax.set_xlim(-.5, .75)
    page._ax.set_ylim(-.25, 1.)
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData("1"))
    QTest.mouseClick(page._show_clusters_btn, Qt.LeftButton)
    assert page._current_gene == gene and page._gene_input.text()
    assert page._expression is cached and page._expression_positive_mask is None
    assert page._express_hint.isHidden()
    QTest.mouseClick(page._expression_mode_btn, Qt.LeftButton)
    assert page._expression is cached
    assert page._cluster_dropdown.currentData() == "1"
    assert page._view_mode == "expression" and page._expression_mode_btn.isChecked()
    np.testing.assert_allclose(page._ax.get_xlim(), [-.5, .75])
    np.testing.assert_allclose(page._ax.get_ylim(), [-.25, 1.])


@pytest.mark.parametrize("pixels, angle", [(0, 120), (30, 0)])
def test_wheel_zooms_the_expression_plot_at_the_pointer(viewer, pixels, angle):
    page, context = viewer
    search(page, str(context.adata.var_names[0]))
    page.resize(960, 660)
    page.show()
    app = QApplication.instance()
    app.processEvents()
    canvas = page._canvas
    canvas.draw()
    bounds = page._ax.get_xlim()
    center = (bounds[0] + .25 * (bounds[1] - bounds[0]), np.mean(page._ax.get_ylim()))
    x, y = page._ax.transData.transform(center)
    ratio = canvas.device_pixel_ratio
    position = QPointF(x / ratio, (page._figure.bbox.height - y) / ratio)
    wheel = QWheelEvent(position, QPointF(canvas.mapToGlobal(position.toPoint())),
                        QPoint(0, pixels), QPoint(0, angle), Qt.NoButton,
                        Qt.NoModifier, Qt.ScrollUpdate, False)
    app.sendEvent(canvas, wheel)
    new_bounds = page._ax.get_xlim()
    assert 0 < np.diff(new_bounds)[0] < np.diff(bounds)[0]
    np.testing.assert_allclose((center[0] - new_bounds[0]) / np.diff(new_bounds)[0], .25, atol=.003)
    assert page._view_mode == "expression" and page._expression_positive_mask.any()


def test_plot_zoom_buttons_and_fit_preserve_the_selected_mode(viewer):
    page, context = viewer
    search(page, str(context.adata.var_names[0]))
    original = page._ax.get_xlim(), page._ax.get_ylim()
    QTest.mouseClick(page._zoom_in_btn, Qt.LeftButton)
    assert np.diff(page._ax.get_xlim())[0] < np.diff(original[0])[0]
    QTest.mouseClick(page._zoom_out_btn, Qt.LeftButton)
    np.testing.assert_allclose(page._ax.get_xlim(), original[0])
    QTest.mouseClick(page._zoom_in_btn, Qt.LeftButton)
    QTest.mouseClick(page._fit_view_btn, Qt.LeftButton)
    np.testing.assert_allclose((page._ax.get_xlim(), page._ax.get_ylim()), original)
    assert page._view_mode == "expression" and page._expression_positive_mask.any()


def test_naming_a_cluster_keeps_expression_and_current_selection(viewer):
    page, context = viewer
    search(page, str(context.adata.var_names[0]))
    cached = page._expression
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData("1"))
    page._cluster_name_input.setText("Reviewed population")
    page._ax.set_xlim(-1, 1)
    page._assign_name()
    assert page._view_mode == "expression" and page._expression is cached
    assert page._current_gene and page._gene_input.text()
    assert page._cluster_dropdown.currentData() == "1"
    assert "Reviewed population" in page._current_cluster_label.text()
    assert "named" in page._status_bar.text()
    np.testing.assert_allclose(page._ax.get_xlim(), [-1, 1])


def test_erasing_search_returns_to_clusters_without_resetting_zoom(viewer):
    page, context = viewer
    search(page, str(context.adata.var_names[0]))
    page._ax.set_xlim(-.5, 1.)
    page._gene_input.clear()
    assert page._view_mode == "clusters" and not page._current_gene
    assert page._expression is None and page._expression_positive_mask is None
    assert not page._expression_mode_btn.isEnabled()
    np.testing.assert_allclose(page._ax.get_xlim(), [-.5, 1.])


def test_unknown_quick_marker_shows_an_error_and_removes_old_highlight(viewer):
    page, context = viewer
    search(page, str(context.adata.var_names[0]))
    page._quick_search("UNKNOWN_GENE_FOR_TEST")
    assert "Gene not found" in page._status_bar.text()
    assert page._view_mode == "clusters" and not page._expression_mode_btn.isEnabled()
    assert page._expression is None and len(page._ax.collections) == 1


def test_background_completion_caches_without_switching_back_from_clusters(viewer, tmp_path, monkeypatch):
    page, context = viewer
    data, jobs = use_backed(page, context, tmp_path, monkeypatch)
    try:
        search(page, str(data.var_names[0]))
        assert page._expression is None and page._expression_positive_mask is None
        assert "Reading" in page._ax.get_title()
        QTest.mouseClick(page._show_clusters_btn, Qt.LeftButton)
        jobs[0].run()
        assert page._view_mode == "clusters" and page._expression is not None
        assert page._expression_positive_mask is None
        assert page._show_clusters_btn.isChecked() and data.cache_stats["source_reads"] == 1
        QTest.mouseClick(page._expression_mode_btn, Qt.LeftButton)
        assert len(jobs) == 1 and page._expression_positive_mask is not None
    finally:
        data.close()


def test_same_object_reload_rejects_previous_generation_and_queues_fresh_read(viewer, tmp_path, monkeypatch):
    page, context = viewer
    data, jobs = use_backed(page, context, tmp_path, monkeypatch)
    try:
        gene = str(data.var_names[0])
        search(page, gene)
        old = jobs[0]
        page.load_data()
        search(page, gene)
        old.signals.ready.emit(data, gene, np.full(data.n_obs, 999.), old.generation)
        assert page._expression is None
        old.signals.finished.emit()
        assert len(jobs) == 2 and jobs[1].generation != old.generation
        jobs[1].run()
        assert page._expression is not None and not np.all(page._expression == 999.)
    finally:
        data.close()


def test_new_gene_loading_does_not_present_previous_gene_as_current(viewer, tmp_path, monkeypatch):
    page, context = viewer
    data, jobs = use_backed(page, context, tmp_path, monkeypatch)
    try:
        search(page, str(data.var_names[0]))
        jobs[0].run()
        assert page._expression_positive_mask is not None
        search(page, str(data.var_names[1]))
        assert page._expression is None and page._expression_positive_mask is None
        assert page._expr_colorbar is None and "Reading" in page._ax.get_title()
        jobs[1].run()
        assert page._expression_gene == data.var_names[1]
    finally:
        data.close()


def test_read_failure_is_not_left_as_a_permanent_loading_state(viewer, tmp_path, monkeypatch):
    page, context = viewer
    data, jobs = use_backed(page, context, tmp_path, monkeypatch)
    try:
        gene = str(data.var_names[0])
        search(page, gene)
        jobs[0].signals.failed.emit(data, gene, "Temporary read error", jobs[0].generation)
        jobs[0].signals.finished.emit()
        assert "unavailable" in page._ax.get_title() and "Temporary" in page._status_bar.text()
        QTest.mouseClick(page._expression_mode_btn, Qt.LeftButton)
        assert len(jobs) == 2
        jobs[1].run()
        assert page._expression_gene == gene and "unavailable" not in page._ax.get_title()
    finally:
        data.close()


def test_invalid_request_fences_a_pending_read_without_recoloring_the_view(viewer, tmp_path, monkeypatch):
    page, context = viewer
    data, jobs = use_backed(page, context, tmp_path, monkeypatch)
    try:
        search(page, str(data.var_names[0]))
        search(page, "UNKNOWN_GENE_FOR_TEST")
        status = page._status_bar.text()
        jobs[0].run()
        assert page._status_bar.text() == status
        assert page._view_mode == "clusters" and page._expression is None
    finally:
        data.close()
