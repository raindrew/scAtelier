"""The Home selector switches saved branches without adding navigation pages."""

import time

from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow
from scatelier.engine.preflight import check_module_ready
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP


def test_home_switches_saved_branch_in_background(tmp_path, mini_adata):
    app = QApplication.instance() or QApplication([])
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    context.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    fork = context.create_branch("Alternative")
    window = MainWindow()
    window._set_context(context, "Open")
    home = window._pages["home"]
    assert home._branch_selector.count() == 2
    assert home._branch_selector.currentData() == fork
    assert window._module_id_for_page_key("home") is None
    home._branch_selector.setCurrentIndex(home._branch_selector.findData("main"))
    deadline = time.monotonic() + 8
    while window._context.active_branch != "main" and time.monotonic() < deadline:
        QTest.qWait(20)
    assert window._context.active_branch == "main"
    assert AnalysisContext.load_project_file(str(tmp_path)).active_branch == "main"
    window.close()
    window.deleteLater()
    app.processEvents()


def test_navigation_and_project_summary_use_language_at_window_creation(tmp_path, mini_adata, monkeypatch):
    from scatelier.engine.shared import i18n
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "zh")
    window = MainWindow()
    window._set_context(AnalysisContext(project_dir=str(tmp_path), adata=mini_adata), "Open")
    assert window._nav_tree.topLevelItem(0).text(0) == "首页"
    assert window._page_title.text() == "首页"
    assert "个细胞" in window._pages["home"]._project_metrics.text()
    assert window._pages["home"]._guide_body.isHidden()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_backed_clustering_requires_load_but_does_not_fake_preprocessing(tmp_path, mini_adata):
    from scatelier.engine.storage import BackedExpression
    path = tmp_path / "counts.h5ad"
    mini_adata.write_h5ad(path)
    data = BackedExpression(path)
    context = AnalysisContext(adata=data)
    context.mark_complete("s01_load", {})
    check = check_module_ready(S08ClusteringUMAP(), context)
    assert check.ready and check.warnings
    assert not context.is_complete("s05_normalize") and not context.is_complete("s07_batch")
    data.close()


def test_close_project_releases_backed_file(tmp_path, mini_adata):
    from scatelier.engine.storage import BackedExpression
    app = QApplication.instance() or QApplication([])
    path = tmp_path / "input.h5ad"
    mini_adata.write_h5ad(path)
    data = BackedExpression(path)
    window = MainWindow()
    window._set_context(AnalysisContext(adata=data, project_dir=str(tmp_path)), "Open")
    window._on_close_project()
    assert window.context is None and not data.file.id.valid
    window.close()
    window.deleteLater()
    app.processEvents()


def test_reference_cluster_results_open_in_annotation_without_a_false_missing_cluster_warning(tmp_path, mini_adata, monkeypatch):
    import numpy as np
    from PySide6.QtWidgets import QMessageBox
    app = QApplication.instance() or QApplication([])
    data = mini_adata.copy()
    for column in list(data.obs):
        if column.startswith("leiden"):
            del data.obs[column]
    data.obs["leiden_reference"] = "0"
    data.obsm["X_umap_reference"] = np.zeros((data.n_obs, 2))
    monkeypatch.setattr(QMessageBox, "warning", lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("Unexpected warning")))
    window = MainWindow()
    window._set_context(AnalysisContext(project_dir=str(tmp_path), adata=data), "Open")
    annotation = window._pages["s10_annotation"]
    annotation._open_cell_explorer()
    assert annotation._cell_explorer_widget._cluster_key == "leiden_reference"
    annotation._browser_dialog.close()
    window.close()
    window.deleteLater()
    app.processEvents()
