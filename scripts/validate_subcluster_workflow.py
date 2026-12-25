"""Real PNST subset re-analysis and bilingual native Qt interaction checks."""

import argparse
import copy
import json
from pathlib import Path
import time

import anndata
import numpy as np
import pandas as pd
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox
from PySide6.QtGui import QImage

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.engine.shared.annotation_state import annotation_column, cluster_basis
from scatelier.gui.main_window import MainWindow


def save_layout(window, page, path):
    """Wait for the resized canvas and verify the full-window capture, not just nonblank pixels."""
    app = QApplication.instance()
    canvas = page._fig_viewer._canvas
    canvas.draw()
    app.processEvents()
    window.repaint()
    QTest.qWait(150)
    ancestor = canvas.parentWidget()
    while ancestor is not window:
        frame = canvas.rect().translated(canvas.mapTo(ancestor, canvas.rect().topLeft()))
        assert ancestor.rect().contains(frame), f"The plot extends beyond {type(ancestor).__name__}: canvas={frame}, parent={ancestor.rect()}"
        ancestor = ancestor.parentWidget()
    pixmap = window.grab()
    image = pixmap.toImage().convertToFormat(QImage.Format_RGBA8888)
    pixels = np.frombuffer(image.bits(), np.uint8, count=image.sizeInBytes()).reshape(image.height(), image.bytesPerLine() // 4, 4)
    pixels = pixels[:, :image.width(), :3]
    point = canvas.mapTo(window, canvas.rect().topLeft())
    ratio = pixmap.devicePixelRatio()
    x, y = round(point.x() * ratio), round(point.y() * ratio)
    expected = np.asarray(canvas.buffer_rgba())[:, :, :3]
    actual = pixels[y:y + expected.shape[0], x:x + expected.shape[1]]
    assert actual.shape == expected.shape
    difference = float(np.abs(actual.astype(float) - expected.astype(float)).mean())
    assert difference < 3, f"The full window capture does not match the complete plot buffer: {difference}"
    foreground = expected.min(axis=2) < 220
    missing = float((foreground & (actual.min(axis=2) > 245)).sum() / max(1, foreground.sum()))
    assert missing < .02, f"The full-window capture clips plot foreground: {missing}"
    pixmap.save(str(path))
    return {"canvas_height": canvas.height(), "pixel_difference": difference, "missing_foreground_fraction": missing, "complete_plot_capture": True}


def validate_saved_layouts(projects, root):
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    cases = []
    for language in ("zh", "en"):
        project = Path(projects) / language
        before = sha256(project / "project.scatelier")
        context = AnalysisContext.load_project_file(str(project))
        i18n._current_language = language
        window = MainWindow()
        window._set_context(context, "Saved subset layout")
        window.show()
        window._navigate_to_page("s12_subcluster")
        window.resize(1200, 820)
        QTest.qWait(500)
        page = window._pages["s12_subcluster"]
        record = save_layout(window, page, root / f"{language}_analysis.png")
        record["language"] = language
        viewport = page._param_editor.viewport()
        assert all(page._param_editor._widgets[key].mapTo(viewport,
            page._param_editor._widgets[key].rect().bottomRight()).y() < viewport.height() for key in ("annotation_col", "lineages"))
        toggle = page._param_editor._advanced_toggle
        assert toggle.mapTo(viewport, toggle.rect().bottomRight()).y() < viewport.height(), "Advanced disclosure is clipped"
        assert sha256(project / "project.scatelier") == before
        cases.append(record)
        window.close()
        window.deleteLater()
        app.processEvents()
    payload = {"driver": "Native Qt saved-result layout check", "project_manifests_unchanged": True, "cases": cases}
    (root / "layout_validation.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--layout-only", action="store_true")
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh validation folder.")
    root.mkdir(parents=True)
    if args.layout_only:
        validate_saved_layouts(args.source_project, root)
        return
    source = AnalysisContext.load_project_file(args.source_project)
    source_paths = [Path(args.source_project) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
    hashes = {str(path): sha256(path) for path in source_paths}
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    errors, windows, cases = [], [], []
    timer = QTimer()
    def close_dialog():
        dialog = app.activeModalWidget()
        if isinstance(dialog, QMessageBox):
            errors.append(dialog.text())
            dialog.accept()
    timer.timeout.connect(close_dialog)
    timer.start(50)

    def wait_until(predicate, seconds=150):
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            app.processEvents()
            assert not errors, errors
            if predicate():
                return
            time.sleep(.02)
        raise AssertionError("Timed out waiting for native analysis")

    def settle():
        until = time.monotonic() + .25
        while time.monotonic() < until:
            app.processEvents()
            time.sleep(.01)

    def choose(combo, value):
        index = combo.findData(value)
        assert index >= 0, (value, [combo.itemData(i) for i in range(combo.count())])
        combo.setFocus()
        QTest.mouseClick(combo, Qt.LeftButton)
        QTest.keyClick(combo, Qt.Key_Home)
        for _ in range(index):
            QTest.keyClick(combo, Qt.Key_Down)
        QTest.keyClick(combo, Qt.Key_Return)
        assert combo.currentData() == value

    try:
        for language, population in (("zh", "T_NK"), ("en", "Myeloid")):
            # Keep full source features/counts/lognorm, omitting redundant scaled/raw matrices in the validation copy.
            data = anndata.AnnData(X=source.adata.layers["lognorm"], obs=source.adata.obs.copy(), var=source.adata.var.copy(),
                layers={"counts": source.adata.layers["counts"], "lognorm": source.adata.layers["lognorm"]},
                obsm={"X_umap": source.adata.obsm["X_umap"].copy()})
            original_obs, original_coords = data.obs.copy(), data.obsm["X_umap"].copy()
            folder = root / language
            context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"), adata=data,
                project_name="PNST subset workflow validation", checkpoint_paths={"imported": str(source.checkpoint_path(source.latest_checkpoint_label()))},
                params={"s12_subcluster": {"annotation_col": "lineage_final", "lineages": population}})
            context.save_project_file()
            i18n._current_language = language
            window = MainWindow()
            windows.append(window)
            window.resize(1400, 950)
            window._set_context(context, "Subset validation")
            window.show()
            window._navigate_to_page("s12_subcluster")
            page = window._pages["s12_subcluster"]
            settle()
            choose(page._param_editor._widgets["annotation_col"], "lineage_final")
            choose(page._param_editor._widgets["lineages"], population)
            assert not page._param_editor._advanced_toggle.isChecked()
            start = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None
            wait_until(lambda: window._worker is None)
            assert context.is_complete("s12_subcluster"), context.step_results.get("s12_subcluster")
            elapsed = time.perf_counter() - start
            result_data = context.adata
            pd.testing.assert_series_equal(result_data.obs.lineage_final.astype(str), original_obs.lineage_final.astype(str))
            np.testing.assert_array_equal(result_data.obsm["X_umap"], original_coords)
            expected_ids = original_obs.index[original_obs.lineage_final.astype(str) == population]
            key, record = next(iter(result_data.uns["scatelier_subclusters"].items()))
            assert set(result_data.obs_names[result_data.obs[key].notna()]) == set(expected_ids)
            assert record["basis"] == cluster_basis(result_data, key)
            assert len(record["marker_top"]) > 0
            assert page._fig_viewer.isVisible()
            assert np.asarray(page._fig_viewer._canvas.buffer_rgba()).std() > 1
            page._open_cell_explorer()
            browser = page._cell_explorer_widget
            page._browser_dialog.resize(1200, 800)
            settle()
            assert browser._adata.n_obs == len(expected_ids)
            np.testing.assert_array_equal(browser._coords, result_data.obsm[record["embedding_key"]][result_data.obs[key].notna()])
            browser._gene_input.setText("CD3D" if population == "T_NK" else "LYZ")
            QTest.keyClick(browser._gene_input, Qt.Key_Return)
            assert browser._expression_positive_mask is not None and browser._expression_positive_mask.any()
            expected_gene = browser._current_gene
            values = source.adata.layers["lognorm"][source.adata.obs_names.get_indexer(browser._adata.obs_names), source.adata.var_names.get_loc(expected_gene)]
            values = np.asarray(values.toarray()).ravel()
            np.testing.assert_allclose(browser._expression, values)
            cluster = browser._unique_clusters[0]
            choose(browser._cluster_dropdown, cluster)
            assert "padj" in browser._marker_table.text()
            checkpoint = copy.deepcopy(context.checkpoint_paths)
            browser._cluster_name_input.setText("Validation subset name")
            QTest.keyClick(browser._cluster_name_input, Qt.Key_Return)
            assert context.checkpoint_paths == checkpoint and context.is_complete("s12_subcluster")
            assert browser._view_mode == "expression"
            assert "Validation subset name" in result_data.obs[annotation_column(key)].values
            if "scatelier_cell_type" in original_obs:
                pd.testing.assert_series_equal(result_data.obs.scatelier_cell_type.astype(str), original_obs.scatelier_cell_type.astype(str))
            settle()
            page._browser_dialog.grab().save(str(root / f"{language}_browser.png"))
            assert browser._canvas.height() >= 300
            assert browser._right_scroll.horizontalScrollBar().maximum() == 0
            page._browser_dialog.close()
            window.resize(1200, 820)
            settle()
            viewport = page._param_editor.viewport()
            for field in ("annotation_col", "lineages"):
                widget = page._param_editor._widgets[field]
                assert widget.mapTo(viewport, widget.rect().bottomRight()).y() < viewport.height(), "A basic selector is clipped"
            assert page._fig_viewer._canvas.height() >= 130
            save_layout(window, page, root / f"{language}_analysis.png")
            window.close()
            window.deleteLater()
            windows.remove(window)
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s12_subcluster")
            assert "Validation subset name" in restored.adata.obs[annotation_column(key)].values
            np.testing.assert_allclose(restored.adata.obsm[record["embedding_key"]], result_data.obsm[record["embedding_key"]], equal_nan=True)
            item = {"language": language, "population": population, "source_cells": data.n_obs, "features": data.n_vars,
                "subset_cells": len(expected_ids), "subclusters": int(result_data.obs[key].nunique()),
                "marker_rows": len(record["marker_top"]), "seconds": round(elapsed, 3),
                "expression_positive": int(browser._expression_positive_mask.sum()), "global_embedding_preserved": True,
                "broad_labels_preserved": True, "subset_view_verified": True, "name_saved_without_checkpoint": True,
                "reopen_restores_subset": True}
            cases.append(item)
            print(json.dumps(item), flush=True)
        assert all(sha256(path) == value for path, value in hashes.items())
        evidence = {"driver": "Native Qt event automation, not physical mouse control", "cases": cases,
                    "source_hashes": hashes, "source_files_unchanged": True}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
        print(json.dumps(evidence), flush=True)
    finally:
        timer.stop()
        for window in windows:
            if hasattr(window._pages["s12_subcluster"], "_browser_dialog"):
                window._pages["s12_subcluster"]._browser_dialog.close()
            window.close()
        if getattr(source.adata, "isbacked", False):
            source.adata.close()


if __name__ == "__main__":
    main()
