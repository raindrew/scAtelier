"""Real-data mode round trips, pending reads, naming and viewport preservation."""

import argparse
import copy
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from PIL import Image
from PySide6.QtCore import Qt, QThreadPool, QTimer, QCoreApplication, QEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QDialogButtonBox, QMessageBox

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--small-project", required=True)
    parser.add_argument("--large-project", required=True)
    parser.add_argument("--small-gene", default="COL1A1")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh output folder.")
    root.mkdir(parents=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setApplicationName("scAtelier")
    app.setQuitOnLastWindowClosed(False)
    errors = []
    timer = QTimer()
    def close_unexpected_dialog():
        dialog = app.activeModalWidget()
        if isinstance(dialog, QMessageBox):
            errors.append(dialog.text())
            dialog.accept()
    timer.timeout.connect(close_unexpected_dialog)
    timer.start(50)
    evidence = {"driver": "Native Qt event automation, not physical mouse control", "cases": []}
    hashes, opened = {}, []

    def wait_until(predicate, seconds=90):
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            app.processEvents()
            assert not errors, errors
            if predicate():
                return
            time.sleep(.02)
        raise AssertionError("Timed out waiting for the viewer")

    def settle():
        until = time.monotonic() + .25
        while time.monotonic() < until:
            app.processEvents()
            time.sleep(.01)

    def javascript(page, code):
        replies = []
        page._webgl.page().runJavaScript(code, replies.append)
        wait_until(lambda: bool(replies))
        return replies[0]

    def frame(page):
        if page._webgl is None:
            settle()
            return {"x": list(page._ax.get_xlim()), "y": list(page._ax.get_ylim())}
        wait_until(lambda: page._webgl.last_rendered_generation == page._webgl._generation)
        return json.loads(javascript(page, """(() => {
            const g=document.getElementById('cells');
            return JSON.stringify({x:g._fullLayout.xaxis.range,y:g._fullLayout.yaxis.range,
                positive:g.data[1].x.length,points:g.data[0].x.length});})()"""))

    for language, input_project in (("zh", args.small_project), ("en", args.large_project)):
        source = AnalysisContext.load_project_file(input_project)
        paths = [Path(input_project) / "project.scatelier"]
        paths.extend(source.checkpoint_path(label) for label in source.checkpoint_paths)
        if source.browse_source:
            paths.append(Path(source.browse_source))
        for path in paths:
            hashes[str(path)] = sha256(path)
        data = source.adata
        opened.append(data)
        folder = root / language
        context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"),
            adata=data, params=copy.deepcopy(source.params), plugin_data=copy.deepcopy(source.plugin_data))
        context.commit_result("s08_clustering", StepResult.ok(adata=data))
        i18n._current_language = language
        window = MainWindow()
        window.resize(1400, 900)
        window._set_context(context, "Viewer validation")
        window.show()
        window._navigate_to_page("s10_annotation")
        annotation = window._pages["s10_annotation"]
        annotation._open_cell_explorer()
        page, dialog = annotation._cell_explorer_widget, annotation._browser_dialog
        dialog.resize(960, 660)
        initial = frame(page)
        assert page._zoom_in_btn.isEnabled()
        QTest.mouseClick(page._zoom_in_btn, Qt.LeftButton)
        wait_until(lambda: np.ptp(frame(page)["x"]) < .9 * np.ptp(initial["x"]))
        zoom = frame(page)
        page._gene_input.setText(args.small_gene if language == "zh" else "COL1A1")
        QTest.keyClick(page._gene_input, Qt.Key_Return)
        if getattr(data, "isbacked", False):
            QTest.mouseClick(page._show_clusters_btn, Qt.LeftButton)
            wait_until(lambda: page._gene_job is None)
            assert page._view_mode == "clusters" and page._expression is not None
            assert frame(page)["positive"] == 0
            QTest.mouseClick(page._expression_mode_btn, Qt.LeftButton)
        wait_until(lambda: page._expression_positive_mask is not None)
        expected = int(page._expression_positive_mask.sum())
        cached = page._expression
        reads = getattr(data, "cache_stats", {}).get("source_reads", 0)
        selected = page._unique_clusters[-1]
        page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(selected))
        views = []
        for mode in ("clusters", "expression", "clusters", "expression"):
            button = page._show_clusters_btn if mode == "clusters" else page._expression_mode_btn
            QTest.mouseClick(button, Qt.LeftButton)
            current = frame(page)
            np.testing.assert_allclose(current["x"], zoom["x"], rtol=1e-6, atol=1e-6)
            np.testing.assert_allclose(current["y"], zoom["y"], rtol=1e-6, atol=1e-6)
            assert page._current_gene and page._gene_input.text() and page._expression is cached
            assert page._cluster_dropdown.currentData() == selected
            if page._webgl is not None:
                assert current["points"] == data.n_obs
                assert current["positive"] == (expected if mode == "expression" else 0)
            views.append(current)
        assert getattr(data, "cache_stats", {}).get("source_reads", 0) == reads
        checkpoint = dict(context.checkpoint_paths)
        page._cluster_name_input.setText("Viewer mode validation")
        QTest.mouseClick(page._assign_btn, Qt.LeftButton)
        current = frame(page)
        assert not errors, errors
        if page._webgl is not None:
            assert current["positive"] == expected and page._webgl.page_load_count == 1
        assert context.checkpoint_paths == checkpoint and page._view_mode == "expression"
        assert page._expression is cached and page._cluster_dropdown.currentData() == selected
        np.testing.assert_allclose(current["x"], zoom["x"], rtol=1e-6, atol=1e-6)
        page.grab().save(str(folder / "named_expression.png"))
        canvas = page._webgl if page._webgl is not None else page._canvas
        screenshot = folder / "canvas.png"
        canvas.grab().save(str(screenshot))
        pixels = np.asarray(Image.open(screenshot).convert("RGB"))
        assert np.count_nonzero(pixels.max(axis=2).astype(int) - pixels.min(axis=2).astype(int) > 30) > 100
        dialog.grab().save(str(folder / "zoom_and_close.png"))
        QTest.mouseClick(page._zoom_out_btn, Qt.LeftButton)
        wait_until(lambda: np.ptp(frame(page)["x"]) > 1.1 * np.ptp(zoom["x"]))
        QTest.mouseClick(page._zoom_in_btn, Qt.LeftButton)
        wait_until(lambda: np.ptp(frame(page)["x"]) < .9 * np.ptp(initial["x"]))
        QTest.mouseClick(page._fit_view_btn, Qt.LeftButton)
        wait_until(lambda: np.isclose(np.ptp(frame(page)["x"]), np.ptp(initial["x"]), rtol=1e-5))
        assert page._view_mode == "expression" and page._expression is cached
        page._gene_input.setText("NO_SUCH_GENE_FOR_VALIDATION")
        QTest.keyClick(page._gene_input, Qt.Key_Return)
        frame(page)
        assert page._view_mode == "clusters" and page._expression_positive_mask is None
        assert not page._expression_mode_btn.isEnabled()
        evidence["cases"].append({"language": language, "cells": data.n_obs, "expressing_cells": expected,
            "mode_round_trips": 2, "source_reads_after_round_trips": reads, "zoom_preserved": True,
            "selection_preserved": True, "naming_keeps_highlight": True, "invalid_query_clears_highlight": True,
            "zoom_buttons_and_fit_checked": True, "close_button_checked": True,
            "page_loads": page._webgl.page_load_count if page._webgl is not None else None})
        close, = dialog.findChild(QDialogButtonBox).buttons()
        assert close.isVisible()
        QTest.mouseClick(close, Qt.LeftButton)
        assert not dialog.isVisible()
        window.close()
        window.deleteLater()
        settle()
        QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    QThreadPool.globalInstance().waitForDone()
    for data in opened:
        if getattr(data, "isbacked", False):
            data.close()
    assert {path: sha256(path) for path in hashes} == hashes
    evidence["source_hashes"] = hashes
    evidence["source_files_unchanged"] = True
    (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
