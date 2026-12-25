"""Native Qt event checks of new methods on saved real-data projects."""

import argparse
import json
from pathlib import Path
import time
from unittest.mock import patch

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    i18n._current_language = args.language
    app = QApplication([])
    evidence = {"driver": "Native Qt mouse/keyboard events, not physical mouse control",
                "language": args.language, "cases": []}

    def unexpected_dialog(_parent, title, text, *_args, **_kwargs):
        raise AssertionError(f"Unexpected dialog: {title}: {text}")

    for project_name, module_id, field, expected_method in (
        ("pnst_composition", "s13_deg", "test_method", "cell_proportions"),
        ("pnst_programs", "s11_modules", "score_method", "aucell"),
    ):
        context = AnalysisContext.load_project_file(str(Path(args.project_root) / project_name))
        window = MainWindow()
        window.resize(1240, 900)
        window._set_context(context, "Native real-data validation")
        window.show()
        window._navigate_to_page(module_id)
        app.processEvents()
        page = window._pages[module_id]
        selector = page._param_editor._widgets[field]
        with patch.object(QMessageBox, "warning", unexpected_dialog), patch.object(QMessageBox, "critical", unexpected_dialog):
            QTest.mouseClick(selector, Qt.LeftButton)
            QTest.keyClick(selector, Qt.Key_End)
            QTest.keyClick(selector, Qt.Key_Return)
            assert page.get_params()[field] == expected_method
            window.grab().save(str(output / f"{project_name}_parameters_{args.language}.png"))
            revision = context.revision
            started = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None, "Run click did not start a worker"
            deadline = time.monotonic() + 60
            while window._worker is not None and time.monotonic() < deadline:
                app.processEvents()
                time.sleep(.02)
            assert window._worker is None, "Analysis worker did not finish"
            assert context.revision != revision, "The result was not persisted"
            assert context.is_complete(module_id)
            assert page._workspace.result_summary.isVisible()
            assert page._workspace.figure_viewer.isVisible(), "No result figure preview"
            app.processEvents()
            canvas = page._workspace.figure_viewer._canvas
            assert canvas.height() >= 180, "Result plot was squeezed by controls"
            pixels = np.asarray(canvas.buffer_rgba())[:, :, :3]
            assert pixels.std() > 1, "Blank result plot"
            window.grab().save(str(output / f"{project_name}_result_{args.language}.png"))
            case = {"project": project_name, "module": module_id, "cells": context.adata.n_obs,
                    "seconds": time.perf_counter() - started, "figure_preview": True, "persisted": True,
                    "canvas_height": canvas.height(), "pixel_std": float(pixels.std())}
            # The compact form remains usable on a smaller desktop window.
            window.resize(1000, 740)
            app.processEvents()
            assert window._progress_panel._run_btn.isVisible()
            window.grab().save(str(output / f"{project_name}_compact_{args.language}.png"))
            evidence["cases"].append(case)
        window.close()
        window.deleteLater()
        app.processEvents()
        if getattr(context.adata, "isbacked", False):
            context.adata.close()
    (output / f"gui_validation_{args.language}.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
