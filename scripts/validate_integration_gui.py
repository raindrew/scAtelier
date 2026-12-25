"""Native Qt event validation of read-only assessment and independent result tabs."""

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
    evidence = {"driver": "Native Qt mouse events, not physical mouse control", "language": args.language, "cases": []}

    def unexpected_dialog(_parent, title, text, *_args, **_kwargs):
        raise AssertionError(f"Unexpected dialog: {title}: {text}")

    for project_name in ("pnst_subset", "pnst_full"):
        context = AnalysisContext.load_project_file(str(Path(args.project_root) / project_name))
        checkpoint = dict(context.checkpoint_paths)
        completed = set(context.completed_steps)
        window = MainWindow()
        window.resize(1240, 900)
        window._set_context(context, "Native assessment validation")
        window.show()
        window._navigate_to_page("s07_batch")
        app.processEvents()
        page = window._pages["s07_batch"]
        with patch.object(QMessageBox, "warning", unexpected_dialog), patch.object(QMessageBox, "critical", unexpected_dialog):
            QTest.mouseClick(page._mode_tabs, Qt.LeftButton, pos=page._mode_tabs.tabRect(1).center())
            app.processEvents()
            assert window._module_id_for_page_key("s07_batch") == "s07_assess"
            assert page.get_params()["label_key"] == "lineage_final"
            assert page.get_params()["batch_key"] == "patient_id"
            window.grab().save(str(output / f"{project_name}_parameters_{args.language}.png"))
            revision = context.revision
            started = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None, "Assessment click did not start a worker"
            deadline = time.monotonic() + 60
            while window._worker is not None and time.monotonic() < deadline:
                app.processEvents()
                time.sleep(.02)
            assert window._worker is None, "Assessment did not finish"
            assert context.revision != revision and context.is_complete("s07_assess")
            assert context.checkpoint_paths == checkpoint and completed <= context.completed_steps
            app.processEvents()
            canvas = page._fig_viewer._canvas
            assert page._fig_viewer.isVisible() and canvas.height() >= 180
            pixels = np.asarray(canvas.buffer_rgba())[:, :, :3]
            assert pixels.std() > 1
            window.grab().save(str(output / f"{project_name}_result_{args.language}.png"))
            case = {"project": project_name, "source_cells": context.adata.n_obs,
                    "seconds": time.perf_counter() - started, "canvas_height": canvas.height(),
                    "pixel_std": float(pixels.std()), "no_new_checkpoint": True, "prior_steps_preserved": True}
            QTest.mouseClick(page._mode_tabs, Qt.LeftButton, pos=page._mode_tabs.tabRect(0).center())
            assert window._module_id_for_page_key("s07_batch") == "s07_batch"
            QTest.mouseClick(page._mode_tabs, Qt.LeftButton, pos=page._mode_tabs.tabRect(1).center())
            assert page._workspace.result_summary.toPlainText()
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
