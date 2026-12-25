"""Native mouse/keyboard events switch real saved branches and restore Main."""

import argparse
import json
from pathlib import Path
import time

from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    context = AnalysisContext.load_project_file(args.project, "main")
    choices = list(context.to_dict()["branches"])
    assert len(choices) == 2 and choices[0] == "main", "Use the two-branch validation project"
    i18n._current_language = args.language
    app = QApplication([])
    window = MainWindow()
    window.resize(1200, 800)
    window._set_context(context, "Native branch validation")
    window.show()
    app.processEvents()
    home = window._pages["home"]
    selector = home._branch_selector
    checkpoint = context.checkpoint_path("s08_clustering")
    evidence = {"cells": context.adata.n_obs, "branch_count": selector.count(),
                "driver": "Qt native mouse/keyboard events", "transitions": []}
    try:
        for branch_id, key, name in ((choices[-1], Qt.Key_End, "alternative"), ("main", Qt.Key_Home, "main")):
            started = time.perf_counter()
            QTest.mouseClick(selector, Qt.LeftButton)
            QTest.keyClick(selector, key)
            QTest.keyClick(selector, Qt.Key_Return)
            deadline = time.monotonic() + 30
            while window._context.active_branch != branch_id and time.monotonic() < deadline:
                QTest.qWait(20)
            assert window._context.active_branch == branch_id
            assert window._context.checkpoint_path("s08_clustering") == checkpoint
            assert window._context.adata.n_obs == context.adata.n_obs
            assert bool(window._context.plugin_data.get("validation_review_note")) == (branch_id != "main")
            app.processEvents()
            window.grab().save(str(output / f"{name}.png"))
            evidence["transitions"].append({"branch": branch_id, "seconds": time.perf_counter() - started})
        restored = AnalysisContext.load_project_file(args.project)
        assert restored.active_branch == "main"
        restored.adata.close()
        evidence["main_restored_on_disk"] = True
        evidence["shared_checkpoint_retained"] = checkpoint.exists()
    finally:
        window.close()
        window.deleteLater()
        app.processEvents()
        if getattr(window._context.adata, "isbacked", False):
            window._context.adata.close()
    (output / "branch_navigation_validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
