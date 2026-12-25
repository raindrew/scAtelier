"""Real-data Qt checks for stale-window rejection, branch reruns and export isolation."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from unittest.mock import patch
import zipfile

from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QInputDialog, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.app import MainWindow, create_app


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fingerprint(directory):
    return {path.relative_to(directory).as_posix(): sha256(path)
            for path in sorted(directory.rglob("*")) if path.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", choices=["zh", "en"], default="zh")
    args = parser.parse_args()
    source, output = Path(args.source_project).resolve(), Path(args.output).resolve()
    if output.is_relative_to(source) or any(path.is_symlink() for path in source.rglob("*")):
        raise ValueError("Use an independent output directory and a project without symlinks.")
    original = fingerprint(source)
    output.mkdir(parents=True, exist_ok=False)
    project = output / "project"
    shutil.copytree(source, project)
    app = create_app()
    i18n._current_language = args.language
    context = AnalysisContext.load_project_file(str(project))
    context.save_project_file()
    parent_output = Path(context.output_dir)
    parent_marker = Path(context.step_results["s09_markers"]["artifacts"]["marker_csv"])
    parent_hash = sha256(parent_marker)
    parent_min_pct = context.params["s09_markers"]["min_pct"]
    stale = AnalysisContext.load_project_file(str(project))
    window, stale_window = MainWindow(), MainWindow()
    window.resize(1200, 820)
    stale_window.resize(1200, 820)
    window._set_context(context, "Open")
    stale_window._set_context(stale, "Open")
    window.show()
    stale_window.show()
    dialogs = []
    evidence = {"complete": False, "driver": "Offscreen Qt actions/widgets, not physical mouse control",
                "language": args.language, "cells": context.adata.n_obs}

    def save():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    def wait(worker, pending):
        loop, timer = QEventLoop(), QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        worker.finished.connect(loop.quit)
        if worker.isRunning():
            timer.start(180000)
            loop.exec()
        timer.stop()
        app.processEvents()
        assert not pending(), "Operation timed out"

    save()
    try:
        with patch.object(QInputDialog, "getText", lambda *a, **k: ("Marker alternative", True)), \
                patch.object(QMessageBox, "critical", lambda parent, title, text: dialogs.append(text)), \
                patch.object(QMessageBox, "warning", lambda parent, title, text: dialogs.append(text)):
            window._pages["home"]._branch_menu.menu().actions()[0].trigger()
            wait(window._branch_worker, lambda: window._branch_worker is not None)
            branch = window.context.active_branch
            assert branch != "main" and not dialogs
            assert len(list((project / "checkpoints").glob("*.h5ad"))) == 1
            before = fingerprint(parent_output)
            manifest = (project / "project.scatelier").read_bytes()
            stale_window._navigate_to_page("s09_markers")
            app.processEvents()
            QTest.mouseClick(stale_window._progress_panel._run_btn, Qt.LeftButton)
            wait(stale_window._worker, lambda: stale_window._worker is not None)
            assert len(dialogs) == 1, dialogs
            assert stale_window._progress_panel._status_label.text() == i18n.t("Failed")
            assert fingerprint(parent_output) == before
            assert (project / "project.scatelier").read_bytes() == manifest
            stale_window.grab().save(str(output / "stale_operation_rejected.png"))
            evidence["stale_attempt"] = {"message": dialogs.pop(), "outputs_unchanged": True,
                                         "manifest_unchanged": True, "failed_progress_retained": True}
            stale_window.close()

            window._navigate_to_page("s09_markers")
            window._pages["s09_markers"]._param_editor.set_values({"min_pct": .8, "logfc_threshold": 1.0})
            app.processEvents()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            wait(window._worker, lambda: window._worker is not None)
            assert not dialogs, dialogs
            child = window.context
            assert child.is_complete("s09_markers")
            child_marker = Path(child.step_results["s09_markers"]["artifacts"]["marker_csv"])
            assert sha256(child_marker) != parent_hash
            assert fingerprint(parent_output) == before
            evidence["branch"] = {"id": branch, "marker_rows": child.step_results["s09_markers"]["metrics"]["n_markers"],
                                  "marker_sha256": sha256(child_marker), "parent_marker_sha256": parent_hash,
                                  "parent_outputs_unchanged": True}
            window.grab().save(str(output / "branch_marker_rerun.png"))
            checkpoints = set((project / "checkpoints").glob("*.h5ad"))
            window._navigate_to_page("s19_export")
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            wait(window._worker, lambda: window._worker is not None)
            assert not dialogs, dialogs
            archive = Path(child.step_results["s19_export"]["artifacts"]["archive"])
            with zipfile.ZipFile(archive) as bundle:
                assert bundle.testzip() is None
                assert bundle.read("results/09-markers/all_markers.csv") == child_marker.read_bytes()
                snapshot = json.loads(bundle.read("project_snapshot.json"))
                assert snapshot["active_branch"] == branch
                assert snapshot["params"]["s09_markers"]["min_pct"] == .8
            assert set((project / "checkpoints").glob("*.h5ad")) == checkpoints
            evidence["branch_export_bound_to_rerun"] = True

            window._navigate_to_page("home")
            selector = window._pages["home"]._branch_selector
            selector.setCurrentIndex(selector.findData("main"))
            wait(window._branch_worker, lambda: window._branch_worker is not None)
            assert not dialogs, dialogs
            assert window.context.active_branch == "main"
            assert window.context.params["s09_markers"]["min_pct"] == parent_min_pct
            assert sha256(parent_marker) == parent_hash
            window.grab().save(str(output / "parent_restored.png"))
            evidence.update(parent_restored=True, checkpoint_count=len(checkpoints), source_project_unchanged=fingerprint(source) == original)
            assert evidence["source_project_unchanged"]
            evidence["complete"] = True
    except Exception as exc:
        evidence["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        for view in (window, stale_window):
            for worker in view._active_workers():
                if hasattr(worker, "request_stop"):
                    worker.request_stop()
                worker.wait()
            view.close()
            view.deleteLater()
        app.processEvents()
        save()
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
