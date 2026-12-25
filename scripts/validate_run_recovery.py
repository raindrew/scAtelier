"""Real PBMC reruns, injected failure/process exit, recovery and export through Qt."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from unittest.mock import patch
import zipfile

import numpy as np
from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox
from scipy import sparse

from scatelier.engine.context import AnalysisContext
from scatelier.engine.registry import get_module
from scatelier.engine.shared import i18n
from scatelier.gui.app import MainWindow, create_app


def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fingerprint(root):
    return {path.relative_to(root).as_posix(): sha(path) for path in sorted(root.rglob("*")) if path.is_file()}


def expression_hash(data):
    digest = hashlib.sha256()
    arrays = (data.X.data, data.X.indices, data.X.indptr) if sparse.issparse(data.X) else (np.asarray(data.X),)
    for array in arrays:
        digest.update(array.tobytes())
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    args = parser.parse_args()
    source, output = Path(args.source_project).resolve(), Path(args.output).resolve()
    if output.is_relative_to(source) or any(path.is_symlink() for path in source.rglob("*")):
        raise ValueError("Use an independent fresh output and a source without symlinks.")
    before = fingerprint(source)
    output.mkdir(parents=True, exist_ok=False)
    project = output / "project"
    shutil.copytree(source, project)
    context = AnalysisContext.load_project_file(str(project))
    context.save_project_file()
    app = create_app()
    i18n._current_language = args.language
    window = MainWindow()
    window.resize(1200, 820)
    window._set_context(context, "Open")
    window.show()
    errors = []
    evidence = {"complete": False, "language": args.language, "cells": context.adata.n_obs,
                "driver": "Offscreen Qt widgets, not physical mouse control", "steps": []}

    def save():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    def run(module_id, params, failing=False):
        window._navigate_to_page(module_id)
        window._pages[module_id]._param_editor.set_values(params)
        app.processEvents()
        QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
        worker = window._worker
        assert worker is not None, errors
        loop, timer = QEventLoop(), QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        worker.finished.connect(loop.quit)
        if worker.isRunning():
            timer.start(180000)
            loop.exec()
        timer.stop()
        app.processEvents()
        assert window._worker is None
        assert bool(errors) == failing, errors
        errors.clear()
        ctx = window.context
        evidence["steps"].append({"module": module_id, "attempt": dict(ctx.latest_attempt(module_id))})
        save()
        return ctx.step_results[module_id]

    save()
    try:
        with patch.object(QMessageBox, "critical", lambda parent, title, text: errors.append(text)), \
                patch.object(QMessageBox, "warning", lambda parent, title, text: errors.append(text)):
            a = run("s09_markers", {"min_pct": .25})
            first = Path(a["artifacts"]["marker_csv"])
            first_hash = sha(first)
            b = run("s09_markers", {"min_pct": .8})
            current = Path(b["artifacts"]["marker_csv"])
            current_hash = sha(current)
            assert current != first and sha(first) == first_hash
            baseline_data = expression_hash(window.context.adata)
            window.grab().save(str(output / "isolated_success.png"))
            module = get_module("s09_markers")
            original = module.run

            def failed_backend(**kwargs):
                original(**kwargs)
                data = kwargs["adata"]
                if sparse.issparse(data.X):
                    data.X.data[:] = 0
                else:
                    data.X[:] = 0
                raise RuntimeError("Injected failure after writing real marker outputs")

            with patch.object(module, "run", failed_backend):
                failed = run("s09_markers", {"min_pct": .95}, failing=True)
            assert failed["metrics"]["analysis_run_id"] == b["metrics"]["analysis_run_id"]
            assert expression_hash(window.context.adata) == baseline_data
            assert sha(first) == first_hash and sha(current) == current_hash
            assert window.context.is_complete("s08_clustering") and window.context.is_complete("s09_markers")
            assert window._progress_panel._status_label.text() == i18n.t("Failed")
            notice = i18n.t("The latest attempt failed. Showing the previous saved result.")
            assert notice in window._pages["s09_markers"]._workspace.result_summary.toPlainText()
            window.grab().save(str(output / "failed_attempt_retained_result.png"))
            evidence.update(failed_rerun_restored_expression=True, previous_output_files_unchanged=True,
                            failed_progress_retained=True)
            script = """
import os, sys
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s09_markers import S09MarkerGenes
class Exit(S09MarkerGenes):
    def run(self, **kwargs):
        super().run(**kwargs)
        os._exit(81)
AnalysisContext.load_project_file(sys.argv[1]).execute_module(Exit(), {'min_pct': .95})
"""
            manifest = (project / "project.scatelier").read_bytes()
            child = subprocess.run([sys.executable, "-c", script, str(project)], env=os.environ.copy(),
                                   capture_output=True, text=True, timeout=90)
            assert child.returncode == 81, child.stderr
            assert (project / "project.scatelier").read_bytes() == manifest
            recovered = AnalysisContext.load_project_file(str(project))
            assert recovered.latest_attempt("s09_markers")["status"] == "interrupted"
            assert expression_hash(recovered.adata) == baseline_data
            assert Path(recovered.step_results["s09_markers"]["artifacts"]["marker_csv"]) == current
            window._set_context(recovered, "Reopen")
            window._navigate_to_page("s09_markers")
            app.processEvents()
            assert window._progress_panel._status_label.text() == i18n.t("Failed")
            window.grab().save(str(output / "interrupted_attempt_recovered.png"))
            exported = run("s19_export", {})
            with zipfile.ZipFile(exported["artifacts"]["archive"]) as bundle:
                assert bundle.read("results/09-markers/all_markers.csv") == current.read_bytes()
                assert bundle.testzip() is None
            evidence.update(process_exit_recovery=True, export_contains_last_committed_markers=True,
                            source_project_unchanged=fingerprint(source) == before, complete=True)
            assert evidence["source_project_unchanged"]
    except Exception as exc:
        evidence["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        for worker in window._active_workers():
            worker.wait()
        window.close()
        window.deleteLater()
        app.processEvents()
        save()
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
