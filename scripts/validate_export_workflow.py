"""Validate real-data result export through native Qt controls, not physical mouse use."""

import argparse
import copy
import json
from pathlib import Path
import shutil
import time
import zipfile
from unittest.mock import patch

import numpy as np
import pandas as pd
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


def clone_project(source, folder):
    """Copy lightweight results only, leaving source matrices/checkpoints read-only."""
    context = AnalysisContext.from_dict(copy.deepcopy(source.to_dict()))
    old_output, new_output = Path(source.output_dir), folder / "outputs"
    context.project_dir, context.output_dir = str(folder), str(new_output)
    context.revision, context.active_branch, context.branches = "", "main", {}
    context.adata = source.adata
    context.checkpoint_paths = {key: str(source.checkpoint_path(key)) for key in source.checkpoint_paths}
    if context.browse_overlay:
        context.browse_overlay = str(source._resolve_checkpoint(context.browse_overlay))

    def rebase(value):
        if isinstance(value, dict):
            return {key: rebase(item) for key, item in value.items()}
        if isinstance(value, list):
            return [rebase(item) for item in value]
        if isinstance(value, str) and Path(value).is_absolute() and Path(value).is_relative_to(old_output):
            return str(new_output / Path(value).relative_to(old_output))
        return value

    context.step_results = rebase(context.step_results)
    context.params.pop("s19_export", None)
    shutil.copytree(old_output, new_output, ignore=shutil.ignore_patterns("19-export"))
    context.save_project_file()
    return context


def check_bundle(context):
    summary = context.step_results["s19_export"]
    artifacts = summary["artifacts"]
    folder = Path(artifacts["output_dir"])
    manifest = json.loads((folder / "result_manifest.json").read_text())
    assert manifest["branch_id"] == context.active_branch
    assert not manifest["expression_matrices_included"]
    with zipfile.ZipFile(artifacts["archive"]) as archive:
        assert archive.testzip() is None
        assert not any(name.endswith((".h5", ".h5ad", ".mtx", ".npz")) for name in archive.namelist())
        for item in manifest["files"]:
            assert sha256(folder / item["path"]) == item["sha256"]
            assert archive.read(item["path"]) == (folder / item["path"]).read_bytes()
            if "source" in item:
                assert sha256(Path(context.output_dir) / item["source"]) == item.get("source_sha256", item["sha256"])
    cells = pd.read_csv(folder / "metadata/cells.csv", index_col=0, dtype=str, keep_default_na=False)
    features = pd.read_csv(folder / "metadata/features.csv", index_col=0, dtype=str, keep_default_na=False)
    assert cells.index.astype(str).tolist() == context.adata.obs_names.astype(str).tolist()
    assert features.index.astype(str).tolist() == context.adata.var_names.astype(str).tolist()
    for column in ("interactive_cell_type", "leiden", "lineage_final"):
        if column in context.adata.obs:
            original = context.adata.obs[column].astype(object)
            assert cells[column].tolist() == original.where(original.notna(), "").astype(str).tolist()
    for key in context.adata.obsm:
        if key.lower().startswith(("x_umap", "x_tsne")):
            values = np.asarray(context.adata.obsm[key])
            if values.ndim == 2 and 2 <= values.shape[1] <= 3:
                np.testing.assert_allclose(pd.read_csv(folder / "metadata" / f"{key}.csv", index_col=0).to_numpy(), values, rtol=1e-6, atol=1e-7)
    return manifest, folder


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--small-project", required=True)
    parser.add_argument("--large-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh validation folder.")
    root.mkdir(parents=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    evidence = {"driver": "Native Qt event automation, not physical mouse control", "cases": []}
    sources, hashes, errors = [], {}, []
    timer = QTimer()

    def close_unexpected_dialog():
        dialog = app.activeModalWidget()
        if isinstance(dialog, QMessageBox):
            errors.append(dialog.text())
            dialog.accept()
    timer.timeout.connect(close_unexpected_dialog)
    timer.start(50)

    def settle(seconds=.2):
        until = time.monotonic() + seconds
        while time.monotonic() < until:
            app.processEvents()
            time.sleep(.01)

    def run_export(window, label):
        context = window.context
        window._navigate_to_page("s19_export")
        page = window._pages["s19_export"]
        settle()
        assert not page._param_editor._advanced_toggle.isChecked()
        checkpoints = copy.deepcopy(context.checkpoint_paths)
        started = time.perf_counter()
        QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
        assert window._worker is not None, "Run did not start"
        deadline = time.monotonic() + 120
        while window._worker is not None and time.monotonic() < deadline:
            settle(.02)
        assert window._worker is None and not errors, errors
        assert context.is_complete("s19_export"), context.step_results.get("s19_export")
        assert context.checkpoint_paths == checkpoints, "Export duplicated or replaced a matrix checkpoint"
        manifest, folder = check_bundle(context)
        text = page._workspace.result_summary
        assert i18n.t("Open Export Folder") in text.toPlainText()
        # Inspect the local link without opening Finder during automated validation.
        cursor = text.document().find(i18n.t("Open Export Folder"))
        assert not cursor.isNull()
        cursor.setPosition(cursor.selectionStart() + 2)
        text.setTextCursor(cursor)
        text.ensureCursorVisible()
        settle()
        point = text.cursorRect().center()
        url = text.anchorAt(point)
        assert url.startswith("file:") and folder.name in url
        links = []
        assert not text.openLinks() and not text.openExternalLinks()
        with patch.object(QDesktopServices, "openUrl", lambda url: links.append(url) or True):
            QTest.mouseClick(text.viewport(), Qt.LeftButton, pos=point)
            settle()
        assert links and links[0].isLocalFile()
        window.grab().save(str(root / f"{label}.png"))
        window.resize(1000, 740)
        settle()
        assert window._progress_panel._run_btn.isVisible()
        assert page._param_editor.horizontalScrollBar().maximum() == 0
        window.grab().save(str(root / f"{label}_compact.png"))
        window.resize(1240, 900)
        record = {"case": label, "cells": context.adata.n_obs, "features": context.adata.n_vars,
                  "branch": context.active_branch, "seconds": round(time.perf_counter() - started, 3),
                  "result_files": sum("module_id" in item for item in manifest["files"]),
                  "payload_files": len(manifest["files"]), "issues": manifest["issues"],
                  "archive_bytes": Path(context.step_results["s19_export"]["artifacts"]["archive"]).stat().st_size,
                  "metadata_matches": True, "zip_and_checksums_match": True, "folder_link_clicked": True,
                  "matrix_checkpoint_unchanged": True}
        evidence["cases"].append(record)
        print(json.dumps(record), flush=True)
        return folder

    try:
        for language, source_path in (("zh", args.small_project), ("en", args.large_project)):
            source = AnalysisContext.load_project_file(source_path)
            sources.append(source)
            paths = [Path(source_path) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
            if source.browse_source:
                paths.append(Path(source.browse_source))
            hashes.update({str(path): sha256(path) for path in paths})
            context = clone_project(source, root / language)
            if getattr(context.adata, "isbacked", False):
                context.adata.X = None
                context.adata.layers = None
                context.adata.raw = None
            i18n._current_language = language
            window = MainWindow()
            window.resize(1240, 900)
            window._set_context(context, "Export validation")
            window.show()
            first = run_export(window, f"{language}_main")
            archive_hash = sha256(first / "analysis_bundle.zip")
            if language == "zh":
                context.create_branch("Export validation branch")
                window._set_context(context, "Export validation branch")
                run_export(window, "zh_branch")
                assert sha256(first / "analysis_bundle.zip") == archive_hash
            window.close()
            window.deleteLater()
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s19_export")
            assert Path(restored.step_results["s19_export"]["artifacts"]["archive"]).is_file()
            if getattr(restored.adata, "isbacked", False):
                restored.adata.close()
            evidence["cases"][-1]["project_reopen_restores_export"] = True
        assert not errors, errors
        assert all(sha256(path) == value for path, value in hashes.items())
        evidence.update(source_hashes=hashes, source_files_unchanged=True, expression_matrix_access_blocked_in_large_case=True)
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
        print(json.dumps(evidence), flush=True)
    finally:
        timer.stop()
        for source in sources:
            if getattr(source.adata, "isbacked", False):
                source.adata.close()


if __name__ == "__main__":
    main()
