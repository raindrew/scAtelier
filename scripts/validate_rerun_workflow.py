"""Exercise real-data reruns, stale-state cleanup, persistence and export via Qt."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from unittest.mock import patch
import zipfile

import numpy as np
import pandas as pd
from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.gui.app import MainWindow, create_app


def fingerprint(directory):
    result = {}
    for path in sorted(directory.rglob("*")):
        if path.is_file():
            with path.open("rb") as handle:
                result[path.relative_to(directory).as_posix()] = hashlib.file_digest(handle, "sha256").hexdigest()
    return result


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
    context = AnalysisContext.load_project_file(str(project))
    context.save_project_file()
    app = create_app()
    i18n._current_language = args.language
    window = MainWindow()
    window.resize(1200, 820)
    window._set_context(context, "Open")
    window.show()
    old_pca = context.adata.obsm["X_pca"].copy()
    reviewed = str(context.adata.obs.leiden.iloc[0])
    context.assign_cluster_name("leiden", reviewed, "Reviewed validation cluster", cluster_basis(context.adata, "leiden"))
    dialogs = []
    evidence = {"complete": False, "language": args.language, "cells": context.adata.n_obs,
                "driver": "Offscreen Qt actions/widgets, not physical mouse control", "steps": []}

    def save():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    def run(module_id, params, capture=""):
        window._navigate_to_page(module_id)
        window._pages[module_id]._param_editor.set_values(params)
        app.processEvents()
        QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
        worker = window._worker
        assert worker is not None, (module_id, dialogs)
        loop, timer = QEventLoop(), QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        worker.finished.connect(loop.quit)
        if worker.isRunning():
            timer.start(240000)
            loop.exec()
        timer.stop()
        app.processEvents()
        assert window._worker is None, f"Timed out: {module_id}"
        assert not dialogs, dialogs
        result = window.context.step_results[module_id]
        assert result["success"], result
        evidence["steps"].append({"module": module_id, "status": result["status"],
                                  "params": result["params"], "metrics": result["metrics"]})
        if capture:
            window.grab().save(str(output / f"{capture}.png"))
        save()
        return result

    def check_invalidated():
        data = window.context.adata
        assert not {"X_pca", "X_harmony", "X_umap", "X_tsne"} & set(data.obsm)
        assert "connectivities" not in data.obsp
        assert "leiden" not in data.obs and "cell_type" not in data.obs
        assert "rank_genes_groups" not in data.uns and "scatelier_batch" not in data.uns
        assert not window.context.is_complete("s08_clustering")
        assert not window.context.is_complete("s10_annotation")
        window._navigate_to_page("s10_annotation")
        app.processEvents()
        page = window._pages["s10_annotation"]
        assert not page._workspace.result_summary.toPlainText()
        assert not page._cell_explorer_btn.isEnabled()

    save()
    try:
        with patch.object(QMessageBox, "critical", lambda parent, title, text: dialogs.append(text)), \
                patch.object(QMessageBox, "warning", lambda parent, title, text: dialogs.append(text)):
            run("s05_normalize", {"target_sum": 20000., "n_hvg": 1000}, "normalization_rerun")
            check_invalidated()
            window.grab().save(str(output / "stale_annotation_disabled.png"))
            evidence["normalization_cleared_old_graph_and_labels"] = True
            assert window.context.plugin_data["interactive_annotations"]["leiden"][reviewed] == "Reviewed validation cluster"
            reloaded = AnalysisContext.load_project_file(str(project))
            window._set_context(reloaded, "Reopen")
            check_invalidated()
            evidence["cleanup_persisted_on_reopen"] = True
            exported = run("s19_export", {})
            with zipfile.ZipFile(exported["artifacts"]["archive"]) as bundle:
                assert not any("umap" in key.lower() or "/09-markers/" in key for key in bundle.namelist())
                cells = pd.read_csv(bundle.open("metadata/cells.csv"), index_col=0)
                assert "cell_type" not in cells and "leiden" not in cells
            evidence["export_excluded_invalidated_results"] = True
            run("s07_batch", {"batch_enabled": False})
            run("s08_clustering", {"n_pcs": 45, "leiden_resolution": .9}, "new_clustering")
            assert window.context.adata.obsm["X_pca"].shape[1] == 45
            assert not np.allclose(window.context.adata.obsm["X_pca"][:, :old_pca.shape[1]], old_pca)
            run("s09_markers", {})
            run("s10_annotation", {"method": "score_cluster"}, "new_annotation")
            run("s06_cell_cycle", {"regress_mt": True, "regress_cc": False}, "cell_cycle_rerun")
            check_invalidated()
            assert "regressed" in window.context.adata.layers
            evidence["regression_invalidated_graph_and_labels"] = True
            run("s07_batch", {"batch_enabled": False})
            run("s08_clustering", {"n_pcs": 30, "leiden_resolution": .5})
            run("s09_markers", {})
            run("s10_annotation", {"method": "score_cluster"})
            run("s19_export", {}, "final_export")
            final = AnalysisContext.load_project_file(str(project))
            assert final.is_complete("s10_annotation") and final.is_complete("s19_export")
            assert final.adata.n_obs == evidence["cells"]
            assert final.adata.uns["scatelier_marker_basis"] == cluster_basis(final.adata, "leiden")
            evidence.update(final_clusters=int(final.adata.obs.leiden.nunique()),
                            final_marker_rows=final.step_results["s09_markers"]["metrics"]["n_markers"],
                            source_project_unchanged=fingerprint(source) == original)
            assert evidence["source_project_unchanged"]
            evidence["complete"] = True
    except Exception as exc:
        evidence["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        for worker in window._active_workers():
            if hasattr(worker, "request_stop"):
                worker.request_stop()
            worker.wait()
        window.close()
        window.deleteLater()
        app.processEvents()
        save()
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
