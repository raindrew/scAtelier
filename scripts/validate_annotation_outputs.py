"""Real PBMC advanced outputs are invalidated by a reviewed name edit via Qt.

Labels and the trajectory root are technical test choices, not biological claims.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from unittest.mock import patch
import zipfile

import pandas as pd
from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.app import MainWindow, create_app


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fingerprint(directory):
    return {path.relative_to(directory).as_posix(): sha(path)
            for path in sorted(directory.rglob("*")) if path.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    args = parser.parse_args()
    source, output = Path(args.source_project).resolve(), Path(args.output).resolve()
    if output.is_relative_to(source) or any(path.is_symlink() for path in source.rglob("*")):
        raise ValueError("Use an independent fresh output and a project without symlinks.")
    before = fingerprint(source)
    output.mkdir(parents=True, exist_ok=False)
    project = output / "project"
    shutil.copytree(source, project)
    context = AnalysisContext.load_project_file(str(project))
    context.save_project_file()
    population = str(context.adata.obs.cell_type.value_counts().index[0])
    app = create_app()
    i18n._current_language = args.language
    window = MainWindow()
    window.resize(1200, 820)
    window._set_context(context, "Open")
    window.show()
    dialogs = []
    evidence = {"complete": False, "language": args.language, "cells": context.adata.n_obs,
                "driver": "Offscreen Qt widgets, not physical mouse control", "steps": []}

    def save():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    def run(module_id, params):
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
        assert window._worker is None and not dialogs, dialogs
        result = window.context.step_results[module_id]
        assert result["success"], result
        evidence["steps"].append({"module": module_id, "params": result["params"],
                                  "status": result["status"], "metrics": result["metrics"]})
        save()
        return result

    def clean(data):
        assert "scatelier_subclusters" not in data.uns
        assert "scatelier_module_scoring" not in data.uns
        assert "trajectory" not in data.uns
        assert "cell_type_fine" not in data.obs and "dpt_pseudotime" not in data.obs
        assert not any(str(key).startswith("leiden_sub_") for key in data.obs)
        assert "X_umap" in data.obsm and "leiden" in data.obs

    save()
    try:
        with patch.object(QMessageBox, "critical", lambda parent, title, text: dialogs.append(text)), \
                patch.object(QMessageBox, "warning", lambda parent, title, text: dialogs.append(text)):
            run("s12_subcluster", {"annotation_col": "cell_type", "lineages": population,
                                    "n_hvg": 500, "n_pcs": 10, "n_neighbors": 10})
            run("s11_modules", {})
            run("s16_trajectory", {"method": "DPT", "annotation_col": "cell_type",
                                    "root_cell_id": str(context.adata.obs_names[0]), "n_genes_trend": 0})
            assert context.is_complete("s12_subcluster") and context.is_complete("s16_trajectory")
            score_columns = list(context.adata.uns["scatelier_module_scoring"]["score_columns"])
            checkpoint = context.checkpoint_path(context.latest_checkpoint_label())
            checkpoint_hash = sha(checkpoint)
            labels = context.adata.obs.leiden.copy()
            coordinates = context.adata.obsm["X_umap"].copy()
            window._navigate_to_page("s10_annotation")
            annotation = window._pages["s10_annotation"]
            app.processEvents()
            QTest.mouseClick(annotation._cell_explorer_btn, Qt.LeftButton)
            app.processEvents()
            browser = annotation._cell_explorer_widget
            selected = browser._unique_clusters[0]
            browser._cluster_dropdown.setCurrentIndex(browser._cluster_dropdown.findData(selected))
            browser._cluster_name_input.setText("Reviewed validation cluster")
            QTest.mouseClick(browser._assign_btn, Qt.LeftButton)
            app.processEvents()
            assert not dialogs, dialogs
            clean(context.adata)
            assert all(key not in context.adata.obs for key in score_columns)
            assert sha(checkpoint) == checkpoint_hash
            assert context.adata.obs.leiden.equals(labels)
            assert (context.adata.obsm["X_umap"] == coordinates).all()
            browser.grab().save(str(output / "reviewed_name.png"))
            annotation._browser_dialog.close()
            evidence.update(checkpoint_unchanged=True, current_clustering_preserved=True,
                            owned_advanced_fields_removed=True, scored_columns=len(score_columns))
            reopened = AnalysisContext.load_project_file(str(project))
            clean(reopened.adata)
            window._set_context(reopened, "Reopen")
            window._navigate_to_page("s12_subcluster")
            app.processEvents()
            assert not window._pages["s12_subcluster"]._workspace.result_summary.toPlainText()
            window.grab().save(str(output / "invalidated_subcluster.png"))
            result = run("s19_export", {})
            with zipfile.ZipFile(result["artifacts"]["archive"]) as bundle:
                cells = pd.read_csv(bundle.open("metadata/cells.csv"))
                assert "scatelier_cell_type" in cells
                assert "dpt_pseudotime" not in cells and "cell_type_fine" not in cells
                assert not any(key in cells for key in score_columns)
                assert not any(key.startswith(("results/11-", "results/12-", "results/16-")) for key in bundle.namelist())
            evidence.update(reopen_retains_invalidation=True, export_excludes_old_advanced_outputs=True,
                            source_project_unchanged=fingerprint(source) == before)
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
