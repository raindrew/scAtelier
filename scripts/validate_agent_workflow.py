"""Exercise assistant reruns through native Qt events on a separate real-data project."""

import argparse
import copy
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from PySide6.QtCore import Qt, QTimer, QSignalBlocker
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.agent import parse_agent_response
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh output folder; previous validation results are never overwritten.")
    root.mkdir(parents=True)
    screenshots = root / "gui"
    screenshots.mkdir()
    source = AnalysisContext.load_project_file(args.source_project)
    source_files = [Path(args.source_project) / "project.scatelier"]
    source_files.extend(source.checkpoint_path(label) for label in source.checkpoint_paths)
    before_hashes = {str(path): sha256(path) for path in source_files}
    project = root / "project"
    context = AnalysisContext(project_dir=str(project), project_name="Assistant PNST validation",
        output_dir=str(project / "outputs"), adata=source.adata,
        completed_steps=set(source.completed_steps), params=copy.deepcopy(source.params))
    context.params["s08_clustering"].update({"n_neighbors": 15, "umap_min_dist": .3, "random_seed": 0})
    context.save_checkpoint("imported")
    context.save_project_file()
    initial_expression = hashlib.sha256(context.adata.X.data.tobytes()).hexdigest()
    evidence = {"driver": "Native Qt event simulation, not physical mouse control",
                "llm_scope": "Offline simple commands and injected structured responses; no paid or online model call",
                "source_cells": context.adata.n_obs, "source_genes": context.adata.n_vars,
                "source_hashes_before": before_hashes, "cases": []}
    app = QApplication([])

    for language, resolution in (("zh", .8), ("en", .9)):
        i18n._current_language = language
        context = AnalysisContext.load_project_file(str(project))
        window = MainWindow()
        with QSignalBlocker(window._pages["home"]._llm_provider):
            window._pages["home"]._llm_provider.setCurrentText("offline")
        assert window._llm_settings()["provider"] == "offline"
        window.resize(1600, 950)
        window._set_context(context, "Assistant validation")
        window._navigate_to_page("s08_clustering")
        window._llm_panel.show()
        window.show()
        app.processEvents()
        case = {"language": language, "source_cells": context.adata.n_obs}
        confirmations, errors = [], []
        timer = QTimer()
        decision = {"button": QMessageBox.No, "filename": "cancel"}

        def handle_dialog():
            dialog = app.activeModalWidget()
            if not isinstance(dialog, QMessageBox):
                return
            if dialog.standardButtons() & QMessageBox.Yes:
                confirmations.append(dialog.text())
                dialog.grab().save(str(screenshots / f"{language}_{decision['filename']}_confirmation.png"))
                QTest.mouseClick(dialog.button(decision["button"]), Qt.LeftButton)
            else:
                errors.append(dialog.text())
                dialog.accept()

        timer.timeout.connect(handle_dialog)
        timer.start(50)

        def send(text):
            window._llm_panel._input.setText(text)
            QTest.mouseClick(window._llm_panel._send_btn, Qt.LeftButton)
            app.processEvents()

        command = "重新运行聚类" if language == "zh" else "Rerun clustering"
        revision = context.revision
        send("重新运行聚类，分辨率改为0.8" if language == "zh" else "Rerun clustering with resolution 0.8")
        assert not confirmations and window._agent_plan_worker is None
        assert revision == context.revision
        case["offline_constraints_not_silently_executed"] = True
        send(command)
        assert len(confirmations) == 1 and window._agent_plan_worker is None
        assert revision == context.revision
        case["cancel_preserves_revision"] = True

        def wait_for_plan():
            worker = window._agent_plan_worker
            assert worker is not None, "No analysis worker started"
            finished = []
            worker.plan_finished.connect(finished.append)
            deadline = time.monotonic() + 180
            while worker.isRunning() and time.monotonic() < deadline:
                app.processEvents()
                time.sleep(.02)
            app.processEvents()
            assert not worker.isRunning(), "Analysis timed out"
            assert finished and not errors, errors
            # A finished signal can precede the layout pass after logs collapse.
            settle_until = time.monotonic() + .2
            while time.monotonic() < settle_until:
                app.processEvents()
                time.sleep(.01)

        decision.update(button=QMessageBox.Yes, filename="override")
        started = time.perf_counter()
        response = parse_agent_response(json.dumps({"action": "execute_plan", "plan": [
            {"module": "s08_clustering", "params": {"leiden_resolution": resolution}, "reason": "Test an explicit parameter override."}
        ]}))
        window._handle_agent_response(response)
        wait_for_plan()
        expected = {"n_pcs": 30, "n_neighbors": 15, "umap_min_dist": .3, "random_seed": 0, "leiden_resolution": resolution}
        assert context.params["s08_clustering"] == expected
        assert window._pages["s08_clustering"].get_params()["leiden_resolution"] == resolution
        assert context.step_results["s08_clustering"]["metrics"]["neighbor_graph"] == "BBKNN"
        coordinates = context.adata.obsm["X_umap"].copy()
        labels = context.adata.obs.leiden.copy()
        checkpoint = dict(context.checkpoint_paths)
        decision["filename"] = "rerun"
        send(command)
        wait_for_plan()
        assert context.params["s08_clustering"] == expected
        assert window._pages["s08_clustering"].get_params()["leiden_resolution"] == resolution
        assert checkpoint != context.checkpoint_paths
        np.testing.assert_allclose(coordinates, context.adata.obsm["X_umap"], atol=1e-6)
        assert labels.equals(context.adata.obs.leiden)
        assert hashlib.sha256(context.adata.X.data.tobytes()).hexdigest() == initial_expression
        canvas = window._pages["s08_clustering"]._fig_viewer._canvas
        assert canvas.height() >= 180 and np.asarray(canvas.buffer_rgba()).std() > 1
        window.grab().save(str(screenshots / f"{language}_clustering_result.png"))
        case.update(clustering_seconds=time.perf_counter() - started, explicit_override=resolution,
                    saved_settings_reused=True, deterministic_rerun=True,
                    parameter_editor_matches_run=True,
                    n_clusters=int(context.adata.obs.leiden.nunique()), canvas_height=canvas.height())
        send_button = window._llm_panel._send_btn
        assert send_button.width() >= send_button.fontMetrics().horizontalAdvance(send_button.text()) + 42
        case["send_label_fits"] = True

        checkpoint = dict(context.checkpoint_paths)
        completed = set(context.completed_steps)
        window._navigate_to_page("s07_batch")
        page = window._pages["s07_batch"]
        QTest.mouseClick(page._mode_tabs, Qt.LeftButton, pos=page._mode_tabs.tabRect(1).center())
        decision["filename"] = "assessment"
        send("重新运行整合评估" if language == "zh" else "Rerun integration assessment")
        wait_for_plan()
        assert context.checkpoint_paths == checkpoint and completed <= context.completed_steps
        assert window._agent_plan_worker.plan_warnings
        assert window._progress_panel._status_label.text() == i18n.t("Completed with warnings")
        window.grab().save(str(screenshots / f"{language}_assessment_result.png"))
        case["readonly_assessment_preserves_checkpoint_and_steps"] = True
        restored = AnalysisContext.load_project_file(str(project))
        assert restored.params["s08_clustering"] == expected
        assert restored.is_complete("s07_assess") and restored.is_complete("s08_clustering")
        case["restart_restores_settings_and_results"] = True
        evidence["cases"].append(case)
        timer.stop()
        window.close()
        window.deleteLater()
        app.processEvents()

    evidence["source_hashes_after"] = {str(path): sha256(path) for path in source_files}
    assert evidence["source_hashes_after"] == before_hashes
    evidence["source_files_unchanged"] = True
    (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
