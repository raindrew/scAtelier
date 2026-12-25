"""Real PNST marker/annotation checks using native Qt events and separate projects."""

import argparse
import copy
import hashlib
import json
from pathlib import Path
import time

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from PySide6.QtCore import Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.engine.shared.annotation_state import annotation_names, cluster_basis, markers_are_current
from scatelier.gui.main_window import MainWindow
from scatelier.gui.pages.cell_explorer import CLUSTER_COLUMNS


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def settle(app, seconds=.2):
    until = time.monotonic() + seconds
    while time.monotonic() < until:
        app.processEvents()
        time.sleep(.01)


def validate_layout(project, root):
    """Recheck saved results without new matrix checkpoints or rerunning statistics."""
    manifest = Path(project) / "project.scatelier"
    before = sha256(manifest)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    evidence = []
    for language in ("zh", "en"):
        i18n._current_language = language
        context = AnalysisContext.load_project_file(project)
        window = MainWindow()
        window._set_context(context, "Layout validation")
        window._navigate_to_page("s10_annotation")
        window.show()
        annotation = window._pages["s10_annotation"]
        annotation._open_cell_explorer()
        page, dialog = annotation._cell_explorer_widget, annotation._browser_dialog
        dialog.resize(1200, 800)
        page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(page._unique_clusters[0]))
        settle(app, .4)
        assert dialog.height() == 800 and page._canvas.height() >= 300
        assert page._right_scroll.horizontalScrollBar().maximum() == 0
        assert page._express_hint.isHidden() and page._named_list.height() == 110
        assert np.asarray(page._canvas.buffer_rgba()).std() > 1
        page.grab().save(str(root / "gui" / f"{language}_layout.png"))
        bar = page._right_scroll.verticalScrollBar()
        bar.setValue(bar.maximum())
        settle(app)
        page.grab().save(str(root / "gui" / f"{language}_bottom_controls.png"))
        evidence.append({"language": language, "dialog_height": dialog.height(),
                         "canvas_height": page._canvas.height(), "vertical_scroll_max": bar.maximum(),
                         "horizontal_scroll_max": 0, "nonblank": True})
        dialog.close()
        window.close()
        window.deleteLater()
        settle(app)
    assert sha256(manifest) == before
    payload = {"driver": "Native Qt event simulation, not physical mouse control",
               "project_manifest_unchanged": True, "cases": evidence}
    (root / "layout_validation.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps(payload), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--backed-project")
    parser.add_argument("--layout-only", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if not args.layout_only and not args.backed_project:
        parser.error("--backed-project is required for analysis validation")
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh output folder; existing validation projects are never overwritten.")
    root.mkdir(parents=True)
    images = root / "gui"
    images.mkdir()
    if args.layout_only:
        validate_layout(args.source_project, root)
        return
    source = AnalysisContext.load_project_file(args.source_project)
    files = [Path(args.source_project) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
    hashes = {str(path): sha256(path) for path in files}
    project = root / "project"
    context = AnalysisContext(project_dir=str(project), project_name="PNST annotation reliability",
        output_dir=str(project / "outputs"), adata=source.adata,
        completed_steps=set(source.completed_steps), params=copy.deepcopy(source.params))
    context.commit_result("s08_clustering", StepResult.ok(adata=source.adata, messages=["Imported previously validated BBKNN clustering."]))
    evidence = {"driver": "Native Qt event simulation, not physical mouse control", "cells": source.adata.n_obs,
                "genes": source.adata.n_vars, "source_hashes_before": hashes, "cases": []}
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    dialogs, errors = [], []
    expected_error = {"text": None, "filename": "unexpected"}
    timer = QTimer()

    def handle_dialog():
        dialog = app.activeModalWidget()
        if not isinstance(dialog, QMessageBox):
            return
        message = dialog.text()
        if expected_error["text"] and expected_error["text"] in message:
            dialogs.append(message)
            dialog.grab().save(str(images / f"{expected_error['filename']}.png"))
        else:
            errors.append(message)
        dialog.accept()

    timer.timeout.connect(handle_dialog)
    timer.start(50)

    def run_step(window, module_id, params):
        window._navigate_to_page(module_id)
        window._pages[module_id]._param_editor.set_values(params)
        started = time.perf_counter()
        QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
        deadline = time.monotonic() + 180
        while window._worker is not None and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(.02)
        settle(app)
        assert window._worker is None and not errors, errors
        assert window.context.is_complete(module_id)
        return time.perf_counter() - started

    def open_browser(window):
        window._navigate_to_page("s10_annotation")
        annotation = window._pages["s10_annotation"]
        annotation._open_cell_explorer()
        settle(app)
        return annotation._cell_explorer_widget, annotation._browser_dialog

    i18n._current_language = "zh"
    window = MainWindow()
    window.resize(1400, 900)
    window._set_context(context, "Validation")
    window.show()
    seconds = run_step(window, "s09_markers", {"max_marker_genes": 2000, "padj_threshold": .05})
    ranked = pd.read_csv(Path(context.output_dir) / "09-markers/ranked_markers.csv")
    tested = context.adata.var_names.isin(ranked.names)
    reference = anndata.AnnData(context.adata.layers["lognorm"][:, tested],
        obs=context.adata.obs[["leiden"]].copy(), var=context.adata.var.loc[tested].copy())
    if "log1p" in context.adata.uns:
        reference.uns["log1p"] = copy.deepcopy(context.adata.uns["log1p"])
    sc.tl.rank_genes_groups(reference, groupby="leiden", method="wilcoxon", use_raw=False,
        tie_correct=True, pts=True, rankby_abs=False, corr_method="benjamini-hochberg")
    direct = sc.get.rank_genes_groups_df(reference, group=None)
    for column in ("scores", "logfoldchanges", "pvals", "pvals_adj"):
        np.testing.assert_allclose(ranked[column], direct[column], rtol=1e-5, atol=1e-12)
    filtered = pd.read_csv(Path(context.output_dir) / "09-markers/all_markers.csv")
    assert filtered.pvals_adj.le(.05).all()
    case = {"language": "zh", "marker_seconds": seconds, "tested_genes": int(tested.sum()),
            "significant_markers": len(filtered), "direct_scanpy_agreement": True}
    page, dialog = open_browser(window)
    selected = page._unique_clusters[0]
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(selected))
    assert "padj=" in page._marker_table.text(), page._marker_table.text()
    original_basis = cluster_basis(context.adata, "leiden")
    checkpoint = dict(context.checkpoint_paths)
    page._cluster_name_input.setText("Validation reviewed cluster")
    QTest.mouseClick(page._assign_btn, Qt.LeftButton)
    assert context.checkpoint_paths == checkpoint
    assert page._cluster_names == {selected: "Validation reviewed cluster"}
    assert context.adata.obs.scatelier_cell_type.eq("Unknown").any()
    settle(app)
    page.grab().save(str(images / "zh_reviewed_annotation.png"))
    case["name_saved_without_matrix_copy"] = True
    dialog.close()
    reopened = AnalysisContext.load_project_file(str(project))
    assert annotation_names(reopened.adata, reopened.plugin_data, "leiden")[0] == page._cluster_names
    assert markers_are_current(reopened.adata, "leiden")
    case["memory_restart_restores_names_and_markers"] = True
    window._set_context(reopened, "Reopened")
    page, dialog = open_browser(window)
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(selected))
    external = AnalysisContext.load_project_file(str(project))
    external.project_name = "Updated by another window"
    external.save_project_file()
    expected_error.update(text="another window", filename="zh_stale_write_blocked")
    before_names = dict(page._cluster_names)
    page._cluster_name_input.setText("Must not overwrite")
    QTest.mouseClick(page._assign_btn, Qt.LeftButton)
    settle(app)
    assert dialogs and page._cluster_names == before_names
    assert "Must not overwrite" not in set(reopened.adata.obs.scatelier_cell_type)
    case["stale_write_rolls_back_ui_and_metadata"] = True
    expected_error["text"] = None
    dialog.close()
    window.close()
    window.deleteLater()
    settle(app)
    evidence["cases"].append(case)

    i18n._current_language = "en"
    context = AnalysisContext.load_project_file(str(project))
    branch = context.create_branch("Reclustered validation")
    window = MainWindow()
    window.resize(1400, 900)
    window._set_context(context, "Alternative")
    window.show()
    seconds = run_step(window, "s08_clustering", {"leiden_resolution": .4})
    assert cluster_basis(context.adata, "leiden") != original_basis
    assert "scatelier_cell_type" not in context.adata.obs
    assert not context.is_complete("s09_markers")
    page, dialog = open_browser(window)
    assert not page._cluster_names and page._annotation_notice
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(page._unique_clusters[0]))
    assert "current grouping" in page._marker_table.text()
    page.grab().save(str(images / "en_reclustered_names_withheld.png"))
    dialog.close()
    marker_seconds = run_step(window, "s09_markers", {"max_marker_genes": 2000, "padj_threshold": .05})
    page, dialog = open_browser(window)
    new_cluster = page._unique_clusters[0]
    page._cluster_dropdown.setCurrentIndex(page._cluster_dropdown.findData(new_cluster))
    assert "padj=" in page._marker_table.text()
    page._cluster_name_input.setText("Validation new grouping")
    QTest.mouseClick(page._assign_btn, Qt.LeftButton)
    settle(app)
    page.grab().save(str(images / "en_reviewed_annotation.png"))
    case = {"language": "en", "clustering_seconds": seconds, "marker_seconds": marker_seconds,
            "clusters": len(page._unique_clusters), "old_names_not_applied": True,
            "old_markers_not_shown": True, "new_markers_visible_after_rerun": True}
    original = AnalysisContext.load_project_file(str(project), "main")
    alternative = AnalysisContext.load_project_file(str(project), branch)
    assert annotation_names(original.adata, original.plugin_data, "leiden")[0] == {selected: "Validation reviewed cluster"}
    assert annotation_names(alternative.adata, alternative.plugin_data, "leiden")[0] == {new_cluster: "Validation new grouping"}
    case["branches_restore_independent_reviewed_names"] = True
    evidence["cases"].append(case)
    dialog.close()
    timer.stop()
    window.close()
    window.deleteLater()
    settle(app)
    assert not errors, errors

    full = AnalysisContext.load_project_file(args.backed_project)
    assert getattr(full.adata, "isbacked", False)
    input_file = Path(full.adata.filename)
    full_hash = sha256(input_file)
    key = next(key for key in CLUSTER_COLUMNS if key in full.adata.obs)
    large = AnalysisContext(project_dir=str(root / "backed"), output_dir=str(root / "backed/outputs"),
        adata=full.adata, params=copy.deepcopy(full.params))
    large.save_checkpoint("loaded")
    large.save_project_file()
    checkpoint = dict(large.checkpoint_paths)
    started = time.perf_counter()
    basis = cluster_basis(large.adata, key)
    label = str(large.adata.obs[key].dropna().iloc[0])
    large.assign_cluster_name(key, label, "Validation read-only label", basis)
    duration = time.perf_counter() - started
    assert large.checkpoint_paths == checkpoint and large.adata.cache_stats["source_reads"] == 0
    restored = AnalysisContext.load_project_file(large.project_dir)
    assert annotation_names(restored.adata, restored.plugin_data, key)[0] == {label: "Validation read-only label"}
    evidence["backed"] = {"cells": large.adata.n_obs, "genes": large.adata.n_vars,
        "annotation_seconds": duration, "source_reads": 0, "no_new_matrix_checkpoint": True,
        "restart_restores_names": True, "input_sha256": full_hash}
    restored.adata.close()
    large.adata.close()
    assert sha256(input_file) == full_hash
    evidence["source_hashes_after"] = {str(path): sha256(path) for path in files}
    assert evidence["source_hashes_after"] == hashes
    evidence["source_files_unchanged"] = True
    (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
