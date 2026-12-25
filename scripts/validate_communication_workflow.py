"""Real-data native communication checks; no claim of experimentally proven signaling."""

import argparse
import copy
import json
from pathlib import Path
import subprocess
import time

import anndata
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.rbridge.manager import RManager
from scatelier.engine.rbridge.environment import r_environment
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow
from validate_subcluster_workflow import save_layout


def replay_python(folder, options):
    cells = pd.read_csv(folder / "cell_selection.csv", index_col="cell_id", keep_default_na=False)
    cells = cells[cells.selected]
    expression = pd.read_csv(folder / "python_lr_expression.csv.gz", index_col="cell_id", float_precision="round_trip")
    cells = cells.loc[expression.index]
    observed = pd.read_csv(folder / "lr_permutation_results.csv")
    groups = sorted(cells.cell_type.unique())
    group_index = {key: index for index, key in enumerate(groups)}
    labels = cells.cell_type.to_numpy()
    matrix = expression.to_numpy()
    lig = expression.columns.get_indexer(observed.ligand)
    rec = expression.columns.get_indexer(observed.receptor)
    source = observed.source.map(group_index).to_numpy()
    target = observed.target.map(group_index).to_numpy()
    def means(grouping):
        return np.vstack([matrix[grouping == group].mean(axis=0) for group in groups])
    actual_means = means(labels)
    scores = actual_means[source, lig] * actual_means[target, rec]
    np.testing.assert_allclose(observed.coexpression_score, scores, atol=1e-12)
    strata = [np.flatnonzero(cells.block.to_numpy() == block) for block in sorted(cells.block.unique())] if options["blocked"] else [np.arange(len(labels))]
    rng, exceed = np.random.default_rng(options["permutation_seed"]), np.zeros(len(observed), dtype=int)
    for _ in range(options["n_permutations"]):
        shuffled = labels.copy()
        for indices in strata:
            shuffled[indices] = rng.permutation(labels[indices])
        null = means(shuffled)
        exceed += null[source, lig] * null[target, rec] >= scores
    pvalues = (exceed + 1) / (options["n_permutations"] + 1)
    np.testing.assert_allclose(observed.p_value, pvalues, atol=1e-14)
    np.testing.assert_allclose(observed.p_adj, multipletests(pvalues, method="fdr_bh")[1], atol=1e-14)
    return len(observed), int(observed.significant.sum())


def replay_liana(folder, source, backend):
    import liana as li
    cells = pd.read_csv(folder / "cell_selection.csv", index_col="cell_id", keep_default_na=False)
    cells = cells[cells.selected]
    mapping = pd.read_csv(folder / "feature_mapping.csv", keep_default_na=False)
    mapping = mapping[mapping.included]
    codes = pd.read_csv(folder / "group_codes.csv")
    encode = dict(zip(codes.cell_type, codes.encoded_group))
    decode = dict(zip(codes.encoded_group, codes.cell_type))
    rows = source.obs_names.get_indexer(cells.index)
    columns = source.var_names.get_indexer(mapping.feature_id)
    expression = source.layers["lognorm"][rows][:, columns].astype(np.float32)
    data = anndata.AnnData(X=expression, obs=pd.DataFrame({"encoded_group": pd.Categorical(cells.cell_type.map(encode))}, index=cells.index),
        var=pd.DataFrame(index=mapping.symbol))
    groups = data.obs.encoded_group.cat.categories
    pairs = pd.DataFrame([(s, r) for s in groups for r in groups if s != r], columns=["source", "target"])
    result = li.mt.rank_aggregate(data, resource=pd.read_csv(folder / "liana_resource.csv"),
        groupby_pairs=pairs, verbose=False, **backend["options"])
    observed = pd.read_csv(folder / "LIANA-Consensus_LR_Results.csv")
    for key in ("source", "target"):
        result[key] = result[key].astype(str).map(decode)
    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    result, observed = result.set_index(keys).sort_index(), observed.set_index(keys).sort_index()
    assert result.index.equals(observed.index) and result.index.is_unique
    for column in ("magnitude_rank", "specificity_rank"):
        np.testing.assert_allclose(result[column], observed[column], rtol=1e-8, atol=1e-10)
    return len(observed)


def validate_r_object(folder):
    code = '''
      suppressPackageStartupMessages(library(CellChat))
      d <- commandArgs(trailingOnly=TRUE)[1]
      object <- readRDS(file.path(d, "cellchat_object.rds"))
      expected <- as.data.frame(subsetCommunication(object, thresh=1))
      actual <- read.csv(file.path(d, "cellchat_comm_prob.csv"), check.names=FALSE)
      codes <- read.csv(file.path(d, "group_codes.csv"), check.names=FALSE)
      names <- setNames(codes$cell_type, codes$encoded_group)
      stopifnot(nrow(expected) == nrow(actual))
      for (key in c("source", "target")) stopifnot(identical(unname(names[as.character(expected[[key]])]), as.character(actual[[key]])))
      for (key in c("ligand", "receptor")) stopifnot(identical(as.character(expected[[key]]), as.character(actual[[key]])))
      for (key in c("prob", "pval")) stopifnot(isTRUE(all.equal(as.numeric(expected[[key]]), as.numeric(actual[[key]]), tolerance=1e-12)))
      panel <- read.csv(gzfile(file.path(d, "python_lr_expression.csv.gz")), row.names=1, check.names=FALSE)
      saved <- as.matrix(object@data[colnames(panel), rownames(panel)])
      stopifnot(max(abs(saved - t(as.matrix(panel)))) < 1e-6)
      path_expected <- as.data.frame(subsetCommunication(object, slot.name="netP"))
      path_actual <- read.csv(file.path(d, "cellchat_pathway.csv"), check.names=FALSE)
      stopifnot(nrow(path_expected) == nrow(path_actual))
      for (key in c("source", "target")) stopifnot(identical(unname(names[as.character(path_expected[[key]])]), as.character(path_actual[[key]])))
      stopifnot(isTRUE(all.equal(as.numeric(path_expected$prob), as.numeric(path_actual$prob), tolerance=1e-12)))
      cat("CELLCHAT_OBJECT_MATCH:", nrow(actual), "\\n", sep="")
    '''
    completed = subprocess.run([RManager().r_path, "--vanilla", "-e", code, str(folder)], env=r_environment(),
        text=True, capture_output=True, timeout=240, check=True)
    assert "CELLCHAT_OBJECT_MATCH:" in completed.stdout
    return len(pd.read_csv(folder / "cellchat_comm_prob.csv"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh validation folder")
    root.mkdir(parents=True)
    source = AnalysisContext.load_project_file(args.source_project)
    paths = [Path(args.source_project) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
    hashes = {str(path): sha256(path) for path in paths}
    original_obs, original_uns = source.adata.obs.copy(), copy.deepcopy(source.adata.uns)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    errors, cases, window = [], [], None
    timer = QTimer()
    def dismiss():
        widget = app.activeModalWidget()
        if isinstance(widget, QMessageBox):
            errors.append(widget.text())
            widget.accept()
    timer.timeout.connect(dismiss)
    timer.start(50)
    def settle(seconds=.25):
        end = time.monotonic() + seconds
        while time.monotonic() < end:
            app.processEvents()
            assert not errors, errors
            time.sleep(.01)
    def choose(page, key, value):
        control = page._param_editor._widgets[key]
        index = control.findData(value)
        assert index >= 0, (key, value)
        control.setFocus()
        QTest.mouseClick(control, Qt.LeftButton)
        QTest.keyClick(control, Qt.Key_Home)
        for _ in range(index):
            QTest.keyClick(control, Qt.Key_Down)
        QTest.keyClick(control, Qt.Key_Return)
        assert control.currentData() == value
    try:
        for language, use_r in (("zh", False), ("en", True)):
            folder = root / language
            context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"), adata=source.adata,
                project_name="Communication workflow validation, not biological proof", completed_steps={"s01_load"},
                checkpoint_paths={"imported": str(source.checkpoint_path(source.latest_checkpoint_label()))},
                params={"s17_cellchat": {"celltype_col": "lineage_final", "focus_celltype": "Fibroblast",
                    "block_col": "patient_id", "n_permutations": 50, "max_cells_per_group": 100,
                    "random_seed": 123, "use_cellchat_r": use_r, "run_liana": True}})
            context.save_project_file()
            i18n._current_language = language
            window = MainWindow()
            window.resize(1400, 950)
            window._set_context(context, "Communication validation")
            window.show()
            window._navigate_to_page("s17_cellchat")
            page = window._pages["s17_cellchat"]
            settle()
            choose(page, "celltype_col", "lineage_final")
            choose(page, "focus_celltype", "Fibroblast")
            assert not page._param_editor._advanced_toggle.isChecked()
            checkpoints = dict(context.checkpoint_paths)
            start = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None
            deadline = time.monotonic() + 1900
            while window._worker is not None and time.monotonic() < deadline:
                settle(.02)
            assert window._worker is None and context.is_complete("s17_cellchat"), context.step_results.get("s17_cellchat")
            elapsed = time.perf_counter() - start
            summary = context.step_results["s17_cellchat"]
            artifact = Path(summary["artifacts"]["provenance_json"])
            details = json.loads(artifact.read_text())
            backends = {item["backend"]: item for item in details["backends"]}
            assert all(item["status"] == "success" for item in backends.values()), details["backends"]
            assert summary["artifacts"]["liana_done"] and summary["artifacts"]["cellchat_done"] == use_r
            selector = page._figure_selector
            preferred = "CellChat" if use_r else "LIANA"
            assert Path(selector.currentData()).stem.startswith(preferred)
            checkpoint_before_view = dict(context.checkpoint_paths)
            first = next(i for i in range(selector.count()) if Path(selector.itemData(i)).stem.startswith("LR_"))
            selector.setCurrentIndex(first)
            assert page._fig_viewer._source_path.stem.startswith("LR_")
            preferred_index = next(i for i in range(selector.count()) if Path(selector.itemData(i)).stem.startswith(preferred))
            selector.setCurrentIndex(preferred_index)
            assert context.checkpoint_paths == checkpoint_before_view and window._worker is None
            tests, passing = replay_python(artifact.parent, backends["Python LR permutation"]["options"])
            liana_rows = replay_liana(artifact.parent, source.adata, backends["LIANA consensus"])
            cellchat_rows = validate_r_object(artifact.parent) if use_r else None
            for record in details["files"]:
                assert sha256(artifact.parent / record["name"]) == record["sha256"]
            assert context.checkpoint_paths == checkpoints
            pd.testing.assert_frame_equal(source.adata.obs, original_obs)
            assert set(source.adata.uns) == set(original_uns)
            window.resize(1200, 820)
            settle()
            toggle = page._param_editor._advanced_toggle
            viewport = page._param_editor.viewport()
            assert viewport.rect().contains(toggle.rect().translated(toggle.mapTo(viewport, toggle.rect().topLeft())))
            if page._scroll_area is not None:
                bar = page._scroll_area.verticalScrollBar()
                bar.setValue(bar.maximum())
                settle()
            layout = save_layout(window, page, root / f"{language}_communication.png")
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s17_cellchat") and restored.checkpoint_paths == context.checkpoint_paths
            assert Path(restored.step_results["s17_cellchat"]["artifacts"]["provenance_json"]).is_file()
            item = {"language": language, "source_cells": source.adata.n_obs, "features": source.adata.n_vars,
                "sampled_cells": details["preparation"]["n_sampled_cells"], "groups": details["preparation"]["groups"],
                "seconds": round(elapsed, 3), "python_hypotheses": tests, "python_passing_bh": passing,
                "liana_rows": liana_rows, "cellchat_rows": cellchat_rows, "layout": layout,
                "python_independent_replay_matches": True, "liana_direct_replay_matches": True,
                "cellchat_saved_object_matches": use_r, "matrix_checkpoint_unchanged": True, "project_reopen_restores_results": True}
            item["result_view_switch_without_recompute"] = True
            cases.append(item)
            print(json.dumps(item), flush=True)
            window.close()
            window.deleteLater()
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            window = None
        assert all(sha256(path) == digest for path, digest in hashes.items())
        evidence = {"driver": "Native Qt events and preconfigured settings, not physical mouse control", "cases": cases,
            "source_files_unchanged": True, "source_hashes": hashes,
            "scope": "Input/wrapper/numerical validation, not independent biological replication, measured signaling or donor-level inference."}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
        print(json.dumps(evidence), flush=True)
    finally:
        timer.stop()
        if window is not None:
            if window._worker is not None:
                window._worker.wait(1850000)
            window.close()


if __name__ == "__main__":
    main()
