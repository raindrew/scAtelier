"""Real PNST trajectory workflow checks, not evidence of biological progression."""

import argparse
import copy
import json
from pathlib import Path
import time

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow
from validate_subcluster_workflow import save_layout


def direct_reference(folder, details):
    cells = pd.read_csv(folder / "cell_assignments.csv")
    representation = pd.read_csv(folder / "representation.csv.gz", index_col="cell_id", float_precision="round_trip")
    reference = anndata.AnnData(X=representation.to_numpy(), obs=pd.DataFrame(index=representation.index))
    reference.obsp["connectivities"] = sparse.load_npz(folder / "graph_connectivities.npz")
    reference.obsp["distances"] = sparse.load_npz(folder / "graph_distances.npz")
    reference.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances"}
    if details["method"] == "DPT":
        reachable = cells.reachable.to_numpy(bool)
        reference = reference[reachable].copy()
        reference.uns["iroot"] = int(reference.obs_names.get_loc(details["root_cell_id"]))
        sc.tl.diffmap(reference, n_comps=details["diffmap_components"], random_state=details["parameters"]["random_seed"])
        sc.tl.dpt(reference, n_dcs=details["dpt_n_dcs"], n_branchings=0)
        np.testing.assert_allclose(reference.obs.dpt_pseudotime, cells.loc[reachable, "dpt_pseudotime"], rtol=1e-6, atol=1e-7)
        return {"reachable": int(reachable.sum()), "unreachable": int((~reachable).sum()), "root_id": details["root_cell_id"]}
    reference.obs["trajectory_group"] = pd.Categorical(cells.group.astype(str).to_numpy())
    sc.tl.paga(reference, groups="trajectory_group")
    observed = pd.read_csv(folder / "paga_connectivities.csv", index_col="group")
    np.testing.assert_allclose(reference.uns["paga"]["connectivities"].toarray(), observed.to_numpy(), atol=1e-8)
    return {"groups": details["groups"], "positive_undirected_edges": int(np.triu(observed.to_numpy(), 1).astype(bool).sum())}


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
        widget = page._param_editor._widgets[key]
        index = widget.findData(value)
        assert index >= 0, (key, value)
        widget.setFocus()
        QTest.mouseClick(widget, Qt.LeftButton)
        QTest.keyClick(widget, Qt.Key_Home)
        for _ in range(index):
            QTest.keyClick(widget, Qt.Key_Down)
        QTest.keyClick(widget, Qt.Key_Return)
        assert widget.currentData() == value, (key, widget.currentData())
    try:
        for language, method, population in (("zh", "DPT", "T_NK"), ("en", "PAGA", "Myeloid")):
            data = anndata.AnnData(X=source.adata.layers["lognorm"], obs=source.adata.obs.copy(), var=source.adata.var.copy(),
                layers={key: source.adata.layers[key] for key in ("counts", "lognorm")}, obsm=dict(source.adata.obsm),
                obsp=dict(source.adata.obsp), uns=copy.deepcopy(source.adata.uns))
            grouping = next((key for key, record in data.uns.get("scatelier_subclusters", {}).items() if record.get("population") == population), "leiden")
            root_group = sorted(data.obs.loc[data.obs.lineage_final.astype(str).eq(population), grouping].dropna().astype(str).unique())[0]
            original_obs = data.obs.copy()
            original_coords = data.obsm["X_umap"].copy()
            folder = root / language
            context = AnalysisContext(project_dir=str(folder), project_name="Trajectory validation, not biological inference",
                output_dir=str(folder / "outputs"), adata=data,
                checkpoint_paths={"imported": str(source.checkpoint_path(source.latest_checkpoint_label()))},
                params={"s16_trajectory": {"annotation_col": "lineage_final", "method": method,
                    "cell_type_subset": population, "root_celltype": root_group if method == "DPT" else "", "root_group_col": grouping,
                    "paga_groups": grouping, "n_genes_trend": 12}})
            context.save_project_file()
            i18n._current_language = language
            window = MainWindow()
            window.resize(1400, 950)
            window._set_context(context, "Trajectory validation")
            window.show()
            window._navigate_to_page("s16_trajectory")
            page = window._pages["s16_trajectory"]
            settle()
            choose(page, "method", method)
            choose(page, "annotation_col", "lineage_final")
            choose(page, "cell_type_subset", population)
            choose(page, "root_celltype" if method == "DPT" else "paga_groups", root_group if method == "DPT" else grouping)
            assert not page._param_editor._advanced_toggle.isChecked()
            start = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None
            deadline = time.monotonic() + 240
            while window._worker is not None and time.monotonic() < deadline:
                settle(.02)
            assert window._worker is None and context.is_complete("s16_trajectory"), context.step_results.get("s16_trajectory")
            elapsed = time.perf_counter() - start
            artifact = Path(context.step_results["s16_trajectory"]["artifacts"]["provenance_json"])
            details = json.loads(artifact.read_text())
            expected = original_obs.index[original_obs.lineage_final.astype(str) == population]
            assignments = pd.read_csv(artifact.parent / "cell_assignments.csv")
            assert set(assignments.cell_id) == set(expected)
            for column in original_obs:
                assert context.adata.obs[column].astype(str).equals(original_obs[column].astype(str))
            np.testing.assert_array_equal(context.adata.obsm["X_umap"], original_coords)
            numerical = direct_reference(artifact.parent, details)
            if method == "DPT":
                assert context.adata.obs.loc[~context.adata.obs_names.isin(expected), "dpt_pseudotime"].isna().all()
                genes = pd.read_csv(artifact.parent / "trend_genes.csv").feature_id.tolist()
                trend = pd.read_csv(artifact.parent / "trend_expression.csv.gz", index_col="cell_id")
                indices = source.adata.obs_names.get_indexer(trend.index)
                columns = source.adata.var_names.get_indexer(genes)
                np.testing.assert_allclose(trend[genes], source.adata.layers["lognorm"][indices][:, columns].toarray(), atol=1e-6)
            for record in details["files"]:
                assert sha256(artifact.parent / record["name"]) == record["sha256"]
            window.resize(1200, 820)
            settle()
            viewport = page._param_editor.viewport()
            toggle = page._param_editor._advanced_toggle
            assert viewport.rect().contains(toggle.rect().translated(toggle.mapTo(viewport, toggle.rect().topLeft()))), "Advanced disclosure is clipped"
            if page._scroll_area is not None:
                scrollbar = page._scroll_area.verticalScrollBar()
                scrollbar.setValue(scrollbar.maximum())
                settle()
            layout = save_layout(window, page, root / f"{language}_{method.lower()}.png")
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s16_trajectory")
            assert restored.adata.uns["trajectory"]["method"] == method
            if method == "DPT":
                np.testing.assert_allclose(restored.adata.obs.dpt_pseudotime, context.adata.obs.dpt_pseudotime, equal_nan=True)
            else:
                np.testing.assert_allclose(restored.adata.uns["trajectory_paga"]["connectivities"].toarray(), context.adata.uns["trajectory_paga"]["connectivities"].toarray())
            item = {"language": language, "method": method, "population": population, "selected_cells": len(expected),
                "source_cells": data.n_obs, "features": data.n_vars, "seconds": round(elapsed, 3),
                "representation": details["effective_graph"], "direct_scanpy_matches": True, "global_labels_embedding_unchanged": True,
                "project_reopen_restores_results": True, "layout": layout, **numerical}
            cases.append(item)
            print(json.dumps(item), flush=True)
            window.close()
            window.deleteLater()
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            window = None
        assert all(sha256(path) == digest for path, digest in hashes.items())
        evidence = {"driver": "Native Qt events, not physical mouse control", "cases": cases,
            "source_files_unchanged": True, "source_hashes": hashes,
            "scope": "Wrapper/workflow validation only. T_NK root from an existing Leiden group is a test choice, not a justified biological origin or independent trajectory replication."}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
        print(json.dumps(evidence), flush=True)
    finally:
        timer.stop()
        if window is not None:
            if window._worker is not None:
                window._worker.wait(240000)
            window.close()


if __name__ == "__main__":
    main()
