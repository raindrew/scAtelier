"""Native Qt real-count validation, not experimental perturbation validation."""

import argparse
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox
import scTenifold as stf
from scTenifold.core._networks import d_regulation

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.gui.main_window import MainWindow
from validate_subcluster_workflow import save_layout


def replay(folder, details):
    expr = pd.read_csv(folder / "input_counts.csv.gz", index_col=0, float_precision="round_trip")
    baseline = pd.read_csv(folder / "wild_type_tensor.csv.gz", index_col=0, float_precision="round_trip")
    reference = stf.scTenifoldKnk(data=expr, ko_genes=[details["target_status"][0]["gene"]], **details["backend"]["options"])
    for step in ("qc", "nc", "td"):
        reference.run_step(step)
    direct = reference.tensor_dict["WT"].to_numpy(copy=True)
    np.fill_diagonal(direct, 0.)
    np.testing.assert_allclose(baseline, direct, atol=1e-12, rtol=1e-10)
    results = []
    for status in details["target_status"]:
        assert status["status"] == "success", status
        gene = status["gene"]
        manifold = pd.read_csv(folder / f"manifold_{gene}.csv.gz", index_col=0, float_precision="round_trip")
        observed = pd.read_csv(folder / f"scTenifoldKnk_KO_{gene}.csv", float_precision="round_trip").set_index("Gene").sort_index()
        expected = d_regulation(manifold, **details["backend"]["options"]["dr_kws"]).set_index("Gene").sort_index()
        for column in ("Distance", "FC", "Z", "p-value", "adjusted p-value"):
            np.testing.assert_allclose(observed[column], expected[column], atol=1e-10, rtol=1e-8)
        selected = pd.read_csv(folder / f"selected_{gene}.csv")
        expected_genes = set(observed.index[(observed["adjusted p-value"] <= details["fdr_threshold"]) &
            (observed.FC >= details["network_ratio_threshold"])]) - {gene}
        assert set(selected.Gene) == expected_genes
        reference.tensor_dict["WT"] = baseline.copy()
        reference.run_step("ko", ko_genes=[gene])
        ko = reference.tensor_dict["KO"]
        assert not ko.loc[gene].to_numpy().any()
        others = baseline.index != gene
        np.testing.assert_array_equal(ko.loc[others], baseline.loc[others])
        results.append({"feature_id": gene, "selected_genes": len(selected), "score_replay_matches": True,
            "only_target_outgoing_edges_removed": True})
    return expr, results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = AnalysisContext.load_project_file(args.source_project)
    paths = [Path(args.source_project) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
    hashes = {str(path): sha256(path) for path in paths}
    obs = source.adata.obs.copy()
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
        QTest.mouseClick(control, Qt.LeftButton)
        QTest.keyClick(control, Qt.Key_Home)
        for _ in range(index):
            QTest.keyClick(control, Qt.Key_Down)
        QTest.keyClick(control, Qt.Key_Return)
        assert control.currentData() == value
    try:
        for language in ("zh", "en"):
            folder = root / language
            context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"), adata=source.adata,
                project_name="Virtual KO functional validation, not CRISPR evidence", completed_steps={"s01_load"},
                checkpoint_paths={"imported": str(source.checkpoint_path(source.latest_checkpoint_label()))},
                params={"s18_knk": {"annotation_col": "lineage_final", "population": "Myeloid",
                    "ko_genes": "LYZ,TYROBP", "n_top_genes": 150, "max_cells": 150, "random_seed": 42}})
            context.save_project_file()
            i18n._current_language = language
            window = MainWindow()
            window.resize(1400, 950)
            window._set_context(context, "Knockout validation")
            window.show()
            window._navigate_to_page("s18_knk")
            page = window._pages["s18_knk"]
            settle()
            choose(page, "annotation_col", "lineage_final")
            choose(page, "population", "Myeloid")
            target = page._param_editor._widgets["ko_genes"]
            target.setFocus()
            QTest.keyClick(target, Qt.Key_A, Qt.ControlModifier)
            target.selectAll()
            QTest.keyClicks(target, "LYZ,TYROBP")
            assert page.get_params()["ko_genes"] == "LYZ,TYROBP"
            assert not page._param_editor._advanced_toggle.isChecked()
            checkpoints = dict(context.checkpoint_paths)
            started = time.perf_counter()
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            assert window._worker is not None
            deadline = time.monotonic() + 600
            while window._worker is not None and time.monotonic() < deadline:
                settle(.02)
            assert window._worker is None and context.is_complete("s18_knk"), context.step_results.get("s18_knk")
            elapsed = time.perf_counter() - started
            summary = context.step_results["s18_knk"]
            manifest = Path(summary["artifacts"]["provenance_json"])
            details = json.loads(manifest.read_text())
            assert details["backend"]["wild_type_fits"] == 1
            assert details["input"]["counts_source"] == "layers/counts"
            for name, digest in details["files"].items():
                assert sha256(manifest.parent / name) == digest
            expression, targets = replay(manifest.parent, details)
            assert expression.shape == (150, 150)
            assert source.adata.obs.loc[expression.columns, "lineage_final"].eq("Myeloid").all()
            panel = source.adata.layers["counts"][source.adata.obs_names.get_indexer(expression.columns)][:, source.adata.var_names.get_indexer(expression.index)]
            np.testing.assert_array_equal(expression.T, panel.toarray())
            selector = page._figure_selector
            assert selector.count() == 3
            assert selector.itemText(0) == "LYZ" and selector.itemText(1) == "TYROBP"
            selector.setCurrentIndex(2)
            settle()
            assert page._fig_viewer._source_path.stem == "independent_ko_overlap"
            selector.setCurrentIndex(0)
            window.resize(1200, 820)
            settle()
            toggle, viewport = page._param_editor._advanced_toggle, page._param_editor.viewport()
            assert viewport.rect().contains(toggle.rect().translated(toggle.mapTo(viewport, toggle.rect().topLeft())))
            if page._scroll_area is not None:
                bar = page._scroll_area.verticalScrollBar()
                bar.setValue(bar.maximum())
                settle()
            layout = save_layout(window, page, root / f"{language}_knockout.png")
            assert layout["canvas_height"] >= 350, layout
            assert context.checkpoint_paths == checkpoints and window._worker is None
            pd.testing.assert_frame_equal(source.adata.obs, obs)
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s18_knk") and restored.checkpoint_paths == checkpoints
            assert Path(restored.step_results["s18_knk"]["artifacts"]["provenance_json"]).is_file()
            item = {"language": language, "source_cells": source.adata.n_obs, "source_genes": source.adata.n_vars,
                "population": "Myeloid", "population_cells": 251, "sampled_cells": expression.shape[1], "panel_genes": expression.shape[0],
                "seconds": round(elapsed, 3), "targets": targets, "wt_direct_refit_matches": True,
                "layout": layout, "matrix_checkpoint_unchanged": True, "project_reopen_restores_results": True,
                "figure_switch_without_recompute": True}
            cases.append(item)
            print(json.dumps(item), flush=True)
            window.close()
            window.deleteLater()
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            window = None
        assert all(sha256(path) == digest for path, digest in hashes.items())
        stability = []
        reports = [json.loads(next((root / language / "outputs" / "18-scTenifoldKnk").glob("*/provenance.json")).read_text()) for language in ("zh", "en")]
        for target in reports[0]["target_status"]:
            gene = target["gene"]
            frames = [pd.read_csv(next((root / language / "outputs" / "18-scTenifoldKnk").glob(f"*/selected_{gene}.csv"))) for language in ("zh", "en")]
            left, right = (set(frame.Gene) for frame in frames)
            stability.append({"feature_id": gene, "first_selected": len(left), "second_selected": len(right),
                "intersection": len(left & right), "jaccard": len(left & right) / len(left | right) if left | right else 1.,
                "same_selected_set": left == right})
        evidence = {"driver": "Native Qt click/key events and preconfigured advanced settings, not physical mouse control",
            "cases": cases, "source_files_unchanged": True, "source_hashes": hashes,
            "two_refit_stability_diagnostic": stability,
            "scope": "Wrapper/numerical tests on real counts, not independent biological replication or experimental perturbation validation. Manifold refits may differ."}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    finally:
        timer.stop()
        if window is not None:
            if window._worker is not None:
                window._worker.wait(620000)
                app.processEvents()
            window.close()


if __name__ == "__main__":
    main()
