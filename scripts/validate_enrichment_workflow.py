"""Real paired PNST DE-to-GSEA validation with native Qt events and direct GSEApy reference."""

import argparse
import copy
import json
from pathlib import Path
import shutil
import time

import gseapy as gp
import numpy as np
import pandas as pd
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.engine.shared.comparison_state import current_comparisons
from scatelier.engine.shared.gene_sets import read_gene_sets
from scatelier.gui.main_window import MainWindow


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--gmt", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--reuse-comparison-project")
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if root.exists():
        raise ValueError("Choose a fresh validation folder.")
    root.mkdir(parents=True)
    source = AnalysisContext.load_project_file(args.source_project)
    original_gmt = Path(args.gmt)
    sources = [Path(args.source_project) / "project.scatelier", original_gmt]
    if source.browse_source:
        sources.append(Path(source.browse_source))
    metadata = source.params.get("s01_load", {}).get("cell_metadata")
    if metadata:
        sources.append(Path(metadata))
    hashes = {str(path): sha256(path) for path in sources}
    gmt = root / "inputs" / "hallmark.gmt"
    gmt.parent.mkdir()
    shutil.copyfile(original_gmt, gmt)
    project = root / "project"
    if args.reuse_comparison_project:
        shutil.copytree(args.reuse_comparison_project, project)
        context = AnalysisContext.load_project_file(str(project))
    else:
        context = AnalysisContext(project_dir=str(project), project_name="PNST paired DE and enrichment validation",
            output_dir=str(project / "outputs"), adata=source.adata, browse_source=source.browse_source,
            browse_overlay=str(source._resolve_checkpoint(source.browse_overlay)) if source.browse_overlay else "",
            params={"s01_load": copy.deepcopy(source.params.get("s01_load", {})),
                    "s13_deg": copy.deepcopy(source.params["s13_deg"])}, completed_steps={"s01_load"})
        Path(context.output_dir).mkdir(parents=True)
        # Historical output proves the next analysis does not glob old comparisons.
        if (Path(source.output_dir) / "13-deg").exists():
            shutil.copytree(Path(source.output_dir) / "13-deg", Path(context.output_dir) / "13-deg")
    context.save_project_file()
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    errors, cases = [], []
    timer = QTimer()
    def dismiss_errors():
        dialog = app.activeModalWidget()
        if isinstance(dialog, QMessageBox):
            errors.append(dialog.text())
            dialog.accept()
    timer.timeout.connect(dismiss_errors)
    timer.start(50)

    def settle(seconds=.25):
        until = time.monotonic() + seconds
        while time.monotonic() < until:
            app.processEvents()
            assert not errors, errors
            time.sleep(.01)

    def run(window, module, seconds=240):
        window._navigate_to_page(module)
        settle()
        started = time.perf_counter()
        QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
        assert window._worker is not None, (errors, window._status_label.text())
        deadline = time.monotonic() + seconds
        while window._worker is not None and time.monotonic() < deadline:
            settle(.02)
        assert window._worker is None and context.is_complete(module), context.step_results.get(module)
        return time.perf_counter() - started

    def close_window(window):
        window.close()
        window.deleteLater()
        settle()
        QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)

    window = None
    try:
        i18n._current_language = "zh"
        window = MainWindow()
        window.resize(1400, 950)
        window._set_context(context, "Paired DE validation")
        window.show()
        deg_seconds = 0. if args.reuse_comparison_project else run(window, "s13_deg")
        inputs = current_comparisons(context.output_dir)
        assert len(inputs.files) == 1 and "run-" in str(inputs.files[0])
        latest_deg = inputs.files[0]
        reference_files = sorted((Path(source.output_dir) / "13-deg").glob("deg_*.csv"))
        old_deg = pd.read_csv(reference_files[0]).set_index("gene")
        new_deg = pd.read_csv(latest_deg).set_index("gene")
        assert set(new_deg.index) == set(old_deg.index)
        for column in ("stat", "log2FC", "pvals", "pvals_adj"):
            if column in new_deg and column in old_deg:
                np.testing.assert_allclose(new_deg.loc[old_deg.index, column], old_deg[column], rtol=1e-6, atol=1e-7, equal_nan=True)
        if not args.reuse_comparison_project:
            context.create_branch("Hallmark enrichment check")
        close_window(window)
        window = None
        for language, use_gmt, alpha in (("zh", False, 1.), ("en", True, .25)):
            i18n._current_language = language
            window = MainWindow()
            window.resize(1400, 950)
            window._set_context(context, "Enrichment validation")
            window.show()
            window._navigate_to_page("s14_gsea")
            page = window._pages["s14_gsea"]
            field = page._param_editor._widgets["gmt_path"]
            field.setFocus()
            QTest.keyClick(field, Qt.Key_A, Qt.ControlModifier)
            field.clear()
            if use_gmt:
                QTest.keyClicks(field, str(gmt))
            fdr = page._param_editor._widgets["fdr_threshold"]
            fdr.setValue(alpha)
            checkpoint = copy.deepcopy(context.checkpoint_paths)
            matrix, layers = context.adata.X, context.adata.layers
            context.adata.X = context.adata.layers = None
            try:
                elapsed = run(window, "s14_gsea")
            finally:
                context.adata.X, context.adata.layers = matrix, layers
            assert context.checkpoint_paths == checkpoint
            summary = context.step_results["s14_gsea"]
            run_report = json.loads(Path(summary["artifacts"]["provenance_json"]).read_text())
            assert len(run_report["source_comparison"]["files"]) == 1
            rank_file = next(Path(path) for path in summary["artifacts"]["tables"] if Path(path).name == "ranked_genes.csv")
            folder = rank_file.parent
            rank = pd.read_csv(rank_file, float_precision="round_trip")
            used_sets = read_gene_sets(folder / "gene_sets_used.gmt", max_sets=50000)
            provenance = json.loads((folder / "provenance.json").read_text())
            reference = gp.prerank(rnk=rank, gene_sets=used_sets, outdir=None, no_plot=True,
                verbose=False, **provenance["prerank_options"]).res2d.set_index("Term")
            observed = pd.read_csv(folder / "gsea_results.csv").set_index("Term")
            assert set(observed.index) == set(reference.index)
            for column in ("ES", "NES", "NOM p-val", "FDR q-val"):
                np.testing.assert_allclose(observed.loc[reference.index, column].astype(float), reference[column].astype(float), atol=1e-8, rtol=1e-8)
            expected_symbols = pd.read_csv(latest_deg)["gene_symbol"]
            assert set(rank.gene) <= set(expected_symbols)
            viewport = page._param_editor.viewport()
            assert field.mapTo(viewport, field.rect().bottomRight()).y() < viewport.height()
            if summary["metrics"]["passing_terms"]:
                assert page._fig_viewer.isVisible()
                window.resize(1200, 820)
                settle()
                page._fig_viewer._canvas.draw()
                app.processEvents()
                window.repaint()
                settle()
                canvas = page._fig_viewer._canvas
                assert np.asarray(canvas.buffer_rgba()).std() > 1 and canvas.height() >= 130
                ancestor = canvas.parentWidget()
                while ancestor is not window:
                    assert ancestor.rect().contains(canvas.rect().translated(canvas.mapTo(ancestor, canvas.rect().topLeft())))
                    ancestor = ancestor.parentWidget()
            window.grab().save(str(root / f"{language}_enrichment.png"))
            item = {"language": language, "collection": "Hallmark" if use_gmt else "illustrative built-ins",
                "source_cells": context.adata.n_obs, "features": context.adata.n_vars,
                "fdr_threshold": alpha, "ranked_genes": len(rank), "identifier_column": provenance["ranking"]["identifier_column"],
                "tested_terms": summary["metrics"]["tested_terms"], "passing_terms": summary["metrics"]["passing_terms"],
                "seconds": round(elapsed, 3), "direct_gseapy_matches": True, "matrix_checkpoint_unchanged": True,
                "old_csvs_excluded": True}
            cases.append(item)
            print(json.dumps(item), flush=True)
            close_window(window)
            window = None
        reopened = AnalysisContext.load_project_file(context.project_dir)
        assert reopened.is_complete("s13_deg") and reopened.is_complete("s14_gsea")
        assert Path(reopened.step_results["s14_gsea"]["artifacts"]["provenance_json"]).is_file()
        reopened.adata.close()
        assert all(sha256(path) == digest for path, digest in hashes.items())
        evidence = {"driver": "Native Qt event automation and field setting, not physical mouse control",
            "paired_deg_seconds": round(deg_seconds, 3), "paired_deg_matches_existing_reference": True,
            "paired_deg_reused": bool(args.reuse_comparison_project),
            "cases": cases, "source_hashes": hashes, "source_files_unchanged": True,
            "project_reopen_restores_results": True}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
        print(json.dumps(evidence), flush=True)
    finally:
        timer.stop()
        if window is not None:
            window.close()
        if getattr(source.adata, "isbacked", False):
            source.adata.close()
        if context.adata is not source.adata and getattr(context.adata, "isbacked", False):
            context.adata.close()


if __name__ == "__main__":
    main()
