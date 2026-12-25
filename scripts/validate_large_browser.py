"""Render a real H5AD through the native gene-browser widget and inspect its canvas."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from PIL import Image
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import QApplication, QMessageBox
from unittest.mock import patch

from scatelier.engine.shared.samples import apply_cell_metadata
from scatelier.engine.storage import BackedExpression
from scatelier.engine.context import AnalysisContext


def main():
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--source")
    source.add_argument("--project")
    source.add_argument("--synthetic-cells", type=int)
    parser.add_argument("--metadata")
    parser.add_argument("--output", required=True)
    parser.add_argument("--language", choices=["en", "zh"], default="en")
    parser.add_argument("--gene", default="COL1A1")
    parser.add_argument("--timeout", type=float, default=180)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    gene = args.gene
    saved_context = None
    if args.project:
        saved_context = AnalysisContext.load_project_file(args.project)
        data = saved_context.adata
    elif args.source:
        data = BackedExpression(args.source)
    else:
        import anndata
        import pandas as pd
        from scipy import sparse
        if not 50000 <= args.synthetic_cells <= 2000000:
            parser.error("Synthetic viewer checks require 50,000-2,000,000 cells")
        n_cells = args.synthetic_cells
        rng = np.random.default_rng(0)
        labels = rng.integers(0, 12, n_cells)
        matrix = sparse.csr_matrix(rng.poisson(0.5, (n_cells, 2)).astype(np.float32))
        data = anndata.AnnData(matrix, obs=pd.DataFrame({"leiden": pd.Categorical(labels.astype(str))},
                                                       index=[f"synthetic_{i}" for i in range(n_cells)]),
                               var=pd.DataFrame(index=["GENE_A", "GENE_B"]))
        angle = labels * (2 * np.pi / 12)
        data.obsm["X_umap"] = np.column_stack([np.cos(angle) * 8 + rng.normal(size=n_cells),
                                               np.sin(angle) * 8 + rng.normal(size=n_cells)]).astype(np.float32)
        gene = "GENE_A"
    if args.metadata:
        apply_cell_metadata(data, args.metadata)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    from scatelier.engine.shared import i18n
    i18n._current_language = args.language
    from scatelier.gui.main_window import MainWindow
    window = MainWindow()
    window.resize(1200, 800)
    context = saved_context or AnalysisContext(project_name="Native browser validation", project_dir=str(output), adata=data)
    window._set_context(context, "Validation")
    window.show()
    for key in ("home", "setup", "s02_qc", "s13_deg"):
        window._navigate_to_page(key)
        app.processEvents()
        window.grab().save(str(output / f"{key}_{args.language}.png"))
    window._navigate_to_page("s10_annotation")
    annotation = window._pages["s10_annotation"]

    def unexpected_warning(_parent, title, message, *args, **kwargs):
        raise RuntimeError(f"Unexpected interface warning: {title}: {message}")

    with patch.object(QMessageBox, "warning", unexpected_warning):
        annotation._open_cell_explorer()
    page = annotation._cell_explorer_widget
    evidence = {"kind": "real_project" if args.project else "real_h5ad" if args.source else "synthetic_viewer_only",
                "cells": data.n_obs, "genes": data.n_vars, "views": []}
    state = {"phase": "clusters", "started": time.perf_counter(), "pending": False, "ready_at": None,
             "phase_started": time.perf_counter(), "ready_seconds": None}

    def finish(error=None):
        if error:
            evidence["error"] = str(error)
            evidence["diagnostics"] = {"status": page._status_bar.text(), "gene_input": page._gene_input.text(),
                "gene": page._current_gene, "gene_read_active": page._gene_job is not None,
                "generation": page._webgl._generation if page._webgl is not None else None,
                "rendered_generation": page._webgl.last_rendered_generation if page._webgl is not None else None}
            page.grab().save(str(output / "error.png"))
        (output / "browser_validation.json").write_text(json.dumps(evidence, indent=2))
        print(json.dumps(evidence), flush=True)
        timer.stop()

        def close_windows():
            annotation._browser_dialog.close()
            window.close()
            window.deleteLater()
            QTimer.singleShot(200, lambda: app.exit(1 if error else 0))
        QTimer.singleShot(100, close_windows)

    def inspect(value):
        state["pending"] = False
        if not value:
            return
        if state["ready_at"] is None:
            state["ready_at"] = time.perf_counter()
            state["ready_seconds"] = state["ready_at"] - state["phase_started"]
        if time.perf_counter() - state["ready_at"] < 3:
            return
        try:
            value = json.loads(value)
            if value["points"] != data.n_obs:
                raise AssertionError(value)
            if state["phase"] != "clusters":
                assert page._expression_positive_mask is not None
                assert value["expressing_points"] == int(page._expression_positive_mask.sum())
            path = output / f"{state['phase']}.png"
            page.grab().save(str(path))
            canvas = output / f"{state['phase']}_canvas.png"
            page._webgl.grab().save(str(canvas))
            pixels = np.asarray(Image.open(canvas).convert("RGB"))
            colored = (pixels.max(axis=2).astype(int) - pixels.min(axis=2).astype(int)) > 30
            if int(colored.sum()) < 1000:
                raise AssertionError("WebGL canvas is blank or lacks colored cells")
            value.update(view=state["phase"], colored_pixels=int(colored.sum()))
            value["window_height"] = page.window().height()
            value["window_width"] = page.window().width()
            value["page_loads"] = page._webgl.page_load_count
            value["payload_bytes"] = page._webgl.last_payload_bytes
            value["view_ready_seconds"] = state["ready_seconds"]
            assert value["page_loads"] == 1, "A gene update reloaded the entire page"
            if value.get("expected_range"):
                evidence["last_viewport_probe"] = value
                np.testing.assert_allclose(value["x_range"], value["expected_range"]["x"], rtol=1e-6, atol=1e-6)
                np.testing.assert_allclose(value["y_range"], value["expected_range"]["y"], rtol=1e-6, atol=1e-6)
            evidence["views"].append(value)
            if state["phase"] == "clusters":
                state["phase"] = "expression"
                state["ready_at"] = None
                state["phase_started"] = time.perf_counter()
                page._webgl.page().runJavaScript("""
                  (() => { const gd=document.getElementById('cells');
                    const shift=r=>r.map(v=>v+(r[1]-r[0])*0.08);
                    const x=shift(gd._fullLayout.xaxis.range), y=shift(gd._fullLayout.yaxis.range);
                    Plotly.relayout(gd, {'xaxis.range':x,'yaxis.range':y,'xaxis.autorange':false,'yaxis.autorange':false})
                      .then(()=>{window.scAtelierProbeRange={x:gd._fullLayout.xaxis.range.slice(),y:gd._fullLayout.yaxis.range.slice()};});
                  })();
                """)
                page._gene_input.setText(gene)
            elif state["phase"] == "expression":
                state["phase"] = "cached_expression"
                state["ready_at"] = None
                state["phase_started"] = time.perf_counter()
                page._clear_gene()
                page._gene_input.setText(gene)
            else:
                assert page._expression_positive_mask is not None
                evidence["expressing_cells"] = int(page._expression_positive_mask.sum())
                assert evidence["expressing_cells"] > 0
                evidence["cache_stats"] = getattr(data, "cache_stats", {})
                finish()
        except Exception as exc:
            finish(exc)

    def poll():
        if time.perf_counter() - state["started"] > args.timeout:
            finish("Timed out waiting for the native WebGL canvas")
            return
        if state["pending"] or page._webgl is None:
            return
        if page._webgl.last_rendered_generation != page._webgl._generation:
            return
        if state["phase"] == "expression" and page._expression_positive_mask is None:
            if time.perf_counter() - state["phase_started"] > 5 and page._gene_job is None and not page._gene_search_timer.isActive():
                finish("No expression returned: " + page._status_bar.text())
            return
        state["pending"] = True
        page._webgl.page().runJavaScript("""
          (() => {
            const gd = document.querySelector('.js-plotly-plot');
            if (!window.scAtelierReady || !gd || !gd._fullData) return null;
            const traces = gd._fullData;
            return JSON.stringify({points: traces[0].x.length,
              expressing_points: traces[1].x.length,
              expression_colorscale:(traces[1].marker || {}).colorscale || null,
              traces: traces.length, canvases: document.querySelectorAll('canvas').length,
              webgl: traces.every(t => t.type === 'scattergl'),
              generation: window.scAtelierGeneration,
              x_range: gd._fullLayout.xaxis.range,y_range:gd._fullLayout.yaxis.range,
              expected_range: window.scAtelierProbeRange || null,
              width: gd.clientWidth, height: gd.clientHeight});
          })()
        """, inspect)

    timer = QTimer()
    timer.timeout.connect(poll)
    timer.start(500)
    code = app.exec()
    evidence["exit_code"] = code
    (output / "browser_validation.json").write_text(json.dumps(evidence, indent=2))
    if hasattr(data, "close"):
        data.close()
    raise SystemExit(code)


if __name__ == "__main__":
    main()
