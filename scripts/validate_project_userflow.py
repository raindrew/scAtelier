"""Exercise a fresh real-data project through Qt widget events, not desktop control."""

import argparse
import hashlib
import json
import os
import subprocess
import time
import zipfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QFileDialog, QInputDialog, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import portable_snapshot, redact
from scatelier.engine.shared import i18n
from scatelier.engine.shared.expression import rna_counts_digest
from scatelier.gui.app import MainWindow, create_app
from scatelier.runtime import analysis_environment


def sha256(path):
    if Path(path).is_dir():
        digest = hashlib.sha256()
        for item in sorted(Path(path).iterdir()):
            if item.is_file():
                digest.update(f"{item.name}\0{sha256(item)}\n".encode())
        return digest.hexdigest()
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def cell_digests(index, columns):
    """Hash ID/value pairs in ID order. Missing calls are distinct from negative calls."""
    if not index.is_unique or index.hasnans or not len(index):
        raise ValueError("Expected unique cell IDs.")
    order = np.argsort(index.to_numpy())
    result = {}
    for key, values in columns.items():
        if len(values) != len(index):
            raise ValueError(f"Incomplete cell evidence for {key}.")
        digest = hashlib.sha256()
        for i in order:
            digest.update(f"{index[i]}\t{values[i]}\n".encode("utf-8"))
        result[key] = digest.hexdigest()
    return {"n_cells": len(index), "sha256": result}


def cell_fingerprints(data, positive, gene):
    fields = ["leiden", "phase", "cell_type"]
    if "celltypist_subtype" in data.obs:
        fields.append("celltypist_subtype")
    columns = {key: data.obs[key].astype(str).to_numpy() for key in fields}
    columns[f"{gene}_positive"] = positive.astype(int)
    return cell_digests(data.obs_names, columns)


def run_environment():
    from provenance_check import source_revision

    root = Path(__file__).resolve().parents[1]
    environment = analysis_environment()
    revision = source_revision(root)
    dirty = None
    if revision:
        state = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"],
                               cwd=root, text=True, capture_output=True, timeout=10)
        if state.returncode == 0:
            dirty = bool(state.stdout)
    threads = {key: os.environ[key] for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
               "MKL_NUM_THREADS", "NUMBA_NUM_THREADS") if os.environ.get(key, "").isdigit()}
    return {**environment, "commit": revision, "tracked_changes": dirty, "threads": threads}


def check_reference(data, positive, gene):
    """Independent whole-matrix API run for small test inputs. Hold out the query gene."""
    import anndata
    import celltypist
    import pandas as pd
    import scanpy as sc

    work = anndata.AnnData(data.layers["counts"].astype(np.float32),
                           obs=pd.DataFrame(index=data.obs_names), var=pd.DataFrame(index=data.var_names))
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    info = data.uns["scatelier_annotation"]
    for model, field, score in (
        (info["model"], "celltypist_prediction", "celltypist_confidence"),
        (info["subtype_model"]["model"], "celltypist_subtype_prediction", "celltypist_subtype_score"),
    ):
        prediction = celltypist.annotate(work.copy(), model=model, majority_voting=False)
        raw = prediction.predicted_labels.predicted_labels.astype(str)
        assert raw.equals(data.obs[field].astype(str))
        np.testing.assert_allclose(data.obs[score], prediction.probability_matrix.max(axis=1), atol=1e-6)
    # Hold all other normalized gene values fixed. This is sensitivity, not ground truth.
    held_out = celltypist.annotate(work[:, work.var_names != gene].copy(),
                                   model=info["model"], majority_voting=False)
    labels = held_out.predicted_labels.predicted_labels.astype(str).where(
        held_out.probability_matrix.max(axis=1) >= info["min_confidence"], "Unknown")
    return {"direct_predictions_match": True, "held_out_gene": gene,
            "stable_broad_labels": int(labels.eq(data.obs.cell_type.astype(str)).sum()),
            "held_out_positive_cell_labels": labels[positive].value_counts().to_dict()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="A filtered 10x H5, 10x folder or count H5AD")
    parser.add_argument("--sample-name", default="public_pbmc")
    parser.add_argument("--output", required=True, help="A new, nonexisting validation directory")
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    parser.add_argument("--qc-method", choices=("adaptive", "strict_adaptive"),
                        help="Override the desktop QC default; strict_adaptive replays legacy limits.")
    parser.add_argument("--pbmc-reference", action="store_true", help="Validate the human PBMC two-model workflow.")
    args = parser.parse_args()
    if args.pbmc_reference:
        from scatelier.engine.shared.reference_labels import missing_models
        if missing_models({"method": "pbmc_reference"}):
            parser.error("Install both CellTypist immune models before offline validation.")
    source = Path(args.input).resolve(strict=True)
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    project = output / "project"
    i18n._current_language = args.language
    app = create_app()
    window = MainWindow()
    window.resize(1200, 820)
    window.show()
    dialogs = []
    evidence = {"complete": False, "driver": "Qt widget events, not physical mouse control",
                "platform": app.platformName(), "language": args.language,
                "environment": run_environment(), "qc_override": args.qc_method,
                "input_sha256_before": sha256(source), "steps": []}

    def report():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    def continue_to(key):
        app.processEvents()
        button = window._continue_btn
        point = button.mapTo(window, button.rect().center())
        assert button.isEnabled() and window.childAt(point) is button, (key, button.text())
        QTest.mouseClick(window.windowHandle(), Qt.LeftButton, pos=point)
        app.processEvents()
        assert window._get_current_page_key() == key and window._worker is None, key
        evidence.setdefault("guided_navigation", []).append(key)

    def wait_finished(worker, predicate, timeout=180):
        # A Qt loop releases the GIL while the worker renders fonts. Frequent
        # Python polling can otherwise starve FreeType's file callbacks.
        loop = QEventLoop()
        timer = QTimer()
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        worker.finished.connect(loop.quit)
        if worker.isRunning():
            timer.start(timeout * 1000)
            loop.exec()
        timer.stop()
        app.processEvents()
        assert not predicate(), "Background operation timed out"
        assert not dialogs, str(dialogs)

    def dialog(_parent, title, text, *args, **kwargs):
        dialogs.append({"title": title, "text": text})

    def choose_folder(_parent, title, *args):
        return str(output if title == i18n.t("Choose where to create the project folder") else project)

    report()
    try:
        with patch.object(QFileDialog, "getExistingDirectory", choose_folder), \
                patch.object(QInputDialog, "getText", return_value=(project.name, True)), \
                patch.object(QMessageBox, "question", return_value=QMessageBox.No), \
                patch.object(QMessageBox, "warning", dialog), patch.object(QMessageBox, "critical", dialog):
            QTest.mouseClick(window._pages["home"]._new_project_btn, Qt.LeftButton)
            app.processEvents()
            assert window._context is not None and (project / "project.scatelier").is_file()
            continue_to("setup")
            setup = window._pages["setup"]
            setup._data_path.setText(str(source))
            setup._sample_name.setText(args.sample_name)
            setup._sample_group.setText("PBMC")
            QTest.mouseClick(setup._load_btn, Qt.LeftButton)
            wait_finished(setup._load_worker, lambda: setup._load_worker is not None)
            context = window._context
            assert context.is_complete("s01_load")
            assert context.samples[0]["name"] == args.sample_name
            evidence["loaded_shape"] = list(context.adata.shape)
            evidence["rna_sha256"] = rna_counts_digest(context.adata)
            evidence["parameters"] = {"s01_load": portable_snapshot(redact(context.params["s01_load"]), None)}
            window.grab().save(str(output / "loaded.png"))

            for module_id, overrides in (
                ("s02_qc", {"qc_method": args.qc_method} if args.qc_method else {}),
                ("s03_doublets", {}), ("s04_filter", {}),
                ("s05_normalize", {}), ("s06_cell_cycle", {}),
                ("s07_batch", {} if args.pbmc_reference else {"batch_enabled": False}),
                ("s08_clustering", {}), ("s09_markers", {}),
                ("s10_annotation", {"method": "pbmc_reference" if args.pbmc_reference else "score_cluster"}),
                *([("s11_modules", {}), ("s15_genepanel", {"genes": "MS4A1,CD79A,CD3D,LYZ"})]
                  if args.pbmc_reference else []),
                ("s19_export", {}),
            ):
                if module_id in {"s02_qc", "s04_filter", "s05_normalize", "s08_clustering",
                                 "s09_markers", "s10_annotation", "s19_export"}:
                    if module_id == "s19_export" and args.pbmc_reference:
                        window._navigate_to_page("home")
                    continue_to(module_id)
                elif module_id == "s03_doublets" and context.step_results["s01_load"].get(
                        "artifacts", {}).get("input_profile", {}).get("assay") != "plate":
                    continue_to(module_id)
                else:
                    window._navigate_to_page(module_id)
                page = window._pages[module_id]
                page._param_editor.set_values(overrides)
                app.processEvents()
                if module_id == "s08_clustering":
                    assert window._status_label.text() == window._progress_panel._status_label.text() == i18n.t("Ready")
                    evidence["ready_after_skipped_batch"] = True
                started = time.perf_counter()
                # Route through the window so clipped or covered buttons cannot pass.
                button = window._progress_panel._run_btn
                point = button.mapTo(window, button.rect().center())
                assert button.isEnabled() and window.childAt(point) is button, module_id
                if module_id == "s11_modules":
                    window._notify(i18n.t("Project saved"))
                    QTest.qWait(60)
                    assert window.childAt(point) is button
                    QTest.mousePress(window.windowHandle(), Qt.LeftButton, pos=point)
                    window._status_bar.clearMessage()
                    QTest.qWait(60)
                    assert window.childAt(point) is button
                    QTest.mouseRelease(window.windowHandle(), Qt.LeftButton, pos=point)
                    evidence["run_stable_during_notice"] = True
                else:
                    QTest.mouseClick(window.windowHandle(), Qt.LeftButton, pos=point)
                assert window._worker is not None, f"Run did not start: {module_id}: {dialogs}"
                assert window._worker.module.module_id == module_id
                wait_finished(window._worker, lambda: window._worker is not None)
                result = context.step_results[module_id]
                assert result["success"], result
                assert result["status"] in {"success", "warning", "skipped"}
                if module_id != "s07_batch":
                    assert context.is_complete(module_id), result
                assert window._progress_panel._run_btn.isEnabled()
                evidence["steps"].append({"module": module_id, "status": result["status"],
                                          "seconds": round(time.perf_counter() - started, 3),
                                          "cells": context.adata.n_obs, "warnings": result["warnings"]})
                evidence["parameters"][module_id] = portable_snapshot(redact(result["params"]), None)
                if module_id == "s02_qc":
                    evidence["qc_method"] = result["params"]["qc_method"]
                    if args.qc_method:
                        assert evidence["qc_method"] == args.qc_method
                    qc_summary = window._pages[module_id]._workspace.result_summary.toPlainText().splitlines()[0]
                    assert qc_summary.startswith("质控预览" if args.language == "zh" else "QC preview:")
                if module_id == "s03_doublets":
                    before_filter = context.adata.obs[["qc_pass", "predicted_doublet"]].copy()
                if module_id == "s04_filter":
                    assert context.adata.obs_names.isin(before_filter.index).all()
                    before_filter["retained"] = before_filter.index.isin(context.adata.obs_names)
                    evidence["filtering"] = cell_digests(before_filter.index, {
                        key: before_filter[key].astype("string").fillna("NA").to_numpy()
                        for key in before_filter
                    })
                if module_id == "s06_cell_cycle":
                    assert "np.int" not in page._workspace.result_summary.toPlainText()
                    if result["artifacts"].get("figures"):
                        assert page._workspace.figure_viewer.isVisible()
                if args.pbmc_reference and module_id in {"s09_markers", "s10_annotation"}:
                    ws = page._workspace
                    assert ws.table.isVisible() and ws.table.model().rowCount()
                    if module_id == "s10_annotation" and ws.table_toggle.isVisible():
                        unusual = result["artifacts"].get("atypical_pairs", 0)
                        choice = ws.table.choice
                        assert choice.currentData() == "cell_type_summary.csv"
                        for filename, screenshot in (("subtype_summary.csv", "subtypes.png"),
                                                     ("celltypist_evidence.csv", "cells.png"),
                                                     ("subtype_pairs.csv", "pairs.png")):
                            index = choice.findData(filename)
                            assert index >= 0, filename
                            ws.table.choice.activated.emit(index)
                            app.processEvents()
                            assert ws.table.model().rowCount() and ws.table.model().path.name == filename
                            if filename == "celltypist_evidence.csv":
                                ws.table.limit.setValue(.8)
                                assert ws.table.limit.isVisible()
                            else:
                                assert not ws.table.limit.isVisible()
                            QTest.qWait(80)
                            window.grab().save(str(output / screenshot))
                        if unusual:
                            index = choice.findData("atypical_pairs.csv")
                            assert index >= 0
                            choice.activated.emit(index)
                            app.processEvents()
                            assert not ws.table.limit.isVisible()
                            assert ws.table.model().rowCount() == min(200, unusual)
                            assert ws.table.model().path.name == "atypical_pairs.csv"
                            window.grab().save(str(output / "review.png"))
                        ws.table.choice.activated.emit(0)
                        QTest.mouseClick(ws.table_toggle, Qt.LeftButton)
                        app.processEvents()
                        assert ws.figure_viewer.isVisible() and not ws.table.isVisible()
                        subtype = next(i for i in range(ws.figure_choice.count())
                                       if "_Subtypes" in ws.figure_choice.itemData(i))
                        ws._choose_figure(subtype)
                        QTest.qWait(100)
                        window.grab().save(str(output / "subtype_map.png"))
                        QTest.mouseClick(ws.table_toggle, Qt.LeftButton)
                        app.processEvents()
                        assert ws.table.isVisible() and not ws.figure_viewer.isVisible()
                if module_id == "s15_genepanel":
                    ws = page._workspace
                    for index in range(ws.figure_choice.count()):
                        if "violin_panel_" in ws.figure_choice.itemData(index):
                            ws._choose_figure(index)
                            app.processEvents()
                            break
                if module_id == "s19_export" and result["artifacts"].get("upstream_notes"):
                    assert i18n.t("Earlier analyses to review:") in page._workspace.result_summary.toPlainText()
                # Wait for queued layout requests before recording the visible result.
                QTest.qWait(100)
                window.grab().save(str(output / f"{module_id}.png"))
                report()

            assert np.isfinite(context.adata.obsm["X_umap"]).all()
            evidence["cluster_count"] = context.adata.obs["leiden"].nunique()
            checkpoint = context.checkpoint_path(context.latest_checkpoint_label())
            checkpoint_hash = sha256(checkpoint)
            unfiltered = context.checkpoint_path(context.FILTER_INPUT)
            assert unfiltered.is_file() and unfiltered != checkpoint
            assert set((project / "checkpoints").glob("*.h5ad")) == {unfiltered, checkpoint}
            unfiltered_hash = sha256(unfiltered)
            archive = Path(context.step_results["s19_export"]["artifacts"]["archive"])
            with zipfile.ZipFile(archive) as bundle:
                assert bundle.testzip() is None
                assert not any(name.endswith((".h5ad", ".h5")) for name in bundle.namelist())
                assert "project_scripts.zip" not in bundle.namelist()
                graph = json.loads(bundle.read("results/02-integration/clustering_provenance.json"))
                assert graph["jobs"] == 1 and graph["partition_sha256"] and graph["edges_sha256"]
                evidence["clustering"] = graph
                assert "Wilcoxon" in bundle.read("Methods.en.md").decode()
                assert "标记" in bundle.read("Methods.zh-CN.md").decode()
                for name in ("project_snapshot.json", "parameters.json", "result_manifest.json", "analysis_summary.md",
                             "Methods.en.md", "Methods.zh-CN.md"):
                    content = bundle.read(name)
                    assert str(project).encode() not in content and str(source).encode() not in content
                evidence["portable_export"] = True
                evidence["export_member_count"] = len(bundle.namelist())
            expected_umap = context.adata.obsm["X_umap"].copy()
            saved_labels = context.adata.obs[["leiden", "cell_type"]].copy()
            expected_statuses = {key: context.step_status(key) for key in context.step_results}
            window._on_save_project()
            window.close()
            window.deleteLater()
            app.processEvents()

            window = MainWindow()
            window.resize(1026, 700)
            window.show()
            QTest.mouseClick(window._pages["home"]._open_project_btn, Qt.LeftButton)
            app.processEvents()
            restored = window._context
            assert restored is not None
            home = window._pages["home"]
            assert home._history.isHidden()
            QTest.mouseClick(home._history_toggle, Qt.LeftButton)
            app.processEvents()
            assert home._history.isVisible()
            summary = home._history.text()
            completed = len(restored.completed_steps)
            assert i18n.t("Completed: {count} step(s)").format(count=completed) in summary
            from scatelier.engine.registry import get_module
            assert all(i18n.t(get_module(key).name) in summary for key in restored.completed_steps)
            evidence["home_steps_listed"] = completed
            window.grab().save(str(output / "home_reopened.png"))
            np.testing.assert_array_equal(restored.adata.obsm["X_umap"], expected_umap)
            assert restored.samples == context.samples
            assert window._pages["setup"]._data_path.text() == str(source)
            assert window._pages["setup"]._sample_name.text() == args.sample_name
            for module_id, expected in expected_statuses.items():
                assert restored.step_status(module_id) == expected
                if module_id != "s01_load":
                    window._navigate_to_page(module_id)
                    app.processEvents()
                    summary_text = window._pages[module_id]._workspace.result_summary.toPlainText()
                    assert summary_text
                    if module_id == "s02_qc":
                        assert summary_text.splitlines()[0] == qc_summary
            data = restored.adata
            assert saved_labels.equals(data.obs[saved_labels.columns])
            assert restored.params["s02_qc"]["qc_method"] == evidence["qc_method"]
            gene = "MS4A1" if "MS4A1" in data.var_names else str(data.var_names[0])
            window._navigate_to_page("home")
            window._gene_search.setText(gene.lower())
            QTest.keyClick(window._gene_search, Qt.Key_Return)
            app.processEvents()
            page = window._pages["s08_clustering"]
            view = page.map_view
            assert page.isVisible() and view is not None and view.gene == gene
            matrix = data.layers.get("lognorm", data.X)
            values = matrix[:, data.var_names.get_loc(gene)]
            values = np.asarray(values.toarray() if hasattr(values, "toarray") else values).ravel()
            expected = np.isfinite(values) & (values > 0)
            np.testing.assert_array_equal(view.positive, expected)
            if view.webgl is None and expected.any():
                assert view.scale.get_visible()
                if len(view.names) <= 60:
                    assert len(view.axes.texts) == len(view.names)
            QTest.qWait(100)
            window.grab().save(str(output / "gene.png"))
            window._assistant_btn.click()
            app.processEvents()
            panel = window._llm_panel
            assert panel._explain_btn.isVisible()
            preview = panel._chat_display.toPlainText()
            assert f"{data.obs['leiden'].nunique():,}" in preview
            assert ("验证：" if args.language == "zh" else "Check:") in preview
            QTest.mouseClick(panel._explain_btn, Qt.LeftButton)
            app.processEvents()
            insight = panel._chat_display.toPlainText()
            assert f"{gene} > 0" in insight and f"{expected.sum():,}/{np.isfinite(values).sum():,}" in insight
            if "cell_type" in data.obs and expected.any():
                top = data.obs.loc[expected, "cell_type"].astype("string").fillna("Unknown").value_counts()
                assert f"{top.index[0]} {top.iloc[0]:,}" in insight
                other = np.isfinite(values) & ~expected
                if other.any() and top.index[0] != "Unknown":
                    labels = data.obs["cell_type"].astype("string").fillna("Unknown").to_numpy()
                    for mask in (expected, other):
                        count = np.sum(labels[mask] == top.index[0])
                        assert f"{100 * count / mask.sum():.1f}%" in insight
            assert window._llm_thread is None
            evidence["local_gene_interpretation"] = True
            window.grab().save(str(output / "interpretation.png"))
            panel._input.setText("综合解读" if args.language == "zh" else "Key findings across steps")
            QTest.keyClick(panel._input, Qt.Key_Return)
            app.processEvents()
            review = panel._chat_display.toPlainText()[len(insight):]
            n_before = evidence["loaded_shape"][0]
            assert f"{n_before - data.n_obs:,}" in review and f"{data.n_obs:,}" in review
            assert f"{int((data.obs['cell_type'].astype(str) == 'Unknown').sum()):,}" in review
            gap = restored.step_results["s02_qc"]["artifacts"].get("qc_retention_gap_pp")
            if gap is None:
                assert ("留存细胞" if args.language == "zh" else "Surviving cells") in review
            else:
                assert ("个百分点" if args.language == "zh" else "pp across reference types") in review
            mixed = restored.step_results["s10_annotation"]["artifacts"].get("mixed_clusters", [])
            if mixed and all(str(x).isascii() and str(x).isdecimal() and len(str(x)) <= 4 for x in mixed[:5]):
                sep = "、" if args.language == "zh" else ", "
                assert sep.join(map(str, mixed[:5])) in review
            if "doublet_status" in data.obs:
                untested = int(data.obs["doublet_status"].astype("string").ne("tested").fillna(True).sum())
                phrase = "未完成双细胞检测" if args.language == "zh" else "lack a doublet test"
                assert (phrase in review) == (untested > 0)
                evidence["retained_untested"] = untested
            assert window._llm_thread is None
            evidence["local_project_review"] = True
            window.grab().save(str(output / "overview.png"))
            window._assistant_btn.click()
            app.processEvents()
            QTest.mouseClick(page._mode, Qt.LeftButton, pos=page._mode.tabRect(1).center())
            app.processEvents()
            assert view.table.isVisible()
            groups = [int(view.table.item(i, 3).text().replace(",", "")) for i in range(view.table.rowCount())]
            assert sum(groups) == int(expected.sum())
            if view.group:
                labels = data.obs[view.group].astype(str).to_numpy()
                assert groups == [int(expected[labels == name].sum()) for name in view.names]
            evidence.update(gene=gene, expressing_cells=sum(groups), expressing_by_group=groups)
            evidence["cross_platform"] = cell_fingerprints(data, expected, gene)
            window.grab().save(str(output / "groups.png"))
            if args.pbmc_reference:
                assert restored.params["s10_annotation"]["method"] == "pbmc_reference"
                models = data.uns["scatelier_annotation"]
                evidence["model_sha256"] = {m["model"]: m["model_sha256"]
                                            for m in (models, models["subtype_model"])}
                assert data.obs["cell_type"].astype(str).equals(data.obs["celltypist_label"].astype(str))
                evidence["reference_check"] = check_reference(data, expected, gene)
                assert view.by.isVisible()
                for column in ("cell_type", "celltypist_subtype"):
                    view.by.setCurrentIndex(view.by.findData(column))
                    app.processEvents()
                    counts = {view.table.item(i, 0).text(): int(view.table.item(i, 3).text().replace(",", ""))
                              for i in range(view.table.rowCount())}
                    assert counts == data.obs.loc[expected, column].astype(str).value_counts().reindex(
                        data.obs[column].astype(str).unique(), fill_value=0).to_dict()
                    evidence[column] = counts
                    window.grab().save(str(output / f"{column}.png"))
                evidence["mixed_clusters"] = restored.step_results["s10_annotation"]["artifacts"]["mixed_clusters"]
                assert all(page._mode.tabRect(i).right() < page._mode.width() for i in range(3))
            window._gene_search.clear()
            QTest.mouseClick(page._mode, Qt.LeftButton, pos=page._mode.tabRect(0).center())
            app.processEvents()
            assert view.positive is None and view.isVisible()
            np.testing.assert_array_equal(data.obsm["X_umap"], expected_umap)
            window.grab().save(str(output / "embedding.png"))
            window._navigate_to_page("s19_export")
            app.processEvents()
            assert sha256(checkpoint) == checkpoint_hash
            assert set((project / "checkpoints").glob("*.h5ad")) == {unfiltered, checkpoint}
            assert sha256(unfiltered) == unfiltered_hash
            disk = AnalysisContext.load_project_file(str(project))
            assert disk.samples == context.samples
            window.grab().save(str(output / "reopened.png"))
            evidence.update(project_reopened=True, step_statuses_restored=True,
                            import_form_restored=True, checkpoint_unchanged_on_reopen=True,
                            input_sha256_after=sha256(source))
            assert evidence["input_sha256_after"] == evidence["input_sha256_before"]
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
        report()
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
