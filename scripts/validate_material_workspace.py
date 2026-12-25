"""Native bilingual workspace checks on real counts; no physical mouse claim."""

import argparse
import json
from pathlib import Path
import time

import pandas as pd
from PySide6.QtCore import QCoreApplication, QEvent, Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QMessageBox
from PySide6.QtGui import QPalette

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.shared import i18n
from scatelier.gui.appearance import DisplayPreferences, GlassSurface, apply_appearance
from scatelier.gui.main_window import MainWindow
from validate_subcluster_workflow import save_layout


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = AnalysisContext.load_project_file(args.source_project)
    source_paths = [Path(args.source_project) / "project.scatelier", *[source.checkpoint_path(key) for key in source.checkpoint_paths]]
    hashes = {str(path): sha256(path) for path in source_paths}
    before_obs = source.adata.obs.copy()
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication([])
    app.setQuitOnLastWindowClosed(False)
    errors, cases, window = [], [], None
    timer = QTimer()
    def dismiss():
        modal = app.activeModalWidget()
        if isinstance(modal, QMessageBox):
            errors.append(modal.text())
            modal.accept()
    timer.timeout.connect(dismiss)
    timer.start(50)
    def settle(seconds=.2):
        end = time.monotonic() + seconds
        while time.monotonic() < end:
            app.processEvents()
            assert not errors, errors
            time.sleep(.01)
    def navigate(key):
        nav = window._nav_tree
        item = next(nav.topLevelItem(index) for index in range(nav.topLevelItemCount()) if nav.topLevelItem(index).data(0, Qt.UserRole) == key)
        nav.scrollToItem(item)
        settle(.03)
        QTest.mouseClick(nav.viewport(), Qt.LeftButton, pos=nav.visualItemRect(item).center())
        settle(.05)
        assert window._get_current_page_key() == key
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
                project_name="Workspace validation", completed_steps={"s01_load"},
                checkpoint_paths={"imported": str(source.checkpoint_path(source.latest_checkpoint_label()))},
                params={"s17_cellchat": {"celltype_col": "lineage_final", "focus_celltype": "Myeloid",
                    "run_liana": False, "use_cellchat_r": False, "n_permutations": 50, "max_cells_per_group": 80}})
            context.save_project_file()
            i18n._current_language = language
            window = MainWindow()
            window.resize(1200, 820)
            window._set_context(context, "Workspace validation")
            window.show()
            settle()
            assert window._nav_tree.verticalScrollBar().maximum() == 0
            home = window._pages["home"]
            assert not home._settings_toggle.isChecked()
            window.grab().save(str(root / f"{language}_home.png"))
            nav_count = window._nav_tree.topLevelItemCount()
            for index in range(nav_count):
                navigate(window._nav_tree.topLevelItem(index).data(0, Qt.UserRole))
            navigate("s02_qc")
            help_area = window._pages["s02_qc"]._workspace
            QTest.mouseClick(help_area.help_toggle, Qt.LeftButton)
            settle()
            assert help_area.help_scroll.isVisible()
            assert "UMI" in help_area.help_label.text() or "MAD" in help_area.help_label.text()
            window.grab().save(str(root / f"{language}_help.png"))
            QTest.mouseClick(help_area.help_toggle, Qt.LeftButton)
            QTest.mouseClick(window._assistant_btn, Qt.LeftButton)
            settle()
            assert window._llm_panel.isVisible()
            messages = window._llm_panel._chat_display.toPlainText()
            QTest.mouseClick(window._llm_panel._close_btn, Qt.LeftButton)
            settle()
            assert window._llm_panel.isHidden() and not window._assistant_btn.isChecked()
            QTest.mouseClick(window._assistant_btn, Qt.LeftButton)
            settle()
            assert window._llm_panel._chat_display.toPlainText() == messages
            QTest.mouseClick(window._llm_panel._close_btn, Qt.LeftButton)
            navigate("s10_annotation")
            annotation = window._pages["s10_annotation"]
            QTest.mouseClick(annotation._cell_explorer_btn, Qt.LeftButton)
            settle()
            explorer = annotation._cell_explorer_widget
            assert explorer is not None and annotation._browser_dialog.isVisible()
            assert annotation._browser_dialog.palette().color(QPalette.Window).name() == "#ffffff"
            QTest.mouseClick(explorer._gene_input, Qt.LeftButton)
            QTest.keyClicks(explorer._gene_input, "LYZ")
            QTest.keyClick(explorer._gene_input, Qt.Key_Return)
            deadline = time.monotonic() + 20
            while (explorer._gene_job is not None or explorer._expression is None) and time.monotonic() < deadline:
                settle(.02)
            assert explorer._expression is not None and explorer._expression_positive_mask.any()
            annotation._browser_dialog.grab().save(str(root / f"{language}_cell_explorer.png"))
            annotation._browser_dialog.close()
            navigate("s17_cellchat")
            page = window._pages["s17_cellchat"]
            choose(page, "celltype_col", "lineage_final")
            choose(page, "focus_celltype", "Myeloid")
            checkpoints = dict(context.checkpoint_paths)
            QTest.mouseClick(window._progress_panel._run_btn, Qt.LeftButton)
            deadline = time.monotonic() + 120
            while window._worker is not None and time.monotonic() < deadline:
                settle(.02)
            assert window._worker is None and context.is_complete("s17_cellchat"), context.step_results.get("s17_cellchat")
            assert context.checkpoint_paths == checkpoints
            settle(.4)
            if page._scroll_area is not None:
                page._scroll_area.verticalScrollBar().setValue(page._scroll_area.verticalScrollBar().maximum())
                settle()
            print(json.dumps({"language": language, "workspace_height": page._workspace.height(),
                "workspace_minimum": page._workspace.minimumSizeHint().height(),
                "scroll_maximum": page._scroll_area.verticalScrollBar().maximum(),
                "scroll_value": page._scroll_area.verticalScrollBar().value()}), flush=True)
            window.grab().save(str(root / f"{language}_before_plot_check.png"))
            regular = save_layout(window, page, root / f"{language}_analysis.png")
            assert regular["canvas_height"] >= 300
            apply_appearance(window, DisplayPreferences(reduce_transparency=True))
            assert all(surface._solid for surface in window.findChildren(GlassSurface))
            settle()
            solid = save_layout(window, page, root / f"{language}_solid.png")
            navigate("s18_knk")
            assert window._progress_panel._status_label.text() == i18n.t("Ready")
            assert window._progress_panel._progress_bar.value() == 0
            navigate("s17_cellchat")
            assert window._progress_panel._progress_bar.value() == 100
            window.resize(1000, 700)
            settle()
            if page._scroll_area is not None:
                page._scroll_area.verticalScrollBar().setValue(page._scroll_area.verticalScrollBar().maximum())
                settle()
            compact = save_layout(window, page, root / f"{language}_compact.png")
            assert compact["canvas_height"] >= 300
            restored = AnalysisContext.load_project_file(context.project_dir)
            assert restored.is_complete("s17_cellchat") and restored.checkpoint_paths == checkpoints
            pd.testing.assert_frame_equal(source.adata.obs, before_obs)
            item = {"language": language, "navigable_pages": nav_count, "all_navigation_fits_at_1200x820": True,
                "real_source_cells": source.adata.n_obs, "real_source_genes": source.adata.n_vars,
                "gene_search": "LYZ", "expression_positive_cells": int(explorer._expression_positive_mask.sum()),
                "communication_hypotheses": context.step_results["s17_cellchat"]["metrics"]["python_hypotheses"],
                "matrix_checkpoint_unchanged": True, "project_reopen": True, "per_page_progress_restored": True,
                "regular_layout": regular, "solid_layout": solid, "compact_layout": compact}
            cases.append(item)
            print(json.dumps(item), flush=True)
            window.close()
            window.deleteLater()
            settle()
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            window = None
        assert all(sha256(path) == digest for path, digest in hashes.items())
        evidence = {"driver": "Native Qt click/key events, not physical mouse control", "cases": cases,
            "source_files_unchanged": True, "source_hashes": hashes,
            "scope": "UI and existing real-data workflow regression, not a new biological replication or Apple's native Liquid Glass implementation."}
        (root / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    finally:
        timer.stop()
        if window is not None:
            if window._worker is not None:
                window._worker.wait(140000)
                app.processEvents()
            window.close()


if __name__ == "__main__":
    main()
