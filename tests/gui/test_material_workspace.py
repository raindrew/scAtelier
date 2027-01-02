"""Dense, readable navigation and a single understandable action layer."""

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QLabel, QDialog, QFileDialog, QMessageBox
from PySide6.QtGui import QPalette
import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.base import StepResult
from scatelier.gui.appearance import DisplayPreferences, GlassSurface, apply_appearance
from scatelier.gui.main_window import MainWindow
from scatelier.engine.shared import i18n


@pytest.fixture
def material_window(mini_adata, tmp_path):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    context = AnalysisContext(adata=mini_adata, project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"))
    window._set_context(context, "Test")
    window.resize(1200, 820)
    window.show()
    app.processEvents()
    yield window
    window.close()
    window.deleteLater()
    app.processEvents()


def test_explain_current_view_without_provider_or_lost_draft(material_window, monkeypatch):
    window = material_window
    monkeypatch.setattr(i18n, "_current_language", "en")
    monkeypatch.setattr(window, "_llm_settings", lambda: pytest.fail("Local interpretation requested a provider"))
    context = window.context
    data = context.adata
    data.X[:, 6] = 0
    data.X[:20, 6] = 2
    data.obs["leiden"] = np.arange(data.n_obs) % 2
    data.obsm["X_umap"] = data.X[:, :2].copy()
    data.obs["cell_type"] = np.where(np.arange(data.n_obs) < 15, "Type A", "Type B")
    context.mark_complete("s08_clustering", {"metrics": {"n_clusters": 2}})
    context.mark_complete("s10_annotation", {"metrics": {"n_cell_types": 2, "unassigned_cells": 0}})
    context.mark_complete("s02_qc", {"metrics": {"n_flagged": 6, "n_cells_before": 100}})
    window._on_llm_message("CD3D positive cells and Type A annotation overlap")
    transcript = window._llm_panel._chat_display.toPlainText()
    assert "15/20" in transcript and "CD3D" in transcript
    assert not window._gene_overlap("CD3D and another dataset: positive cells and label overlap")
    assert not window._gene_overlap("CD3D positive cells and label overlap " + str(data.var_names[0]))
    window._llm_panel.clear_conversation()
    window._llm_panel.hide()
    window._update_workflow_tip()
    window._gene_search.setText("cd3d")
    QTest.keyClick(window._gene_search, Qt.Key_Return)
    window._assistant_btn.click()
    panel = window._llm_panel
    panel._input.setText("draft")
    assert panel._explain_btn.isVisible()
    window.resize(1024, 700)
    QApplication.processEvents()
    view = window._pages["s08_clustering"].map_view
    view.scale.tick_params(labelsize=11)
    window.resize(1000, 690)
    QApplication.processEvents()
    view.canvas.draw()
    assert view.scale.get_visible() and view.axes.bbox.x1 < view.scale.bbox.x0
    for tick in view.scale.get_yticklabels():
        bounds = tick.get_window_extent()
        assert view.scale.bbox.x1 <= bounds.x0 < bounds.x1 <= view.canvas.figure.bbox.x1
    QTest.mouseClick(panel._explain_btn, Qt.LeftButton)
    assert panel._input.text() == "draft"
    text = panel._chat_display.toPlainText()
    assert "CD3D > 0: 20/100" in text
    assert "Type A label: 15/20 (75.0%) of positives" in text
    assert "0/80 (0.0%) of other measured cells" in text
    assert "independent cell-type labels" in text
    panel._input.setText("解释一下质控结果")
    QTest.keyClick(panel._input, Qt.Key_Return)
    assert "6 of 100" in panel._chat_display.toPlainText() and panel._explain_btn.isEnabled()
    window._navigate_to_page("s07_batch")
    context.mark_complete("s07_assess", {"metrics": {"assessed_cells": 123}})
    window._pages["s07_batch"]._mode_tabs.setCurrentIndex(1)
    panel._explain_btn.click()
    assert "123 cells" in panel._chat_display.toPlainText()
    assert window._llm_thread is None
    window._set_context(AnalysisContext(), "Another project")
    assert "Type A" not in panel._chat_display.toPlainText()


def test_live_view_keeps_search_table_and_current_data_in_sync(material_window):
    window = material_window
    data = window.context.adata
    data.X[:40, 6] = 0
    data.obs["leiden"] = np.arange(data.n_obs) % 2
    data.obsm["X_umap"] = data.X[:, :2].copy()
    before = data.X.copy()
    window._update_workflow_tip()
    field = window._gene_search
    assert field.isVisible()
    field.setText("cd3d")
    QTest.keyClick(field, Qt.Key_Return)
    page = window._pages["s08_clustering"]
    view = page.map_view
    assert page.isVisible() and view.gene == "CD3D"
    assert view.scale.get_visible() and len(view.axes.texts) == 2
    window._settings_btn.click()
    window._pages["home"]._back_btn.click()
    assert page.isVisible() and view.gene == "CD3D" and field.text().lower() == "cd3d"
    assert view.status.text().startswith(("CD3D:", "CD3D："))
    np.testing.assert_array_equal(view.positive, before[:, 6] > 0)
    page._mode.setCurrentIndex(1)
    assert view.table.isVisible() and view.controls.isHidden()
    assert [int(view.table.item(i, 3).text()) for i in range(2)] == [
        int((before[i::2, 6] > 0).sum()) for i in range(2)]
    serial = view._serial
    view.search("CD79A")
    view._received(data, "CD3D", np.zeros(data.n_obs), serial)
    np.testing.assert_array_equal(view.positive, before[:, 7] > 0)
    view.search("missing-gene")
    assert view.positive is None and view.table.columnCount() == 3
    assert "missing-gene" in view.status.text()
    page._mode.setCurrentIndex(0)
    field.clear()
    assert not view.scale.get_visible()
    view.buttons[1].click()
    assert view.selected == 1
    view.opacity.setValue(25)
    view.reset_display()
    assert view.opacity.value() == 84 and view.selected is None
    rows = page._param_editor._layout.rowCount()
    field.setText("CD3D")
    QTest.keyClick(field, Qt.Key_Return)
    data.obs["leiden"] = "0"
    page.set_results(StepResult(success=True))
    assert field.text() == "" and page.map_view.names == ["0"]
    assert page._param_editor._layout.rowCount() == rows
    np.testing.assert_array_equal(data.X, before)
    window._set_context(AnalysisContext(project_dir=window.context.project_dir), "Test")
    assert page.map_view is None and not field.isVisible()


def test_close_waits_for_map_read_and_drops_queued_search(material_window):
    window = material_window
    window.context.adata.obsm["X_tsne"] = window.context.adata.X[:, :2].copy()
    window._navigate_to_page("s08_clustering")
    page = window._pages["s08_clustering"]
    assert page._mode.tabText(0) == "tSNE"
    view = page.map_view
    view._gene_job = object()
    view._pending = ("CD3D", 12)
    try:
        assert not window.close()
        assert window._close_timer.isActive() and view._pending is None
    finally:
        view._gene_job = None
        window._close_timer.stop()


def test_navigation_and_inspector_retain_values_when_toggled(material_window):
    window = material_window
    window.resize(1000, 700)
    window._navigate_to_page("s09_markers")
    editor = window._pages["s09_markers"]._param_editor
    editor.set_values({"padj_threshold": 0.0001})
    for button, panel in ((window._nav_btn, window._sidebar), (window._inspector_btn, window._inspector)):
        button.click()
        assert panel.isHidden()
        button.click()
        assert panel.isVisible()
    window._assistant_btn.click()
    assert window._inspector.isHidden()
    window._inspector_btn.click()
    assert window._llm_panel.isHidden() and window._forms.currentWidget() is editor
    assert editor.get_values()["padj_threshold"] == 0.0001


def test_project_controls_reflect_actual_input_and_batch(material_window):
    window = material_window
    setup = window._pages["setup"]
    setup._data_type.setCurrentIndex(1)
    assert setup._data_path.placeholderText().endswith(".h5") and not setup._format_note.isHidden()
    assert "ADT" in setup._format_note.text()
    window.context.adata.obs["sample"] = "one"
    window.context.adata.obs["library"] = np.resize(["A", "B"], window.context.adata.n_obs)
    window._navigate_to_page("s07_batch")
    button = window._progress_panel._run_btn
    assert button.text() == i18n.t("Skip correction")
    fields = window._pages["s07_batch"]._param_editor._widgets
    assert fields["batch_enabled"].parentWidget().isHidden()
    fields["batch_key"].setCurrentIndex(fields["batch_key"].findData("library"))
    assert not fields["batch_enabled"].parentWidget().isHidden()
    assert button.text() == i18n.t("Run Analysis")
    fields["batch_enabled"].setChecked(False)
    assert button.text() == i18n.t("Skip correction")
    window._navigate_to_page("s03_doublets")
    assert button.text() == i18n.t("Run Analysis")
    field = window._pages["s03_doublets"]._param_editor._widgets["score_threshold"]
    assert field.value() == 0 and field.text() == i18n.t("auto")
    window._branch_name.click()
    assert window._get_current_page_key() == "home"


def test_numeric_cluster_legend_keeps_cell_identity(material_window):
    from scatelier.gui.widgets.embedding_view import EmbeddingView
    data = material_window.context.adata
    labels = np.resize(["11", "2", "1", "10"], data.n_obs)
    data.obs["leiden"] = labels
    data.obsm["X_umap"] = np.zeros((data.n_obs, 2))
    view = EmbeddingView(data, "X_umap")
    assert list(view.names) == ["1", "2", "10", "11"]
    assert np.array_equal(np.asarray(view.names)[view.codes], labels)
    view.deleteLater()


def test_thresholds_and_filter_decisions_are_readable(material_window):
    from scatelier.gui.widgets.analysis_workspace import _analysis_notes
    stats = {"sample_stats": {"library": {"status": "tested", "threshold": 0.256}}}
    assert "0.256" in " ".join(_analysis_notes("s03_doublets", stats))
    ws = material_window._pages["s04_filter"]._workspace
    path = material_window.context.output_dir + "/cell_filter_decisions.csv"
    with open(path, "w", encoding="utf-8") as file:
        file.write("cell_id,retained,reason,doublet_status\na,False,mt,qc_excluded\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [path], "excluded_qc": 1113, "excluded_doublets": 1,
                                            "untested_qc": 1113}))
    assert "1,113" in ws.result_summary.toPlainText()
    assert ws.table.model().index(0, 3).data() == "qc_excluded"


def test_tag_audit_and_stop_state_are_visible(material_window, monkeypatch):
    from pathlib import Path
    from scatelier.gui.widgets.analysis_workspace import _analysis_notes
    monkeypatch.setattr(i18n, "_current_language", "zh")
    path = Path(material_window.context.output_dir) / "doublet_tag_audit.csv"
    path.write_text("sample,tag,cells,tested,excluded_qc,excluded_doublets,retained\nA,doublet,15,13,2,3,10\n")
    ws = material_window._pages["s04_filter"]._workspace
    ws.set_results(StepResult.ok(artifacts={
        "tables": [str(path)], "doublet_tag_counts": {"doublet": {"cells": 15, "retained": 10}}}))
    assert "10/15" in ws.result_summary.toPlainText()
    assert ws.table.model().index(0, 1).data() == "双细胞标签"
    assert ws.table.model().index(0, 3).data(Qt.ToolTipRole) == "13"
    notes = _analysis_notes("s02_qc", {"qc_method": "adaptive", "qc_mt_upper": 6.03,
                            "qc_loss_signal": dict(proxy="NK Cells", cells=120, flagged=15, library_pct=3.)})
    assert "硬上限" in " ".join(notes) and "15/120" in notes[0]
    panel = material_window._progress_panel
    panel.set_running(True)
    panel.set_progress(0, i18n.t("Downloading reference models. The first run may take several minutes."))
    assert panel._progress_bar.maximum() == 0
    panel.set_stopping("stopping")
    panel.set_progress(75, "late update")
    assert panel._status_label.text() == "stopping" and not panel._stop_btn.isEnabled()
    panel.set_cancelled()
    assert panel._progress_bar.maximum() == 100
    panel.set_running(True)
    panel.set_progress(25, "new run")
    assert panel._status_label.text() == "new run"


def test_graph_review_reopens_with_applied_counts_only(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    ws = material_window._pages["s04_filter"]._workspace
    info = dict(boundary_version="boundary-v2", graph_guard_status="accepted",
                boundary_retained=3, boundary_removed=2, proposed_admissions=3, proposed_removals=2)
    ws.set_results(StepResult.ok(metrics=info))
    assert "补回 3 个" in ws.result_summary.toPlainText()
    info.update(graph_guard_status="blocked", boundary_retained=0, boundary_removed=0)
    ws.set_results(StepResult.ok(metrics=info, warnings=["Graph stability criteria not met. Default filtering retained."]))
    text = ws.result_summary.toPlainText()
    assert "补回 3 个" not in text and "保留默认过滤结果" in text


def test_qc_translates_both_fresh_and_reopened_headlines(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    ws = material_window._pages["s02_qc"]._workspace
    messages = ["QC preview: 1,222 cells retained; 140 flagged. Apply recommendations in Filter Cells."]
    counts = {"n_cells_before": 1222, "n_flagged": 140}
    ws.set_results(StepResult.ok(messages=messages, artifacts=counts))
    fresh = ws.result_summary.toPlainText()
    assert "质控预览" in fresh and "1,222" in fresh and "140" in fresh
    ws.set_results(StepResult.ok(messages=messages, metrics=counts))
    assert ws.result_summary.toPlainText() == fresh
    assert messages[0].startswith("QC preview:")


def test_qc_preview_and_reopened_review_are_distinct(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    ws = material_window._pages["s02_qc"]._workspace
    data = dict(n_cells_before=600, n_flagged=20, qc_mt_candidates=8, qc_mt_upper=9.41)
    ws.set_results(StepResult.ok(artifacts=data))
    preview = ws.result_summary.toPlainText()
    assert "8 个可做线粒体复核" in preview and "复核保留" not in preview
    data.update(qc_method="adaptive_mt", n_flagged=12, qc_mt_kept=8)
    ws.set_results(StepResult.ok(metrics=data))
    reopened = ws.result_summary.toPlainText()
    assert "复核保留 8" in reopened and "复核前 MT% 上限" in reopened and "双细胞阈值" in reopened
    assert "可做线粒体复核" not in reopened


@pytest.mark.parametrize(("key", "name", "table"), [
    ("s02_qc", "qc_lineage_retention.csv",
     "sample,rna_proxy,cells,mt_loss_pct,library_mt_loss_pct,adaptive_mt_only,peer_limit\na,NK,200,8,2,16,17\n"),
    ("s02_qc", "qc_reference_retention.csv",
     "sample,reference,cells,pass_pct,fixed_failed,adaptive_only,boundary_retained\na,DC,100,94,2,4,3\n"),
    ("s03_doublets", "doublet_candidates.csv",
     "cell_id,sample,doublet_score,doublet_cross_score\nid1,a,0.42,0.72\n"),
    ("s10_annotation", "stable_composition.csv",
     "library,cell_type,primary,tag_supported,sensitivity_only\na,T,12,1,13\n"),
    ("s10_annotation", "stable_review.csv",
     "cell_id,library,hash_tag,review_status,suggestion\nid1,a,doublet,tag_conflict,T\n"),
    ("s10_annotation", "partition_review.csv",
     "cluster,before,after,decision,votes,cell_id\n0,Unknown,T,consensus,4,id1\n"),
    ("s10_annotation", "partition_review.csv",
     "cluster,before,after,decision,votes,cell_id,local_label,near_support,wide_support\n0,Unknown,T,neighborhood,2,id1,T,6,14\n"),
    ("s10_annotation", "partition_review.csv",
     "cluster,before,after,decision,votes,cell_id,graph_confidence,graph_votes,reference_family,reference_conflict,cell_proposal\n"
     "0,T,T,review,2,id1,low,1,NK Cells,True,T Cells\n"),
])
def test_optional_review_tables_clear_on_rerun(material_window, tmp_path, key, name, table):
    directory = tmp_path / "outputs"
    directory.mkdir(exist_ok=True)
    path = directory / name
    path.write_text(table)
    material_window._navigate_to_page(key)
    ws = material_window._pages[key]._workspace
    ws.set_results(StepResult.ok(artifacts={"tables": [str(path)]}))
    assert ws.table.model().rowCount() == 1
    model = ws.table.model()
    columns = table.splitlines()[0].split(",")
    if "reference_conflict" in columns:
        # The reference cell displays disagreement inline, not as a raw Boolean.
        columns.remove("reference_conflict")
        fields = [key for key, _ in model.fields]
        assert model.index(0, fields.index("reference_family")).data() == i18n.t("Disagrees: {label}").format(label="NK Cells")
        assert model.index(0, fields.index("graph_confidence")).data() == i18n.t("Low support")
        assert model.index(0, fields.index("cell_proposal")).data() == "T Cells"
    assert model.columnCount() == len(columns)
    ws.set_results(StepResult.ok(artifacts={"tables": []}))
    assert not ws.table.sources and ws.table.model() is None and not ws.table_toggle.isVisible()


def test_qc_cap_restore_and_preview(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    window = material_window
    window.context.params["s02_qc"] = {"cap_high_rna": False}
    window._set_context(window.context, "Restore")
    page = window._pages["s02_qc"]
    fields = page._param_editor._widgets
    page._param_editor._advanced_toggle.setChecked(True)
    assert not fields["cap_high_rna"].isChecked()
    for name in ("max_ncount", "max_nfeature"):
        assert fields[name].parentWidget().isHidden()
    fields["cap_high_rna"].click()
    for name in ("max_ncount", "max_nfeature"):
        assert not fields[name].parentWidget().isHidden()
    page._workspace.set_results(StepResult.ok(artifacts={
        "n_cells_before": 100, "n_flagged": 4, "qc_high_rna_only": 0,
        "qc_mt_available": False, "cap_high_rna": False,
        "qc_directions": {"total_counts": {"below_lower": 3, "above_upper": 0, "nonfinite": 1}},
    }))
    preview = page._workspace.result_summary.toPlainText()
    assert "预计保留 96" in preview and "总计数: 3 / 关 / 1" in preview and "MT%: 不可用" in preview


def test_reopened_compatibility_notice_is_not_an_annotation_warning(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    ws = material_window._pages["s10_annotation"]._workspace
    ws.set_results(StepResult.ok(
        messages=["Compatibility: scikit-learn 0.24.1 (model) / 1.9.0 (local). Review predictions."],
        warnings=["54 cells lacked sufficient model support and remain Unknown."],
        artifacts={"unassigned_cells": 54, "sklearn_training": "0.24.1", "sklearn_runtime": "1.9.0"},
    ))
    text = ws.result_summary.toPlainText()
    assert text.count("警告:") == 1 and text.index("54 个细胞的模型支持不足") < text.index("环境兼容：")


def test_figure_picker_and_ambient_correction_share_space(material_window, tmp_path):
    from PySide6.QtGui import QImage
    material_window._navigate_to_page("s02_qc")
    page = material_window._pages["s02_qc"]
    ws = page._workspace
    files = [tmp_path / "a.png", tmp_path / "b.png"]
    for path in files:
        image = QImage(100, 100, QImage.Format_RGB32)
        image.fill(Qt.white)
        assert image.save(str(path))
    page.set_results(StepResult(success=True, artifacts={"figures": files}))
    assert ws.figure_choice.isVisible() and ws.figure_choice.count() == 2
    ws.figure_choice.activated.emit(1)
    assert ws.figure_viewer._source_path == files[1]
    page._ambient_toggle.click()
    assert not ws.figure_viewer.isVisible()
    ws.help_toggle.click()
    assert not page._ambient_toggle.isChecked() and ws.figure_viewer.isHidden()
    ws.help_toggle.click()
    assert ws.figure_viewer.isVisible()
    page.set_results(StepResult(success=True, artifacts={"figures": files[:1]}))
    assert not ws.figure_choice.isVisible()
    ws.clear_results()
    assert ws.figure_choice.count() == 0


def test_marker_cutoff_preserves_small_values(material_window):
    material_window._navigate_to_page("s09_markers")
    editor = material_window._pages["s09_markers"]._param_editor
    for cutoff in (0.000001, 0.0001, 0.05):
        editor.set_values({"padj_threshold": cutoff})
        assert editor.get_values()["padj_threshold"] == cutoff
        spin = editor._widgets["padj_threshold"]
        assert spin.locale().toDouble(spin.text()) == (cutoff, True)


def test_open_reports_missing_checkpoint_separately_from_absent_project(material_window, monkeypatch, tmp_path):
    folder = tmp_path / "missing"
    folder.mkdir()
    messages = []
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: str(folder))
    monkeypatch.setattr(QMessageBox, "warning", lambda parent, title, message: messages.append(message))
    material_window._on_open_project()
    assert i18n.t("No project file found in") in messages[-1]
    ctx = AnalysisContext(project_dir=str(folder))
    ctx.checkpoint_paths["s10_annotation"] = "checkpoints/missing.h5ad"
    ctx.save_project_file()
    material_window._on_open_project()
    assert len(messages) == 2 and "s10_annotation" in messages[-1]
    assert i18n.t("No project file found in") not in messages[-1]


def test_all_navigation_fits_without_unnecessary_scroll(material_window):
    nav = material_window._nav_tree
    assert nav.verticalScrollBar().maximum() == 0
    assert nav.horizontalScrollBar().maximum() == 0
    for index in range(nav.topLevelItemCount()):
        item = nav.topLevelItem(index)
        assert nav.fontMetrics().horizontalAdvance(item.text(0)) < nav.viewport().width() - 18


def test_glass_is_reserved_for_controls_not_plot_content(material_window):
    surfaces = material_window.findChildren(GlassSurface)
    assert set(surfaces) == {material_window._sidebar, material_window._toolbar, material_window._inspector,
                             material_window._progress_panel, material_window._llm_panel}
    assert not any(surface.isAncestorOf(material_window._stack) for surface in surfaces)
    assert not material_window._stack.findChildren(GlassSurface)
    apply_appearance(material_window, DisplayPreferences(reduce_transparency=True))
    assert all(surface._solid for surface in surfaces)
    apply_appearance(material_window, DisplayPreferences(increase_contrast=True))
    assert all(surface._solid for surface in surfaces)


def test_home_starts_with_project_actions_not_provider_settings(material_window):
    home = material_window._pages["home"]
    assert not home._settings_toggle.isChecked()
    assert home._settings_box.isHidden()
    assert home._new_project_btn.isVisible() and home._open_project_btn.isVisible()
    home._settings_toggle.click()
    QApplication.processEvents()
    assert not home._settings_box.isHidden()
    assert home._ui_lang.isVisible() and home._llm_provider.isVisible()


def test_broad_evidence_and_stable_marker_ids(material_window, tmp_path):
    material_window._navigate_to_page("s10_annotation")
    page = material_window._pages["s10_annotation"]
    page._param_editor.set_values({"method": "score_cluster", "marker_set": "multi_tissue"})
    assert page._reference_note.isVisible()
    ws = page._workspace
    summary = tmp_path / "outputs/cell_type_summary.csv"
    labels = tmp_path / "outputs/cluster_annotation_labels.csv"
    summary.write_text("cell_type,n_cells,pct\nUnknown,5,100\n")
    labels.write_text("cluster,annotation_label,best_label,second_label,best_score,margin\n0,Unknown,T Cells,NK Cells,0.5,0.01\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(summary), str(labels)]}))
    assert ws.table.choice.currentData() == summary.name
    idx = ws.table.choice.findData(labels.name)
    assert idx >= 0
    ws.table.choice.activated.emit(idx)
    model = ws.table.model()
    assert model.index(0, 1).data() == "Unknown" and model.index(0, 3).data() == "NK Cells"
    material_window._navigate_to_page("s09_markers")
    ws = material_window._pages["s09_markers"]._workspace
    path = tmp_path / "outputs/all_markers.csv"
    path.write_text("group,names,display_name\n0,ENSG123,CD3D\n")
    ws.set_results(StepResult.ok(artifacts={"marker_csv": str(path)}))
    gene = ws.table.model().index(0, 1)
    assert gene.data() == "CD3D" and gene.data(Qt.ToolTipRole) == "ENSG123"


def test_marker_underflow_display_keeps_original_csv(material_window, tmp_path):
    material_window._navigate_to_page("s09_markers")
    ws = material_window._pages["s09_markers"]._workspace
    path = tmp_path / "outputs/all_markers.csv"
    path.write_text("group,names,pvals_adj\n0,A,0.0\n0,B,1.1e-310\n")
    ws.set_results(StepResult.ok(artifacts={"marker_csv": str(path)}))
    model = ws.table.model()
    assert model.index(0, 2).data() == i18n.t("Underflow")
    assert model.index(0, 2).data(Qt.ToolTipRole) == "0.0"
    assert model.index(1, 2).data() == "1.1e-310"
    assert "0,A,0.0" in path.read_text()


def test_close_returns_to_empty_home_and_preserves_saved_files(material_window, monkeypatch, tmp_path):
    window = material_window
    window._navigate_to_page("s09_markers")
    ws = window._pages["s09_markers"]._workspace
    path = tmp_path / "outputs" / "all_markers.csv"
    path.write_text("group,names,pvals_adj\n0,CD3D,0.01\n")
    ws.set_results(StepResult.ok(artifacts={"marker_csv": str(path)}))
    model = ws.table.model()
    window._log("old project")
    window.context.save_project_file()
    saved = (tmp_path / "project.scatelier").read_bytes()
    count = window._forms.count()
    with monkeypatch.context() as patch:
        patch.setattr(window, "operation_in_progress", lambda: True)
        window._close_project_action.trigger()
        assert window.context is not None
    window._close_project_action.trigger()
    assert window.context is None and window._get_current_page_key() == "home"
    assert not window._close_project_action.isEnabled() and not window._log_messages
    assert window._forms.count() == count and model.file.closed
    assert not window._pages["setup"]._data_path.text()
    assert not window._pages["home"]._project_path.text()
    assert (tmp_path / "project.scatelier").read_bytes() == saved
    window.open_project_folder(str(tmp_path))
    assert window.context and window._close_project_action.isEnabled()


def test_settings_shortcut_and_language_restart_keep_project(material_window, monkeypatch):
    import os
    from scatelier.gui import pages

    window = material_window
    window._navigate_to_page("setup")
    window.resize(1024, 700)
    window._settings_btn.click()
    QApplication.processEvents()
    home = window._pages["home"]
    combo = home._ui_lang
    assert home.isVisible() and combo.isVisible()
    assert [combo.itemText(i) for i in range(combo.count())] == ["English", "简体中文"]
    assert not combo.visibleRegion().isEmpty()
    calls = []
    def confirm(dialog):
        assert {button.text() for button in dialog.buttons()} == {"重新启动", "取消"}
        next(b for b in dialog.buttons() if b.text() == "重新启动").click()
    monkeypatch.setattr(pages, "set_language", lambda lang: None)
    monkeypatch.setattr(os, "execve", lambda exe, args, env: calls.append(env))
    monkeypatch.setattr(i18n, "_current_language", "en")
    combo.blockSignals(True)
    combo.setCurrentIndex(0)
    combo.blockSignals(False)
    monkeypatch.setattr(QMessageBox, "exec", confirm)
    combo.setCurrentIndex(1 - combo.currentIndex())
    assert calls[0]["SCATELIER_RESUME_AFTER_LANGUAGE_CHANGE"] == window.context.project_dir


@pytest.mark.parametrize("language", ["zh", "en"])
def test_hdf5_format_name_and_stored_identifier(material_window, monkeypatch, language):
    from scatelier.gui.pages import SetupPage

    monkeypatch.setattr(i18n, "_current_language", language)
    page = SetupPage()
    combo = page._data_type
    combo.setCurrentIndex(combo.findData("10X HDF5 (.h5)"))
    assert combo.currentText() == "10X HDF5 (.h5)"
    combo.setItemText(combo.currentIndex(), "Translated")
    assert page.get_params()["data_type"] == "10X HDF5 (.h5)"
    page.deleteLater()


def test_result_table_pages_saves_full_file_and_clears_with_log(material_window, tmp_path, monkeypatch):
    from PySide6.QtCore import QModelIndex

    window = material_window
    window._navigate_to_page("s09_markers")
    ws = window._pages["s09_markers"]._workspace
    path = tmp_path / "outputs" / "all_markers.csv"
    path.write_text("group,names,pvals_adj\n" + "2,MS4A1,0.0000147293\n" * 622)
    ws.set_results(StepResult.ok(artifacts={"marker_csv": str(path)}))
    model = ws.table.model()
    assert ws.table.isVisible() and model.rowCount() == 200
    assert model.index(0, 1).data() == "MS4A1"
    model.fetchMore(QModelIndex())
    assert model.rowCount() == 400
    saved = tmp_path / "export.csv"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(saved), ""))
    ws.save_table.click()
    assert saved.read_bytes() == path.read_bytes()
    window._log("Previous project")
    window._set_context(AnalysisContext(project_dir=str(tmp_path / "next")), "Open")
    assert model.file.closed and ws.table.model() is None
    assert "Previous project" not in window._log_viewer.toPlainText()
    assert "Previous project" not in window._log_messages


def test_project_drop_accepts_one_local_project_only(material_window, tmp_path, monkeypatch):
    from PySide6.QtCore import QMimeData, QUrl
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(tmp_path))])
    assert material_window._dropped_project(mime) is None
    file = tmp_path / "project.scatelier"
    file.write_text("{}")
    assert material_window._dropped_project(mime) == tmp_path
    mime.setUrls([QUrl.fromLocalFile(str(file))])
    assert material_window._dropped_project(mime) == tmp_path
    mime.setUrls([QUrl.fromLocalFile(str(file))] * 2)
    assert material_window._dropped_project(mime) is None
    mime.setUrls([QUrl("https://example.org/project.scatelier")])
    assert material_window._dropped_project(mime) is None
    mime.setUrls([QUrl.fromLocalFile(str(file))])
    monkeypatch.setattr(material_window, "operation_in_progress", lambda: True)
    assert material_window._dropped_project(mime) is None


def test_cell_review_filters_view_but_exports_whole_selected_file(material_window, tmp_path, monkeypatch):
    material_window._navigate_to_page("s10_annotation")
    ws = material_window._pages["s10_annotation"]._workspace
    broad, sub, detail = [tmp_path / "outputs" / f for f in
                          ("cell_type_summary.csv", "subtype_summary.csv", "celltypist_evidence.csv")]
    broad.write_text("cell_type,n_cells,pct\nB,3,100\n")
    sub.write_text("cell_type,n_cells,pct\nMemory,3,100\n")
    detail.write_text("cell_id,cell_type,celltypist_confidence\na,B,0.7\nb,B,0.6\nc,B,0.9\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(p) for p in (sub, detail, broad)]}))
    assert ws.table.model().index(0, 0).data() == "B"
    ws.table.choice.activated.emit(1)
    assert ws.table.model().index(0, 0).data() == "Memory"
    ws.table.choice.activated.emit(2)
    ws.table.limit.setValue(.6)
    assert ws.save_table.text() == i18n.t("Export all")
    assert ws.table.model().rowCount() == 1 and ws.table.model().index(0, 0).data() == "b"
    target = tmp_path / "export.csv"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *_: (str(target), ""))
    ws.save_table.click()
    assert target.read_bytes() == detail.read_bytes()
    ws.table.limit.setValue(0)
    assert ws.table.empty.isVisible()
    sub.unlink()
    ws.table.choice.activated.emit(1)
    assert ws.table.model() is None and not ws.save_table.isEnabled()
    ws.table.choice.activated.emit(0)
    assert ws.save_table.isEnabled() and ws.table.limit.isHidden()
    assert not ws.save_table.text()


def test_transfer_shows_evidence_without_extra_options(material_window, tmp_path, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    material_window.context.adata.obs["leiden"] = "0"
    material_window._navigate_to_page("s10_annotation")
    page = material_window._pages["s10_annotation"]
    page._param_editor.set_values({"method": "immune_transfer", "immune_tissue": "lung", "min_confidence": .3})
    assert set(page.get_params()) == {"method", "cluster_key"}
    assert "肺图谱" in page._reference_note.text()
    ws = page._workspace
    review = tmp_path / "outputs/rare_review.csv"
    review.write_text("celltypist_label,transfer_before,cell_type,transfer_reason,transfer_markers\n"
                      "ILC,ILC,NK cells,nk_support,GNLY;KLRD1\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)], "transfer_version": "immune-transfer-v1",
                                            "transfer_changed": 1}))
    assert "图谱复核调整 1" in ws.result_summary.toPlainText()
    model = ws.table.model()
    assert model.index(0, 3).data() == "NK 证据"
    assert model.index(0, 3).data(Qt.ToolTipRole) == "GNLY, KLRD1"
    review.write_text("cell_type,transfer_reason,transfer_markers,panel_status\n"
                      "Granulocytes,granulocyte,FCGR3B;CXCR1;CSF3R,structural_gap\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.index(0, 1).data() == "粒细胞证据"
    assert model.index(0, 1).data(Qt.ToolTipRole) == "FCGR3B, CXCR1, CSF3R"
    assert model.index(0, 2).data() == "组织面板不足"
    review.write_text("cell_type,lineage_signal,panel_status\n"
                      "Monocytes,granulocyte_review,granulocyte_gap\n"
                      "Macrophages,sparse_myeloid,supported\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.index(0, 1).data() == "待核对粒细胞"
    assert "没有据此改判" in model.index(0, 1).data(Qt.ToolTipRole)
    assert model.index(1, 1).data() == "髓系证据稀少"
    assert "不代表" in model.index(1, 2).data(Qt.ToolTipRole)
    review.write_text("cell_type,lineage_signal,granulocyte_support\n"
                      "Granulocytes,granulocyte_reference,0.9999999\nUnknown,glial,\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.index(0, 1).data() == "低 RNA 参考"
    assert model.index(0, 2).data() == ">0.9999"
    assert "不是准确率" in model.index(0, 2).data(Qt.ToolTipRole)
    assert model.index(1, 1).data() == "胶质细胞信号"
    review.write_text("cell_type,axis_review,axis_before,axis_prediction,axis_position,axis_support\n"
                      "Monocytes,disagreed,Monocytes,Macrophages,0.72654,0.62188\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)], "transfer_version": "immune-transfer-v1",
                                            "transfer_changed": 0, "axis_version": "myeloid-axis-v1",
                                            "axis_scored": 1, "axis_disagreed": 1, "axis_revised": 0}))
    assert "本步改判 0 个，另有 1 个分歧" in ws.result_summary.toPlainText()
    model = ws.table.model()
    assert model.index(0, 1).data() == "有分歧，保留原判"
    assert model.index(0, 4).data() == "0.7265"
    assert "分化时间" in model.index(0, 4).data(Qt.ToolTipRole)
    assert "不是最终标签" in model.index(0, 5).data(Qt.ToolTipRole)
    review.write_text("cell_type,deep_fit,deep_review,deep_before,deep_label,deep_similarity\n"
                      "Monocytes,matched,switch,Macrophages,Monocytes,0.9534\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.headerData(1, Qt.Horizontal, Qt.DisplayRole) == "图谱适用性"
    assert model.index(0, 2).data() == "跨组织改判"
    assert model.index(0, 3).data() == "Macrophages"
    assert "不是准确率" in model.index(0, 5).data(Qt.ToolTipRole)
    review.write_text("cell_type,label_check,pooled_support,cohort_spread,gate_contrast\n"
                      "Monocytes,gate,0.99999,0.18,0.19\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.index(0, 1).data() == "分选对照分歧"
    assert model.index(0, 2).data() == ">0.9999"
    assert "实测准确率" in model.index(0, 2).data(Qt.ToolTipRole)
    assert "置信区间" in model.index(0, 3).data(Qt.ToolTipRole)
    assert "蛋白测量" in model.index(0, 4).data(Qt.ToolTipRole)
    review.write_text("cell_type,axis_review,axis_before,endpoint_mean,endpoint_min\n"
                      "Monocytes,consensus,Macrophages,0.8,0.61\n"
                      "Macrophages,recovered,Unknown,0.76,0.42\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)]}))
    model = ws.table.model()
    assert model.index(0, 1).data() == "跨组织改判"
    assert model.index(1, 1).data() == "暂定补注"
    assert "不是准确率" in model.index(1, 4).data(Qt.ToolTipRole)
    samples = review.with_name("sample_review.csv")
    samples.write_text("sample,mixed,gap,cells,structural_pct,monocytes,macrophages,original_error,candidate_error\n"
                       "A,True,True,72,38,8,17,0.13,0.12\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(samples)]}))
    model = ws.table.model()
    assert ws.table.choice.currentText() == "分样本复核"
    assert model.index(0, 1).data() == "疑似混合 / 支持度偏差"
    assert model.headerData(4, Qt.Horizontal, Qt.DisplayRole) == "参考单核细胞"
    assert model.headerData(5, Qt.Horizontal, Qt.DisplayRole) == "参考巨噬细胞"
    assert "不改写预测" in model.index(0, 7).data(Qt.ToolTipRole)


def test_rare_review_keeps_evidence_and_hides_irrelevant_fields(material_window, tmp_path, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    material_window.context.adata.obs["leiden"] = "1"
    material_window.context.params["s10_annotation"] = {"cluster_key": ""}
    material_window._navigate_to_page("s10_annotation")
    page = material_window._pages["s10_annotation"]
    page._param_editor.set_values({"method": "rare_immune", "min_confidence": .3})
    assert set(page.get_params()) == {"method", "cluster_key", "immune_tissue"}
    assert page.get_params()["immune_tissue"] == "general"
    assert page.get_params()["cluster_key"] == "leiden"
    page._param_editor.set_values({"immune_tissue": "lung"})
    assert page.get_params()["immune_tissue"] == "lung"
    assert page.get_params()["state_mapping"] is False
    page._param_editor.set_values({"state_mapping": True})
    assert page.get_params()["state_mapping"] is True
    page._param_editor.set_values({"immune_tissue": "general"})
    assert "state_mapping" not in page.get_params()
    page._param_editor.set_values({"immune_tissue": "lung"})
    assert page.get_params()["cluster_key"] == "leiden"
    assert "实验性" in page._reference_note.text()
    ws = page._workspace
    detail = tmp_path / "outputs/celltypist_evidence.csv"
    review = detail.with_name("rare_review.csv")
    text = "cell_id,cell_type,celltypist_label,celltypist_confidence,rare_rule,rare_markers\na,DC,DC,0.98,monocyte,CD14;FCN1\n"
    detail.write_text(text)
    review.write_text(text)
    ws.set_results(StepResult.ok(artifacts={"tables": [str(detail), str(review)],
                                            "rare_adjusted": 0, "rare_conflicts": 1}))
    assert "保留原判" in ws.result_summary.toPlainText()
    ws.table.choice.activated.emit(ws.table.choice.findData(detail.name))
    ws.table.limit.setValue(.5)
    assert ws.table.empty.isVisible()
    ws.table.choice.activated.emit(ws.table.choice.findData(review.name))
    assert ws.table.limit.isHidden() and ws.table.model().rowCount() == 1
    assert ws.table.model().index(0, 2).data() == "DC 与单核证据冲突"
    assert ws.table.model().index(0, 3).data(Qt.ToolTipRole) == "CD14, FCN1"
    ws.table.clear()
    review.write_text("cell_id,celltypist_label,myeloid_label,resident_markers,rare_rule,myeloid_score\n"
                      "b,DC,DC2,C1QA;C1QB;C1QC,tissue:DC2,0.999999\n"
                      "c,DC,DC2,C1QA;C1QB;C1QC,,0.7\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(review)], "immune_tissue": "lung",
                                            "dc2_overlap": 2, "tissue_updates": 1, "dc2_calls": 2,
                                            "rare_adjusted": 0, "rare_conflicts": 0}))
    assert "建议复核" in ws.result_summary.toPlainText()
    model = ws.table.model()
    assert [model.index(0, i).data() for i in range(4)] == [
        "DC", "DC2", "C1QA, C1QB, C1QC", "组织参考"]
    assert model.index(0, 5).data() == ">0.9999"
    assert model.index(1, 3).data() == "保留原判"


def test_review_priority_is_not_a_joint_call(material_window, tmp_path):
    directory = tmp_path / "outputs"
    directory.mkdir(exist_ok=True)
    path = directory / "doublet_candidates.csv"
    path.write_text("cell_id,tier,doublet_priority\na,candidate,True\nb,candidate,False\n")
    material_window._navigate_to_page("s03_doublets")
    ws = material_window._pages["s03_doublets"]._workspace
    ws.set_results(StepResult.ok(artifacts={"tables": [str(path)], "priority_candidates": 1}))
    model = ws.table.model()
    assert model.index(0, 1).data() == i18n.t("Review first")
    assert model.index(1, 1).data() == i18n.t("Review candidate")


def test_retest_only_for_compatible_library_and_filter(material_window):
    material_window._navigate_to_page("s04_filter")
    page = material_window._pages["s04_filter"]
    data = material_window.context.adata
    data.obs["qc_pass"] = True
    data.uns["scatelier_qc"] = dict(method="adaptive", batch_key="sample")
    data.uns["scatelier_doublets"] = dict(boundary_ready=True, batch_key="other")
    page.refresh_data()
    assert "boundary_review" not in page.get_params()
    data.uns["scatelier_doublets"]["batch_key"] = "sample"
    page.refresh_data()
    assert page.get_params()["boundary_review"] is False
    page._param_editor.set_values({"boundary_review": True})
    assert page.get_params()["boundary_review"] is True
    page._param_editor.set_values({"filter_candidates": True})
    assert "boundary_review" not in page.get_params()


def test_mixture_filter_only_shown_for_detected_calls(material_window):
    material_window._navigate_to_page("s04_filter")
    page = material_window._pages["s04_filter"]
    assert "filter_mixture" not in page.get_params()
    material_window.context.adata.uns["scatelier_doublets"] = {"mix_recovered": 2}
    page.refresh_data()
    assert page.get_params()["filter_mixture"] is False
    page._param_editor.set_values({"filter_mixture": True})
    assert page.get_params()["filter_mixture"] is True
    page._param_editor.set_values({"filter_recovered": False})
    assert "filter_mixture" not in page.get_params()
    page._param_editor.set_values({"filter_recovered": True, "filter_doublets": False})
    assert "filter_mixture" not in page.get_params()
    assert "filter_candidates" not in page.get_params()


def test_filter_thresholds_follow_effective_mode(material_window):
    material_window.context.adata.obs["qc_pass"] = True
    material_window._navigate_to_page("s04_filter")
    page = material_window._pages["s04_filter"]
    assert "min_genes" not in page.get_params()
    page._param_editor.set_values({"filter_mode": "manual", "min_genes": 321})
    assert page.get_params()["min_genes"] == 321
    mode = page._param_editor._widgets["filter_mode"]
    mode.setCurrentIndex(mode.findData("qc_recommendations"))
    assert "min_genes" not in page.get_params()
    del material_window.context.adata.obs["qc_pass"]
    page.refresh_data()
    assert page.get_params()["min_genes"] == 321


def test_dc2_audit_is_read_only_and_bilingual(material_window, tmp_path, monkeypatch):
    window = material_window
    window._navigate_to_page("s10_annotation")
    ws = window._pages["s10_annotation"]._workspace
    directory = tmp_path / "outputs"
    directory.mkdir(exist_ok=True)
    path = directory / "dc2_review.csv"
    path.write_text("cell_id,dc2_review,myeloid_label,dc2_tail,non_dc2_tail\n"
                    "c01,conflict,DC2,0.01,0.2\nc02,candidate,DC,0.65,0.009\n")
    for language, label in (("en", "Possible missed DC2"), ("zh", "可能漏注 DC2")):
        monkeypatch.setattr(i18n, "_current_language", language)
        ws.set_results(StepResult.ok(artifacts={"tables": [str(path)]}))
        model = ws.table.model()
        assert model.index(1, 0).data() == label and model.index(1, 1).data() == "DC"
        assert model.index(0, 2).data() == "1.000%"
        assert model.index(1, 3).data(Qt.ToolTipRole)
        assert ws.table.limit.isHidden()
        ws.table.clear()


def test_unusual_pairs_are_not_hidden_by_score_filter(material_window, tmp_path, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    material_window._navigate_to_page("s10_annotation")
    ws = material_window._pages["s10_annotation"]._workspace
    detail = tmp_path / "outputs/celltypist_evidence.csv"
    review = detail.with_name("atypical_pairs.csv")
    pairs = detail.with_name("subtype_pairs.csv")
    pairs.write_text("subtype,broad,cells,pct,usual\nMemory,B,5,83.33,True\nMemory,T,1,16.67,False\n")
    detail.write_text("cell_id,cell_type,celltypist_confidence\na,T,0.9999995\n")
    review.write_text("cell_id,cell_type,celltypist_confidence,usual_broad_label\na,T,0.9999995,B\n")
    ws.set_results(StepResult.ok(artifacts={"tables": [str(detail), str(review), str(pairs)], "atypical_pairs": 1,
                                             "lineage_review_pct": 5.0,
                                             "unassigned_cells": 0}))
    assert "待复核组合" in ws.result_summary.toPlainText()
    assert "未自动合并" in ws.result_summary.toPlainText()
    index = ws.table.model().index(0, 2)
    assert index.data() == ">0.9999" and index.data(Qt.ToolTipRole) == "0.9999995"
    ws.table.limit.setValue(.8)
    assert ws.table.empty.isVisible()
    ws.table.choice.activated.emit(1)
    assert ws.table.limit.isHidden() and not ws.table.filtered_cells()
    assert ws.table.model().rowCount() == 1 and ws.table.model().index(0, 2).data() == "B"
    ws.table.choice.activated.emit(2)
    assert ws.table.model().rowCount() == 2 and ws.table.model().index(0, 0).data() == "Memory"
    assert ws.table.limit.isHidden() and ws.table.choice.currentText() == "亚型与大类对照"
    assert not ws.save_table.text()
    ws.table.choice.activated.emit(0)
    assert ws.table.empty.isVisible() and ws.table.filtered_cells()


@pytest.mark.parametrize("size", [(960, 640), (1200, 820)])
def test_gene_scores_receives_window_click_after_annotation(material_window, monkeypatch, size):
    window = material_window
    window.resize(*size)
    runs = []
    monkeypatch.setattr(window, "run_module", lambda key, params: runs.append(key))
    for _ in range(2):
        window._navigate_to_page("s10_annotation")
        window._navigate_to_page("s11_modules")
        QApplication.processEvents()
        button = window._progress_panel._run_btn
        pos = button.mapTo(window, button.rect().center())
        assert window.childAt(pos) is button
        window._notify("Project saved")
        QApplication.processEvents()
        assert window._progress_panel._notice.isVisible()
        assert button.mapTo(window, button.rect().center()) == pos
        QTest.mousePress(window.windowHandle(), Qt.LeftButton, pos=pos)
        window._status_bar.clearMessage()
        QApplication.processEvents()
        assert window._progress_panel._status_label.isVisible()
        QTest.mouseRelease(window.windowHandle(), Qt.LeftButton, pos=pos)
    assert runs == ["s11_modules", "s11_modules"]


def test_chinese_cycle_help_translates_regressors(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    entries = dict(material_window._pages["s06_cell_cycle"]._param_editor.help_entries())
    assert "S 期" in entries["回归细胞周期"]
    assert "线粒体" in entries["回归线粒体比例"]
    assert all("Regress" not in text and "False" not in text for text in entries.values())


def test_saved_labels_and_scores_switch_languages_without_changing_values(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    ws = material_window._pages["s10_annotation"]._workspace
    ws.set_results(StepResult.ok(messages=["9 个大类 · 大类未确定 0 个细胞，亚型未确定 33 个细胞",
                                           "混合群：5。已保留逐细胞标签。"],
        artifacts={"unassigned_cells": 0, "unassigned_subtypes": 33, "n_cell_types": 9, "mixed_clusters": ["5"]}))
    assert "9 broad types" in ws.result_summary.toPlainText()
    assert "1 (IDs: 5)" in ws.result_summary.toPlainText()
    ws = material_window._pages["s11_modules"]._workspace
    ws.set_results(StepResult.ok(warnings=["EMT：部分匹配（匹配 7/12，其中另有 0 个名称有歧义）。"]))
    assert "EMT: Partial match (7/12 matched" in ws.result_summary.toPlainText()


def test_result_table_ignores_unregistered_or_external_files(material_window, tmp_path):
    ws = material_window._pages["s10_annotation"]._workspace
    path = tmp_path / "cell_type_summary.csv"
    path.write_text("cell_type,n_cells,pct\nB,88,12.1\n")
    link = tmp_path / "outputs" / path.name
    link.symlink_to(path)
    for artifacts in ({}, {"tables": [str(path)]}, {"tables": [str(link)]}):
        ws.set_results(StepResult.ok(artifacts=artifacts))
        assert ws.table.model() is None
    link.unlink()
    link.write_bytes(path.read_bytes())
    ws.set_results(StepResult.ok(artifacts={"tables": [str(link)]}))
    assert ws.table.model().index(0, 0).data() == "B"
    ws.help_toggle.click()
    assert ws.table.isHidden() and ws.save_table.isHidden()


def test_chinese_summaries_for_older_projects(material_window, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "zh")
    assert i18n.t("&File") == "文件"
    ws = material_window._pages["s06_cell_cycle"]._workspace
    ws.set_results(StepResult.ok(messages=["Cell cycle scored: {'G1': np.int64(479)}"],
                                 metrics={"phase_counts": {"G1": 479, "G2M": 238}}))
    result = ws.result_summary.toPlainText()
    assert "G1：479" in result and "G2M：238" in result and "np.int" not in result
    ws = material_window._pages["s15_genepanel"]._workspace
    ws.set_results(StepResult.ok(messages=["Generated 5 figures for 4 genes"],
                                 metrics={"n_figures": 5, "n_genes": 4}))
    result = ws.result_summary.toPlainText()
    assert "Generated" not in result and "5" in result and "4" in result


def test_assistant_can_close_and_reopen_without_losing_messages(material_window):
    window = material_window
    window._assistant_btn.click()
    QApplication.processEvents()
    before = window._llm_panel._chat_display.toPlainText()
    assert window._llm_panel.isVisible() and window._assistant_btn.isChecked()
    window._llm_panel._close_btn.click()
    QApplication.processEvents()
    assert window._llm_panel.isHidden() and not window._assistant_btn.isChecked()
    window._assistant_btn.click()
    QApplication.processEvents()
    assert window._llm_panel._chat_display.toPlainText() == before


def test_parameter_explanations_are_available_without_repeating_under_every_field(material_window):
    workspace = material_window._pages["s18_knk"]._workspace
    editor = workspace.param_editor
    assert not workspace.help_toggle.isChecked()
    assert editor._widgets["max_cells"].toolTip()
    assert editor._widgets["max_cells"].accessibleDescription()
    explanation = editor._widgets["max_cells"].toolTip()
    assert not any(label.text() == explanation for label in editor.findChildren(QLabel))
    assert "Maximum Cells for GRN" in workspace.help_label.text() or "GRN 最大细胞数" in workspace.help_label.text()
    workspace.help_toggle.click()
    assert not workspace.help_box.isHidden()
    assert workspace.help_scroll.horizontalScrollBarPolicy() == Qt.ScrollBarAlwaysOff


def test_annotation_only_shows_settings_for_the_selected_method(material_window):
    window = material_window
    window._navigate_to_page("s10_annotation")
    page = window._pages["s10_annotation"]
    editor = page._param_editor
    assert editor._widgets["celltypist_model"].parentWidget().isHidden()
    editor.set_choices("cluster_key", ["leiden", "leiden_sub_1"], "leiden")
    assert "graph_reference" not in page.get_params()
    editor.set_values({"graph_reference": True, "cluster_key": "leiden"})
    assert page.get_params()["graph_reference"] is True
    editor.set_values({"cluster_key": "leiden_sub_1"})
    assert "graph_reference" not in page.get_params()
    editor.set_values({"cluster_key": "leiden"})
    method = editor._widgets["method"]
    method.setCurrentIndex(method.findData("celltypist"))
    assert "graph_reference" not in page.get_params()
    assert not editor._widgets["celltypist_model"].parentWidget().isHidden()
    assert editor._widgets["marker_set"].parentWidget().isHidden()


def test_short_navigation_is_bilingual(monkeypatch):
    from scatelier.gui.main_window import _build_pages_from_modules
    monkeypatch.setattr(i18n, "_current_language", "zh")
    labels = {key: text for key, text, _ in _build_pages_from_modules()}
    assert labels["s18_knk"] == "虚拟敲除" and labels["s10_annotation"] == "细胞注释"
    assert labels["s11_modules"] == "基因集评分"


def test_core_text_colors_meet_normal_text_contrast():
    def luminance(value):
        channels = [int(value[index:index + 2], 16) / 255 for index in (1, 3, 5)]
        linear = [part / 12.92 if part <= .04045 else ((part + .055) / 1.055)**2.4 for part in channels]
        return sum(weight * part for weight, part in zip((.2126, .7152, .0722), linear))
    for color in ("#20242b", "#555b65", "#0b57b5"):
        assert 1.05 / (luminance(color) + .05) >= 4.5


def test_progress_belongs_to_the_selected_step_not_the_previous_page(material_window):
    window = material_window
    window.context.step_results["s02_qc"] = {"status": "success", "success": True}
    window.context.step_results["s03_doublets"] = {"status": "failed", "success": False}
    for key, label, percent in (("s02_qc", "Complete", 100), ("s03_doublets", "Failed", 100), ("s18_knk", "Ready", 0)):
        window._navigate_to_page(key)
        assert window._progress_panel._status_label.text() == i18n.t(label)
        assert window._status_label.text() == i18n.t(label)
        assert window._progress_panel._progress_bar.value() == percent
    window.context.step_results["s02_qc"] = {"status": "skipped"}
    window._navigate_to_page("s02_qc")
    assert window._status_label.text() == i18n.t("Skipped")
    window._navigate_to_page("home")
    assert window._status_label.text() == i18n.t("Ready")
    window._navigate_to_page("s18_knk")
    assert window._status_label.text() == i18n.t("Ready")


@pytest.mark.parametrize("language", ["zh", "en"])
def test_home_lists_every_completed_step(material_window, monkeypatch, language):
    monkeypatch.setattr(i18n, "_current_language", language)
    context = material_window.context
    context.completed_steps = {f"custom_{index}" for index in range(9)}
    summary = material_window._pages["home"]._project_summary(context)
    assert i18n.t("Completed: {count} step(s)").format(count=9) in summary
    assert all(name in summary for name in context.completed_steps)
    context.step_results["custom_2"] = {"status": "skipped"}
    context.plugin_data["analysis_attempts"] = {"custom_3": {"status": "interrupted"}}
    summary = material_window._pages["home"]._project_summary(context)
    assert i18n.t("Completed: {count} step(s)").format(count=7) in summary
    assert summary.count("custom_2") == summary.count("custom_3") == 1


def test_soupx_setup_requires_consent_and_does_not_start_analysis(material_window, monkeypatch):
    from scatelier.engine.rbridge import environment
    from scatelier.engine.rbridge.manager import RManager
    from PySide6.QtTest import QTest

    window = material_window
    window.context.completed_steps.add("s02_qc")
    window._navigate_to_page("s02_qc")
    monkeypatch.setattr(RManager, "available", property(lambda self: True))
    monkeypatch.setattr(environment, "check_r_environment", lambda *args, **kwargs: {"Matrix": True, "jsonlite": True})
    installed, notices = [], []
    monkeypatch.setattr(environment, "prepare_soupx", lambda path: installed.append(path))
    monkeypatch.setattr(QMessageBox, "information", lambda *args: notices.append(args[2]))
    monkeypatch.setattr(QMessageBox, "question", lambda *args: QMessageBox.No)
    window.run_module("s02_ambient", {})
    assert not installed and window._soupx_setup is None
    monkeypatch.setattr(QMessageBox, "question", lambda *args: QMessageBox.Yes)
    window.run_module("s02_ambient", {})
    assert window._soupx_setup.wait(3000)
    QTest.qWait(10)
    assert len(installed) == 1 and len(notices) == 1
    assert window._worker is None and window._soupx_setup is None


def test_restored_annotation_method_updates_relevant_fields(material_window):
    window = material_window
    window.context.params["s10_annotation"] = {"method": "celltypist"}
    window._set_context(window.context, "Restore")
    page = window._pages["s10_annotation"]
    assert not page._param_editor._widgets["celltypist_model"].parentWidget().isHidden()
    assert page._param_editor._widgets["marker_set"].parentWidget().isHidden()


def test_detached_dialogs_use_the_same_readable_white_palette(material_window):
    dialog = QDialog(material_window)
    assert dialog.palette().color(QPalette.Window).name() == "#ffffff"
    assert dialog.palette().color(QPalette.Base).name() == "#ffffff"
    dialog.deleteLater()


def test_decimal_display_is_compact_without_losing_cutoff_precision(material_window):
    field = material_window._pages["s18_knk"]._param_editor._widgets["volcano_padj_thr"]
    assert field.text() == "0.05"
    field.setValue(.000125)
    assert field.text() == "0.000125" and field.value() == .000125


def test_reference_fields_and_download_consent(material_window, monkeypatch, tmp_path):
    window = material_window
    window._navigate_to_page("s10_annotation")
    page = window._pages["s10_annotation"]
    editor = page._param_editor
    params = {"method": "pbmc_reference"}
    editor.set_values(params)
    assert page._reference_note.isVisible()
    assert set(page.get_params()) == {"method", "cluster_key", "min_confidence"}
    assert editor._widgets["celltypist_model"].parentWidget().isHidden()
    assert editor._widgets["marker_set"].parentWidget().isHidden()
    monkeypatch.setenv("CELLTYPIST_FOLDER", str(tmp_path))
    dialogs = []
    monkeypatch.setattr(QMessageBox, "question", lambda *a: dialogs.append(a[2]) or QMessageBox.No)
    assert not window._confirm_reference_models([params])
    assert "Immune_All_High.pkl" in dialogs[0] and "Immune_All_Low.pkl" in dialogs[0]
    assert window._confirm_reference_models([{"method": "score_cluster"}])
    assert len(dialogs) == 1
    monkeypatch.setenv("SCATELIER_MODELS", str(tmp_path))
    editor.set_values({"method": "immune_transfer", "deep_reference": True})
    assert page.get_params()["deep_reference"] is True
    assert not window._confirm_reference_models(iter([page.get_params()]))
    assert "SCimilarity" in dialogs[-1] and "125 MB" in dialogs[-1]
    editor.set_values(params)
    assert "deep_reference" not in page.get_params()


def test_embedding_caption_has_the_measured_denominator(material_window):
    window = material_window
    data = window.context.adata
    data.obs["leiden"] = "0"
    data.obsm["X_umap"] = data.X[:, :2].copy()
    window._navigate_to_page("s08_clustering")
    page = window._pages["s08_clustering"]
    page.refresh_embedding()
    view = page.map_view
    view.gene = "GENE"
    view.expression = np.full(data.n_obs, np.nan)
    view.expression[:4] = [1, 0, 0, np.inf]
    view.refresh()
    assert "1/3" in view.status.text() and "33.3%" in view.status.text()
    assert int(view.positive.sum()) == 1
    view.expression[:] = np.nan
    view.refresh()
    assert "%" not in view.status.text() and not view.positive.any()


def test_gene_table_reflects_labels_added_to_open_dataset(material_window):
    window = material_window
    data = window.context.adata
    data.obs["leiden"] = "5"
    data.obsm["X_umap"] = data.X[:, :2].copy()
    window._navigate_to_page("s08_clustering")
    page = window._pages["s08_clustering"]
    page.refresh_embedding()
    assert page.map_view.by.count() == 1
    data.obs["cell_type"] = ["B"] * 70 + ["Plasma"] * 30
    data.obs["celltypist_subtype"] = "Subtype"
    window._update_workflow_tip()
    page.search_gene("CD3D")
    view = page.map_view
    assert view.by.count() == 3
    page._mode.setCurrentIndex(1)
    view.by.setCurrentIndex(1)
    QApplication.processEvents()
    for i, name in enumerate(("B", "Plasma")):
        assert view.table.item(i, 0).text() == name
        expected = int(view.positive[data.obs.cell_type.eq(name)].sum())
        assert int(view.table.item(i, 3).text()) == expected
    del data.obs["celltypist_subtype"]
    window._update_workflow_tip()
    assert page.map_view.by.count() == 2


def test_glass_backdrop_changes_but_solid_mode_stays_flat(material_window):
    from scatelier.gui.appearance import WorkspaceBackground
    base = WorkspaceBackground()
    base.resize(500, 330)
    panel = GlassSurface(base)
    panel.setGeometry(10, 10, 480, 310)
    panel.set_solid(False)
    base.show()
    QApplication.processEvents()

    def colors():
        image = panel.grab().toImage()
        return {image.pixelColor(x, y).name() for x in range(30, 440, 40) for y in range(30, 280, 40)}

    try:
        assert len(colors()) >= 6
        panel.set_solid(True)
        assert len(colors()) == 1
    finally:
        base.close()
        base.deleteLater()
