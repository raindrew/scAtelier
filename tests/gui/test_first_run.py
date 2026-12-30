"""Home actions must follow the active project, never launch a real step."""
from types import SimpleNamespace

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared import i18n
from scatelier.gui.guidance import cell_summary, continuation
from scatelier.gui.main_window import MainWindow


@pytest.fixture
def desktop():
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window.resize(1024, 700)
    window.show()
    app.processEvents()
    yield window
    window.close()
    window.deleteLater()
    app.processEvents()


def test_demo_cancel_collision_and_failure_are_safe(desktop, tmp_path, monkeypatch):
    from scatelier.cli import demo

    home = desktop._pages["home"]
    assert home._demo_btn.isVisible() and not home._branch_selector.isVisible()
    assert not desktop._continue_btn.isVisible()
    warnings = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: warnings.append(args[2]))
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: "")
    home._demo_btn.click()
    assert not warnings and desktop._demo_worker is None
    existing = tmp_path / "scAtelier Demo"
    existing.mkdir()
    (existing / "project.scatelier").write_bytes(b"keep")
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: str(tmp_path))
    home._demo_btn.click()
    assert (existing / "project.scatelier").read_bytes() == b"keep"
    assert len(warnings) == 1 and desktop._demo_worker is None

    def fail(destination, notify):
        raise RuntimeError("demo unavailable")

    monkeypatch.setattr(demo, "make_demo", fail)
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: str(existing))
    home._demo_btn.click()
    assert not home._new_project_btn.isEnabled() and desktop._demo_worker.wait(5000)
    QApplication.processEvents()
    assert warnings[-1] == "demo unavailable" and desktop.context is None
    assert home._new_project_btn.isEnabled() and home._demo_btn.isEnabled()


@pytest.mark.parametrize("language", ["zh", "en"])
def test_continue_opens_page_only_and_history_follows_project(tmp_path, mini_adata, monkeypatch, language):
    monkeypatch.setattr(i18n, "_current_language", language)
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window.show()
    home = window._pages["home"]
    ctx = AnalysisContext(project_dir=str(tmp_path), project_name="<b>PBMC</b>")
    window._set_context(ctx, "Open")
    button = window._continue_btn
    app.processEvents()
    assert home._project_name.textFormat() == Qt.PlainText
    assert button.text() == i18n.t("Next: {page}").format(page=i18n.t("Project Setup"))
    QTest.mouseClick(button, Qt.LeftButton)
    assert window._get_current_page_key() == "setup" and button.isHidden()
    ctx.adata = mini_adata
    ctx.completed_steps.add("s01_load")
    window._refresh_project_home()
    window._update_workflow_tip()
    QTest.mouseClick(button, Qt.LeftButton)
    assert window._get_current_page_key() == "s02_qc"
    assert window._worker is None and ctx.completed_steps == {"s01_load"}
    ctx.step_results["s02_qc"] = {"status": "warning", "metrics": {"n_flagged": 12}}
    ctx.completed_steps.add("s02_qc")
    window._navigate_to_page("home")
    window._refresh_project_home()
    assert home._history.isHidden() and "12" in home._project_metrics.text()
    home._history_toggle.click()
    assert home._history.isVisible() and i18n.t("Completed: {count} step(s)").format(count=2) in home._history.text()
    ctx.plugin_data["analysis_attempts"] = {"s02_qc": {"status": "interrupted"}}
    window._update_workflow_tip()
    assert button.text() == i18n.t("Review: {page}").format(page=i18n.t("Quality Control"))
    assert not cell_summary(ctx)
    window._on_close_project()
    assert not home._history.text() and home._history.isHidden() and button.isHidden()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_guidance_does_not_assume_counts_droplets_or_multiple_libraries(mini_adata):
    ctx = AnalysisContext(adata=mini_adata)
    ctx.completed_steps.add("s01_load")
    profile = {"counts": "non_counts"}
    ctx.step_results["s01_load"] = {"artifacts": {"input_profile": profile}}
    assert continuation(ctx)[0] == "setup" and "counts" in cell_summary(ctx)
    profile.update(counts="counts", assay="plate")
    ctx.completed_steps.add("s02_qc")
    assert continuation(ctx)[0] == "s04_filter"
    profile["assay"] = "droplet"
    assert continuation(ctx)[0] == "s03_doublets"
    ctx.completed_steps.update(["s04_filter", "s05_normalize"])
    ctx.step_results["s04_filter"] = {"metrics": {"n_before": 260, "n_after": 205}}
    assert "55" in cell_summary(ctx)
    mini_adata.obs["sample"] = "one"
    mini_adata.obs["library"] = ["a", "b"] + ["a"] * (mini_adata.n_obs - 2)
    assert continuation(ctx)[0] == "s07_batch"
    for key in ("batch", "capture", "library_id", "library"):
        mini_adata.obs[key] = "one"
    assert continuation(ctx)[0] == "s08_clustering"
    ctx.completed_steps.update(["s08_clustering", "s09_markers", "s10_annotation"])
    assert continuation(ctx)[0] == "s19_export"
    ctx.adata = SimpleNamespace(isbacked=True)
    assert continuation(ctx)[0] == "s08_clustering" and not cell_summary(ctx)
