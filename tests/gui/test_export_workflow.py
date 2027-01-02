"""Export stays a single action and exposes a usable result-folder link."""

from pathlib import Path

from PySide6.QtCore import QUrl, Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QTextBrowser, QFileDialog, QMessageBox

from scatelier.engine.base import StepResult
from scatelier.engine.modules.s19_export import S19Export
from scatelier.engine.shared import i18n
from scatelier.gui.pages import ExportPage


def test_export_options_are_advanced_and_the_result_link_clears_on_project_change(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(i18n, "_current_language", "zh")
    page = ExportPage()
    assert all(item.advanced for item in S19Export().parameters().values())
    assert not page._param_editor._advanced_toggle.isChecked()
    assert page._param_editor._widgets["include_source"].parentWidget().isHidden()
    archive = tmp_path / "results with spaces" / "analysis_bundle.zip"
    archive.parent.mkdir()
    archive.write_bytes(b"example")
    page.set_results(StepResult.ok(artifacts={"archive": str(archive)}, data_changed=False))
    text = page._workspace.result_summary
    assert isinstance(text, QTextBrowser)
    assert "打开导出文件夹" in text.toPlainText()
    assert QUrl.fromLocalFile(str(archive.parent)).toString() in text.toHtml()
    assert str(archive.resolve()) in text.toPlainText()
    target = tmp_path / "another.zip"
    warnings = []
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(target), ""))
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: warnings.append(args[-1]))
    text.anchorClicked.emit(QUrl("scatelier:save-copy"))
    assert target.read_bytes() == archive.read_bytes() and not warnings
    target.write_bytes(b"keep")
    text.anchorClicked.emit(QUrl("scatelier:save-copy"))
    assert target.read_bytes() == b"keep" and warnings
    assert page._param_editor._widgets["include_source"].parentWidget().isHidden()
    page._param_editor._advanced_toggle.setChecked(True)
    assert not page._param_editor._widgets["include_source"].parentWidget().isHidden()
    assert page._param_editor._widgets["project_dir"].parentWidget().isHidden()
    page._workspace.clear_results()
    assert not text.toPlainText()
    assert page._workspace._export_folder is None
    page.close()
    page.deleteLater()
    app.processEvents()


def test_missing_archive_does_not_offer_a_broken_folder_link(tmp_path):
    app = QApplication.instance() or QApplication([])
    page = ExportPage()
    page.set_results(StepResult.ok(artifacts={"archive": str(Path(tmp_path) / "gone.zip")}))
    assert "href=" not in page._workspace.result_summary.toHtml()
    page.close()
    page.deleteLater()
    app.processEvents()


def test_folder_click_goes_to_desktop_service_not_internal_document_navigation(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    page = ExportPage()
    page.resize(900, 600)
    page.show()
    archive = tmp_path / "analysis_bundle.zip"
    archive.write_bytes(b"test")
    page.set_results(StepResult.ok(artifacts={"archive": str(archive)}))
    app.processEvents()
    text = page._workspace.result_summary
    assert not text.openLinks() and not text.openExternalLinks()
    cursor = text.document().find(i18n.t("Open Export Folder"))
    cursor.setPosition(cursor.selectionStart() + 2)
    text.setTextCursor(cursor)
    text.ensureCursorVisible()
    app.processEvents()
    calls = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: calls.append(url) or True)
    QTest.mouseClick(text.viewport(), Qt.LeftButton, pos=text.cursorRect().center())
    assert calls == [QUrl.fromLocalFile(str(tmp_path))]
    assert text.source().isEmpty()
    page._workspace.clear_results()
    page._workspace._open_export_folder(QUrl.fromLocalFile(str(tmp_path)))
    assert len(calls) == 1
    page.close()
    page.deleteLater()
    app.processEvents()


def test_result_folder_handler_rejects_unrelated_paths_and_remote_links(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    page = ExportPage()
    archive = tmp_path / "analysis_bundle.zip"
    archive.write_bytes(b"test")
    page.set_results(StepResult.ok(artifacts={"archive": str(archive)}))
    calls = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: calls.append(url) or True)
    page._workspace._open_export_folder(QUrl("https://example.org"))
    page._workspace._open_export_folder(QUrl.fromLocalFile(str(tmp_path.parent)))
    assert not calls
    page.close()
    page.deleteLater()
    app.processEvents()
