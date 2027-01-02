"""Project selection and import forms must reflect the active saved dataset."""

from pathlib import Path

from PySide6.QtCore import QStandardPaths, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QInputDialog, QMessageBox

from scatelier.engine.context import AnalysisContext
from scatelier.gui.main_window import MainWindow


def test_project_picker_starts_in_documents_and_then_current_project_parent(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    documents = tmp_path / "Documents"
    documents.mkdir()
    monkeypatch.setattr(QStandardPaths, "writableLocation", lambda location: str(documents))
    starts = []

    def choose(parent, title, directory):
        starts.append(directory)
        return ""

    monkeypatch.setattr(QFileDialog, "getExistingDirectory", choose)
    window._on_new_project()
    window._on_open_project()
    assert starts == [str(documents), str(documents)]
    folder = tmp_path / "projects" / "PBMC"
    folder.mkdir(parents=True)
    window._set_context(AnalysisContext(project_dir=str(folder)), "Open")
    window._on_new_project()
    window._on_open_project()
    assert starts[-2:] == [str(folder.parent), str(folder.parent)]
    documents.rmdir()
    monkeypatch.setattr(QStandardPaths, "writableLocation", lambda location: "")
    window._context = None
    assert Path(window._project_dialog_directory()) == Path.home()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_setup_restores_saved_import_and_clears_it_for_a_new_project(tmp_path):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    samples = [{"name": "PBMC", "data_path": "/data/pbmc.h5", "group": "control", "data_type": "10X"}]
    context = AnalysisContext(project_dir=str(tmp_path / "saved"), samples=samples)
    context.params["s01_load"] = {
        "samples": samples, "load_mode": "memory", "raw_data_path": "/data/raw.h5",
        "cell_metadata": "/data/metadata.csv",
    }
    window._set_context(context, "Open")
    page = window._pages["setup"]
    assert page._data_path.text() == "/data/pbmc.h5"
    assert page._data_type.currentData() == "10X HDF5 (.h5)"
    assert page._sample_name.text() == "PBMC"
    assert page._sample_group.text() == "control"
    assert "PBMC" in page._sample_info.toPlainText()
    assert page._load_mode.currentData() == "memory"
    assert page._raw_data_path.text() == "/data/raw.h5"
    assert page._cell_metadata.text() == "/data/metadata.csv"
    window._set_context(AnalysisContext(project_dir=str(tmp_path / "new")), "Create")
    assert not page._data_path.text()
    assert not page._sample_info.toPlainText()
    assert not page._load_status.text()
    assert not page._sample_summary.text()
    assert not page._raw_data_path.text()
    assert not page._cell_metadata.text()
    assert page._sample_name.text() == "sample"
    assert page._sample_group.text() == "sample"
    assert page._load_mode.currentData() == "auto"
    window.close()
    window.deleteLater()
    app.processEvents()


def test_editing_restored_source_does_not_silently_reload_old_samples(tmp_path):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    samples = [{"name": "one", "data_path": "/data/one.h5"}, {"name": "two", "data_path": "/data/two.h5"}]
    context = AnalysisContext(project_dir=str(tmp_path), samples=samples)
    window._set_context(context, "Open")
    page = window._pages["setup"]
    assert "two.h5" in page._sample_info.toPlainText()
    page._data_path.setText("/data/replacement.h5")
    assert not page._sample_info.toPlainText()
    assert page._data_type.currentData() == "10X HDF5 (.h5)"
    window.close()
    window.deleteLater()
    app.processEvents()


def test_scroll_content_does_not_hide_primary_action_background():
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window.resize(1200, 820)
    window.show()
    window._navigate_to_page("setup")
    app.processEvents()
    page = window._pages["setup"]
    page._scroll_area.ensureWidgetVisible(page._load_btn)
    app.processEvents()
    image = page._load_btn.grab().toImage()
    # A single pixel can land on a glyph with different fonts or DPI.
    pixels = [image.pixelColor(x, y)
              for y in range(image.height() // 5, 4 * image.height() // 5)
              for x in range(image.width() // 8, 7 * image.width() // 8)]
    assert pixels and sum(c.blue() > c.red() + 50 and c.alpha() > 200 for c in pixels) > len(pixels) / 2
    assert page._load_btn.text()
    window.close()
    window.deleteLater()
    app.processEvents()


def test_data_picker_prefers_current_source_then_project(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    project = tmp_path / "project"
    context = AnalysisContext(project_dir=str(project))
    window._set_context(context, "Open")
    page = window._pages["setup"]
    page._data_type.setCurrentIndex(page._data_type.findData("10X HDF5 (.h5)"))
    starts = []
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda parent, title, directory, filters: starts.append(directory) or ("", ""))
    page._browse()
    assert starts == [str(project)]
    data = tmp_path / "data"
    data.mkdir()
    page._data_path.setText(str(data / "pbmc.h5"))
    page._browse()
    assert starts[-1] == str(data)
    window.close()
    window.deleteLater()
    app.processEvents()


def test_failed_import_keeps_existing_sample_identity(tmp_path, mini_adata, monkeypatch):
    import time
    from PySide6.QtWidgets import QMessageBox

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    samples = [{"name": "original", "data_path": "/data/original.h5"}]
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"),
                              samples=samples.copy(), adata=mini_adata)
    window._set_context(context, "Open")
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: None)
    page = window._pages["setup"]
    page._data_path.setText(str(tmp_path / "missing.h5"))
    page._sample_name.setText("failed-replacement")
    page._on_load_data()
    deadline = time.monotonic() + 30
    while page._load_worker is not None and time.monotonic() < deadline:
        QTest.qWait(10)
    assert page._load_worker is None
    assert context.samples == samples
    import numpy as np
    np.testing.assert_array_equal(context.adata.X, mini_adata.X)
    assert context.adata.obs.equals(mini_adata.obs)
    assert AnalysisContext.load_project_file(str(tmp_path)).samples == samples
    window.close()
    window.deleteLater()
    app.processEvents()


def test_create_and_open_home_actions_restore_project(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    folder = tmp_path / "PBMC"
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: str(tmp_path))
    monkeypatch.setattr(QInputDialog, "getText", lambda *args: ("", False))
    window._on_new_project()
    assert not folder.exists() and window.context is None
    (tmp_path / "occupied").mkdir()
    (tmp_path / "occupied" / "project.scatelier").write_text("untouched")
    names = iter(["../escape", "occupied", "PBMC"])
    messages = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *args: messages.append(args[-1]))
    monkeypatch.setattr(QInputDialog, "getText", lambda *args: (next(names), True))
    window.show()
    QTest.mouseClick(window._pages["home"]._new_project_btn, Qt.LeftButton)
    app.processEvents()
    assert window._context.project_name == "PBMC"
    assert len(messages) == 2 and (tmp_path / "occupied" / "project.scatelier").read_text() == "untouched"
    assert (folder / "project.scatelier").is_file()
    assert (folder / "outputs").is_dir()
    window._context.plugin_data["test_note"] = "saved"
    window._on_save_project()
    window._context = None
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", lambda *args: str(folder))
    QTest.mouseClick(window._pages["home"]._open_project_btn, Qt.LeftButton)
    app.processEvents()
    assert window._context.plugin_data["test_note"] == "saved"
    window.close()
    window.deleteLater()
    app.processEvents()
