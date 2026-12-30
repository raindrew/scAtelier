"""Scheduling and scene updates can be checked without starting a GPU process."""

import base64
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from PySide6.QtCore import QThreadPool
from PySide6.QtWidgets import QApplication

from scatelier.gui.widgets.webgl_scatter import WebGLScatter
from scatelier.gui.pages.cell_explorer import CellExplorer


class Recorder:
    def __init__(self):
        self.values = []

    def emit(self, value):
        self.values.append(value)


class SceneDriver:
    render_cells = WebGLScatter.render_cells
    _encode = staticmethod(WebGLScatter._encode)
    _fingerprint = staticmethod(WebGLScatter._fingerprint)
    _flush = WebGLScatter._flush
    _on_rendered = WebGLScatter._on_rendered
    _on_cell_clicked = WebGLScatter._on_cell_clicked

    def __init__(self):
        self._scene_refs = self._scene = self._sent_scene = self._pending = self._inflight = None
        self._scene_signature = None
        self._scene_id = self._generation = self.last_rendered_generation = 0
        self.last_point_count = self.last_payload_bytes = 0
        self._ready = self._load_requested = True
        self._bridge = SimpleNamespace(frame=Recorder())
        self.render_complete, self.cell_clicked = Recorder(), Recorder()


def test_gene_updates_coalesce_without_retransmitting_coordinates():
    driver = SceneDriver()
    coords, labels = np.ones((12, 2)), np.repeat("cluster", 12)
    driver.render_cells(coords, labels)
    initial = json.loads(driver._bridge.frame.values[0])
    assert "scene" in initial
    driver.render_cells(coords, labels, np.ones(12), title="stale")
    driver.render_cells(coords, labels, np.arange(12), title="latest")
    assert len(driver._bridge.frame.values) == 1
    driver._on_rendered(1)
    latest = json.loads(driver._bridge.frame.values[1])
    assert latest["generation"] == 3 and latest["title"] == "latest"
    assert "scene" not in latest
    np.testing.assert_array_equal(np.frombuffer(base64.b64decode(latest["expression"]), dtype="<f4"), np.arange(12))


def test_clicks_from_old_frames_are_not_applied_to_current_cells():
    driver = SceneDriver()
    coords, labels = np.ones((4, 2)), np.repeat("cluster", 4)
    driver.render_cells(coords, labels)
    driver._on_rendered(1)
    driver.render_cells(coords, labels, np.ones(4))
    driver._on_cell_clicked(2, 1)
    assert not driver.cell_clicked.values
    driver._on_rendered(2)
    driver._on_cell_clicked(2, 2)
    assert driver.cell_clicked.values == [2]


def test_mutating_embedding_in_place_invalidates_the_scene_cache():
    driver = SceneDriver()
    coords, labels = np.ones((4, 2)), np.repeat("cluster", 4)
    driver.render_cells(coords, labels)
    driver._on_rendered(1)
    coords[:, 0] += 100
    driver.render_cells(coords, labels)
    latest = json.loads(driver._bridge.frame.values[-1])
    assert latest["scene"]["id"] == 2
    np.testing.assert_array_equal(np.frombuffer(base64.b64decode(latest["scene"]["x"]), dtype="<f4"), np.repeat(101, 4))


def test_only_active_and_latest_gene_requests_read_expression(monkeypatch):
    app = QApplication.instance() or QApplication([])
    jobs, reads = [], []
    monkeypatch.setattr(QThreadPool, "globalInstance", lambda: SimpleNamespace(start=jobs.append))
    data = SimpleNamespace(gene_vector=lambda gene: reads.append(gene) or np.ones(4))
    page = CellExplorer()
    page._adata = data
    page._plot_expression_overlay = lambda values=None: None
    page._select_expression_cluster = lambda: None
    for gene in ("A", "B", "C", "D"):
        page._current_gene = gene
        page._request_gene_read(data, gene)
    assert len(jobs) == 1
    jobs[0].run()
    assert len(jobs) == 2 and jobs[1].gene == "D"
    jobs[1].run()
    assert reads == ["A", "D"]
    assert page._gene_job is None
    page.deleteLater()
    app.processEvents()


def test_vectorized_cluster_statistics_match_finite_expression():
    app = QApplication.instance() or QApplication([])
    page = CellExplorer()
    page._cluster_labels = np.array(["A", "A", "A", "B", "B", "B"])
    page._unique_clusters = ["A", "B"]
    stats = page._expression_cluster_stats(np.array([1., 3., 0., np.nan, np.inf, 5.]))
    assert stats[0][0] == "B"
    np.testing.assert_allclose(stats[0][1:], (5., 100., 1))
    assert np.isclose(stats[1][1], 4 / 3)
    assert np.isclose(stats[1][2], 200 / 3)
    page.deleteLater()
    app.processEvents()


@pytest.mark.parametrize("language", ["en", "zh"])
def test_expression_summary_uses_symbols_finite_counts_and_selected_language(language, monkeypatch):
    from scatelier.engine.shared import i18n

    monkeypatch.setattr(i18n, "_current_language", language)
    app = QApplication.instance() or QApplication([])
    page = CellExplorer()
    page._adata = SimpleNamespace(var=pd.DataFrame({"gene_symbols": ["GENEA"]}, index=["id"]))
    page._current_gene = "id"
    page._cluster_labels = np.array(["A", "A", "B", "B"])
    page._unique_clusters = ["A", "B"]
    page._update_expression_status(np.array([1., 0., np.inf, np.nan]))
    assert "GENEA" in page._express_hint.text()
    assert ("表达最高" in page._express_hint.text()) == (language == "zh")
    assert "1/2" in page._status_bar.text() and "50.0%" in page._status_bar.text()
    assert i18n.t("{n} missing").format(n=2) in page._status_bar.text()
    page._update_expression_status(np.full(4, np.nan))
    assert page._express_hint.text() == i18n.t("{gene}: no valid readings").format(gene="GENEA")
    assert "%" not in page._status_bar.text()
    assert not page._clear_gene_btn.icon().isNull()
    assert page._clear_gene_btn.accessibleName() == i18n.t("Clear gene")
    page._update_expression_status(np.zeros(4))
    assert page._express_hint.text() == i18n.t("{gene}: no detected expression").format(gene="GENEA")
    page.deleteLater()
    app.processEvents()
