"""GUI tests for Cell Explorer gene-expression highlighting."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from anndata import AnnData
from PySide6.QtWidgets import QApplication

from scatelier.gui.pages.cell_explorer import CellExplorer


def _app():
    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


def test_gene_search_highlights_expressing_cells_and_grays_background():
    app = _app()
    adata = AnnData(
        X=np.array(
            [
                [0, 0],
                [2, 0],
                [4, 0],
                [0, 5],
                [0, 6],
                [0, 0],
            ],
            dtype=float,
        ),
        obs=pd.DataFrame({"leiden": ["0", "0", "0", "1", "1", "1"]}, index=[f"c{i}" for i in range(6)]),
        var=pd.DataFrame({"gene_symbols": ["GENEA", "GENEB"]}, index=["GeneA", "GeneB"]),
    )
    adata.obsm["X_umap"] = np.array(
        [[0, 0], [0.1, 0], [0.2, 0], [1, 1], [1.1, 1], [1.2, 1]],
        dtype=float,
    )

    page = CellExplorer()
    page.set_context_getter(lambda: type("Ctx", (), {"adata": adata})())
    page.load_data()
    page._gene_input.setText("genea")
    page._on_gene_search()

    assert page._current_gene == "GeneA"
    assert page._expression_positive_mask.tolist() == [False, True, True, False, False, False]
    assert len(page._ax.collections) >= 2
    assert "Cluster 0" in page._status_bar.text()

    page._clear_gene()
    assert page._expr_colorbar is None
    page.close()
    page.deleteLater()
    app.processEvents()
