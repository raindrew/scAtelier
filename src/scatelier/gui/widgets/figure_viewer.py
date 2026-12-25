"""Matplotlib figure viewer — embeds matplotlib in Qt via FigureCanvas."""


from pathlib import Path
import shutil

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QVBoxLayout, QWidget, QHBoxLayout, QToolButton, QMenu
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

from scatelier.engine.shared.i18n import t
from scatelier.gui.widgets.chrome import icon


class FigureViewer(QWidget):
    """Widget that displays a matplotlib figure with simple export buttons."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._figure: Figure = None
        self._canvas: FigureCanvas = None
        self._source_path = None
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        # Export buttons
        self.tools = QWidget()
        btn_layout = QHBoxLayout(self.tools)
        btn_layout.setContentsMargins(0, 0, 0, 0)
        self._toolbar = btn_layout
        self._save_btn = QToolButton()
        self._save_btn.setIcon(icon("Download"))
        self._save_btn.setToolTip(t("Save figure"))
        menu = QMenu(self._save_btn)
        menu.addAction("PNG", self._save_png)
        menu.addAction("PDF", self._save_pdf)
        self._save_btn.setMenu(menu)
        self._save_btn.setPopupMode(QToolButton.InstantPopup)
        self._open_btn = QToolButton()
        self._open_btn.setIcon(icon("FolderOpen"))
        self._open_btn.setToolTip(t("Open original figure"))
        self._open_btn.setEnabled(False)
        self._open_btn.clicked.connect(self._open_original)
        for button in (self._save_btn, self._open_btn):
            button.setFixedSize(32, 30)
            button.setAccessibleName(button.toolTip())
            btn_layout.addWidget(button)
        btn_layout.addStretch()
        layout.addWidget(self.tools)

        # Default empty figure
        self._figure = Figure(figsize=(8, 6), dpi=100, facecolor="#ffffff")
        self._canvas = FigureCanvas(self._figure)
        self._canvas.setStyleSheet("background: #ffffff;")
        layout.addWidget(self._canvas)


    def set_figure(self, fig: Figure):
        """Replace the current figure with a new one."""
        self.set_source_path(None)
        # Reuse the canvas's current DPI/size, including Retina scaling.
        fig.set_dpi(self._canvas.figure.dpi)
        ratio = self._canvas.device_pixel_ratio
        fig.set_size_inches(self._canvas.width() * ratio / fig.dpi,
                            self._canvas.height() * ratio / fig.dpi, forward=False)
        if self._figure is not fig:
            self._figure.set_canvas(None)
        self._figure = fig
        self._canvas.figure = fig
        fig.set_canvas(self._canvas)
        self._canvas.draw()

    def set_source_path(self, path):
        self._source_path = Path(path) if path else None
        self._open_btn.setEnabled(bool(self._source_path and self._source_path.is_file()))

    def _open_original(self):
        if self._source_path and self._source_path.is_file():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self._source_path.resolve())))

    def clear(self, redraw=True):
        """Clear the figure."""
        self._figure.clf()
        self.set_source_path(None)
        if redraw:
            self._canvas.draw()

    def _save_png(self):
        from PySide6.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(
            self, t("Save figure"), "", "PNG Files (*.png)"
        )
        if path and self._figure:
            self._export(path, ".png")

    def _save_pdf(self):
        from PySide6.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(
            self, t("Save figure"), "", "PDF Files (*.pdf)"
        )
        if path and self._figure:
            self._export(path, ".pdf")

    def _export(self, filename, suffix):
        destination = Path(filename)
        if not destination.suffix:
            destination = destination.with_suffix(suffix)
        if self._source_path and self._source_path.is_file() and self._source_path.suffix.lower() == suffix:
            if destination.resolve() != self._source_path.resolve():
                shutil.copyfile(self._source_path, destination)
        else:
            self._figure.savefig(destination, format=suffix.lstrip("."), dpi=200, bbox_inches="tight", facecolor="white")
