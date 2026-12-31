"""Read-only map and per-group counts for the active project's embedding."""

import numpy as np
import pandas as pd
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.cm import ScalarMappable
from PySide6.QtCore import Qt, QThreadPool, QTimer
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QHeaderView, QHBoxLayout, QLabel, QPushButton,
    QSizePolicy, QStackedWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.expression import expression_masks
from scatelier.engine.shared.plot_text import plot_fonts
from scatelier.gui.pages.cell_explorer import (
    CLUSTER_COLUMNS, GeneReadTask, expression_caption, gene_index, label_counts, read_expression,
)
from scatelier.gui.widgets.chrome import tool
from scatelier.gui.widgets.controls import NoWheelSlider, NoWheelComboBox

COLORS = ("#0074d4", "#e06523", "#00a47e", "#ee4568", "#7952d1",
          "#ba7236", "#c63191", "#1aa1bf", "#839623", "#394c83")


def embedding_key(data):
    if data is None:
        return None
    keys = ["X_umap_reference", "X_umap", "X_umap_harmony", "X_tsne", *sorted(data.obsm)]
    return next((key for key in keys if key in data.obsm and key.lower().startswith(("x_umap", "x_tsne"))
                 and not key.startswith("X_umap_leiden_sub_") and len(data.obsm[key].shape) == 2
                 and data.obsm[key].shape[1] >= 2), None)


class EmbeddingView(QWidget):
    """The view holds coordinates, codes and at most one gene vector, never a matrix copy."""

    _annotations = (("cell_type", "Cell Types"), ("myeloid_label", "Myeloid detail"),
                    ("celltypist_subtype", "Reference subtypes"))

    def matches(self, data):
        return self.data is data and self._fields == tuple(key for key, _ in self._annotations if key in data.obs)

    def __init__(self, data, key):
        super().__init__()
        self.data = data
        self.key = key
        self.coords = np.asarray(data.obsm[key])[:, :2]
        self.group = next((name for name in CLUSTER_COLUMNS if name in data.obs), None)
        self._cluster_key = self.group
        labels = data.obs[self.group].astype(str) if self.group else np.repeat(t("All cells"), data.n_obs)
        self.codes, self.names = pd.factorize(labels, sort=True, use_na_sentinel=False)
        if all(str(label).isascii() and str(label).isdecimal() for label in self.names):
            order = np.asarray(sorted(range(len(self.names)), key=lambda i: (len(str(self.names[i])), str(self.names[i]))),
                               dtype=np.intp)
            self.codes = np.argsort(order)[self.codes]
            self.names = self.names.take(order)
        self.counts = np.bincount(self.codes)
        self.names = list(map(str, self.names))
        self.gene = ""
        self.expression = None
        self.selected = None
        self._lookup = None
        self._gene_job = None
        self._serial = 0
        self._pending = None
        self._colors = np.array([to_rgba(c) for c in COLORS] if len(self.names) <= len(COLORS)
                                else colormaps["tab20"](np.linspace(0, 1, len(self.names))))
        self._redraw = QTimer(self, interval=65, singleShot=True)
        self._redraw.timeout.connect(self.draw_map)
        self.controls = self._display_controls()
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(5)
        self.stack = QStackedWidget()
        self.stack.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.webgl = None
        if data.n_obs >= 50000:
            from scatelier.gui.widgets.webgl_scatter import WebGLScatter
            self.webgl = WebGLScatter()
            self.stack.addWidget(self.webgl)
        else:
            figure = Figure(facecolor="#ffffff", figsize=(5, 4))
            self.canvas = FigureCanvasQTAgg(figure)
            self.axes = figure.add_axes((.035, .045, .93, .92))
            self.scale = figure.add_axes((.88, .19, .024, .56), visible=False)
            self.canvas.mpl_connect("resize_event", self._layout_scale)
            self.stack.addWidget(self.canvas)
        self.table = QTableWidget()
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.verticalHeader().setDefaultSectionSize(36)
        self.stack.addWidget(self.table)
        self.by = NoWheelComboBox()
        self.by.setAccessibleName(t("Group by"))
        self.by.addItem(t("Cluster"), self.group)
        self._fields = tuple(key for key, _ in self._annotations if key in data.obs)
        for column, title in self._annotations:
            if column in data.obs and column != self.group:
                self.by.addItem(t(title), column)
        self.by.currentIndexChanged.connect(self._fill_table)
        self.by.hide()
        box.addWidget(self.by)
        box.addWidget(self.stack, 1)
        self.legend = QWidget()
        row = QHBoxLayout(self.legend)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(2)
        row.addStretch()
        self.buttons = []
        if len(self.names) <= 12 and all(len(name) <= 3 for name in self.names) and self.webgl is None:
            for index, name in enumerate(self.names):
                button = QPushButton(name)
                button.setCheckable(True)
                button.setFixedHeight(26)
                button.setMaximumWidth(34)
                button.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
                button.setToolTip(t("Cluster {cluster}: {cells} cells").format(cluster=name, cells=self.counts[index]))
                button.setStyleSheet(f"QPushButton {{ padding: 0; border: none; border-bottom: 3px solid {self.color(index)}; }}")
                button.clicked.connect(lambda _, idx=index: self.select(idx))
                self.buttons.append(button)
                row.addWidget(button, 1)
        row.addStretch()
        box.addWidget(self.legend)
        self.status = QLabel()
        self.status.setTextFormat(Qt.PlainText)
        self.status.setObjectName("subtitle")
        self.status.setWordWrap(True)
        box.addWidget(self.status)
        if self.webgl is not None:
            self.webgl.render_error.connect(self.status.setText)
        self.search("")

    def color(self, index):
        return QColor.fromRgbF(*self._colors[index]).name()

    def _display_controls(self):
        panel = QWidget()
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 10, 0, 0)
        layout.setSpacing(9)
        row = QHBoxLayout()
        heading = QLabel(t("Graph display"))
        heading.setObjectName("group_title")
        row.addWidget(heading, 1)
        reset = tool("RotateCcw", "Reset display")
        reset.clicked.connect(self.reset_display)
        row.addWidget(reset)
        layout.addLayout(row)

        def slider(title, low, high, initial, unit):
            label = QHBoxLayout()
            label.addWidget(QLabel(t(title)), 1)
            value = QLabel(f"{initial}{unit}")
            value.setObjectName("subtitle")
            label.addWidget(value)
            layout.addLayout(label)
            bar = NoWheelSlider(Qt.Horizontal)
            bar.setAccessibleName(t(title))
            bar.setRange(low, high)
            bar.setValue(initial)
            bar.setFixedHeight(20)
            bar.valueChanged.connect(lambda v: value.setText(f"{v}{unit}"))
            bar.valueChanged.connect(lambda _: self._redraw.start())
            layout.addWidget(bar)
            return bar

        self.dot_size = slider("Point size", 2, 10, 3 if self.data.n_obs >= 50000 else 6, " px")
        self.opacity = slider("Opacity", 20, 100, 84, "%")
        self.labels = QCheckBox(t("Cluster labels"))
        self.labels.setChecked(True)
        self.labels.setHidden(len(self.names) > 60)
        self.labels.toggled.connect(lambda _: self._redraw.start())
        layout.addWidget(self.labels)
        return panel

    def reset_display(self):
        self.opacity.setValue(84)
        self.dot_size.setValue(3 if self.webgl is not None else 6)
        self.labels.setChecked(True)
        self.selected = None
        self.refresh()

    def select(self, index):
        if self.gene:
            return
        self.selected = None if self.selected == index else index
        self.stack.setCurrentIndex(0)
        self.refresh()

    def cancel_read(self):
        self._serial += 1
        self._pending = None

    def search(self, text):
        self.cancel_read()
        self.selected = self.expression = None
        self.gene = ""
        query = text.strip()
        if not query:
            self.refresh()
            return
        if self._lookup is None:
            self._lookup, self._ambiguous = gene_index(self.data)
        folded = query.casefold()
        gene = query if query in self.data.var_names else self._lookup.get(folded, "")
        if not gene:
            self.refresh()
            error = "Ambiguous gene symbol: {gene}. Search a feature ID." if folded in self._ambiguous else "Gene not found: {gene}"
            self.status.setText(t(error).format(gene=query))
            return
        self.gene = gene
        if self.webgl is None and not hasattr(self.data, "gene_vector"):
            try:
                self._received(self.data, gene, read_expression(self.data, gene), self._serial)
            except (OSError, ValueError, KeyError, IndexError) as exc:
                self._failed(self.data, gene, str(exc), self._serial)
            return
        self.refresh()
        self.status.setText(t("Reading gene expression...") + " " + gene)
        self._pending = (gene, self._serial)
        if self._gene_job is None:
            self._read_next()

    def _read_next(self):
        self._gene_job = None
        if self._pending is None:
            return
        gene, serial = self._pending
        self._pending = None
        job = self._gene_job = GeneReadTask(self.data, gene, serial)
        job.signals.ready.connect(self._received)
        job.signals.failed.connect(self._failed)
        job.signals.finished.connect(self._read_next)
        QThreadPool.globalInstance().start(job)

    def _received(self, data, gene, vector, serial):
        if data is self.data and serial == self._serial and gene == self.gene:
            self.expression = vector
            self.refresh()

    def _failed(self, data, gene, message, serial):
        if data is self.data and serial == self._serial:
            self.status.setText(t("Expression unavailable: {gene}").format(gene=gene))
            self.status.setToolTip(message)

    def set_table(self, enabled):
        if self.stack.currentIndex() == int(enabled):
            return
        self.stack.setCurrentIndex(int(enabled))
        self._render()

    def _render(self):
        enabled = self.stack.currentIndex() == 1
        self.by.setVisible(enabled and self.by.count() > 1)
        self.legend.setVisible(not enabled and bool(self.buttons) and not self.gene)
        if enabled:
            self._fill_table()
        else:
            self.draw_map()

    def refresh(self):
        self.status.setToolTip("")
        self.positive = None
        if self.expression is not None:
            finite, self.positive = expression_masks(self.expression)
            caption = expression_caption(self.gene, finite, self.positive)
            if self.positive.any() and "cell_type" in self.data.obs:
                caption += "   |   " + label_counts(self.data, self.positive)
        elif self.selected is not None:
            caption = t("Cluster {cluster}: {cells} cells").format(
                cluster=self.names[self.selected], cells=f"{self.counts[self.selected]:,}")
            if "cell_type" in self.data.obs:
                caption += "   |   " + label_counts(self.data, self.codes == self.selected)
        else:
            caption = f"{self.key}   ·   {self.group or t('All cells')}   ·   " + t("{count} clusters").format(count=len(self.names))
        self.status.setText(caption)
        for i, button in enumerate(self.buttons):
            button.setChecked(i == self.selected)
        self._render()

    def _fill_table(self):
        column = self.by.currentData()
        codes, names, counts = self.codes, self.names, self.counts
        if column != self._cluster_key:
            codes, names = pd.factorize(self.data.obs[column].astype("string").fillna("Unknown"), sort=True)
            counts = np.bincount(codes)
        headings = [self.by.currentText(), t("Cells"), t("Fraction")]
        positive = None
        if self.positive is not None:
            headings.append(t("Expressing cells"))
            positive = np.bincount(codes[self.positive], minlength=len(names))
        self.table.setColumnCount(len(headings))
        self.table.setHorizontalHeaderLabels(headings)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for index in range(1, len(headings)):
            self.table.horizontalHeader().setSectionResizeMode(index, QHeaderView.ResizeToContents)
        self.table.setRowCount(len(names))
        for i, (name, n) in enumerate(zip(names, counts)):
            values = [name, f"{n:,}", f"{n * 100 / len(self.codes):.1f}%"]
            if positive is not None:
                values.append(f"{positive[i]:,}")
            for col, value in enumerate(values):
                item = QTableWidgetItem(value)
                if col == 0:
                    item.setToolTip(str(name))
                if col == 0 and self.webgl is None and column == self._cluster_key:
                    item.setData(Qt.DecorationRole, QColor(self.color(i)))
                item.setTextAlignment(Qt.AlignCenter)
                self.table.setItem(i, col, item)
        self.table.resizeRowsToContents()

    def _layout_scale(self, event=None):
        # Reserve logical pixels for tick labels when the assistant narrows the map.
        if self.scale.get_visible():
            width = max(180, self.canvas.width())
            renderer = self.canvas.get_renderer()
            labels = self.scale.get_yticklabels()
            extent = max((label.get_window_extent(renderer).width for label in labels), default=0)
            right = max(42, extent / self.canvas.device_pixel_ratio + 24)
            self.axes.set_position((.015, .045, max(.25, .985 - (right + 30) / width), .92))
            self.scale.set_position((1 - (right + 10) / width, .19, 10 / width, .56))
        else:
            self.axes.set_position((.035, .045, .93, .92))

    def draw_map(self):
        if self.stack.currentIndex() != 0:
            return
        size, alpha = self.dot_size.value(), self.opacity.value() / 100
        units = "lognorm" if "lognorm" in self.data.layers else "X"
        if hasattr(self.data, "gene_vector") and "scatelier_scalable" in self.data.uns and "total_counts" in self.data.obs:
            units = "log1p CP10K"
        show_labels = self.labels.isChecked() and len(self.names) <= 60
        if self.webgl is not None:
            self.webgl.render_cells(self.coords, self.codes, self.expression, self.gene,
                                    point_size=size, opacity=alpha, units=units,
                                    group_names=self.names if show_labels else None)
            return
        ax = self.axes
        ax.clear()
        colorbar = self.positive is not None and self.positive.any()
        self.scale.set_visible(bool(colorbar))
        ax.set_axis_off()
        ax.set_aspect("equal", adjustable="box")
        ax.margins(.075)
        rgba = self._colors[self.codes]
        if self.positive is not None or self.selected is not None:
            keep = self.positive if self.positive is not None else self.codes == self.selected
            rgba[~keep] = to_rgba("#cbd3de", .65)
            if colorbar:
                cmap = LinearSegmentedColormap.from_list("expression", ["#55bad6", "#0066d9", "#091c73"])
                norm = Normalize(0, self.expression[keep].max())
                rgba[keep] = cmap(norm(self.expression[keep]))
                self.scale.clear()
                self.canvas.figure.colorbar(ScalarMappable(norm, cmap), cax=self.scale)
                self.scale.yaxis.set_ticks_position("right")
                self.scale.set_title(units, fontsize=8)
                self.scale.tick_params(labelsize=8)
                order = np.argsort(np.where(keep, self.expression, 0), kind="stable")
            else:
                order = np.argsort(keep, kind="stable")
        else:
            order = slice(None)
        self._layout_scale()
        rgba[:, 3] *= alpha
        x, y = self.coords[order].T
        ax.scatter(x, y, c=rgba[order], s=(size * 72 / self.canvas.logicalDpiX()) ** 2, edgecolors="none")
        if show_labels:
            for i, name in enumerate(self.names):
                if self.selected is not None and self.selected != i:
                    continue
                points = self.coords[self.codes == i]
                points = points[np.isfinite(points).all(axis=1)]
                if len(points):
                    # Leave tiny populations visible underneath their label.
                    offset = (0, 12) if len(points) < 25 or self.gene else (0, 0)
                    ax.annotate(name, points.mean(axis=0), xytext=offset, textcoords="offset points",
                                ha="center", va="center", fontsize=8, fontfamily=plot_fonts(),
                                bbox=dict(boxstyle="round,pad=.22", fc="white", ec=self.color(i), lw=.9))
        self.canvas.draw_idle()
