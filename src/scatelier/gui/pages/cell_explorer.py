"""Cell Explorer: inspect expression, review markers and name existing clusters."""

from __future__ import annotations

from typing import Any, Callable, Optional
from html import escape

import numpy as np
import pandas as pd
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from matplotlib import cm, colormaps
from matplotlib.colors import Normalize
from matplotlib.font_manager import fontManager
from matplotlib.text import Text

from PySide6.QtCore import Qt, Signal, QTimer, QObject, QRunnable, QThreadPool
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit,
    QPushButton, QCompleter, QGroupBox, QListWidget,
    QSplitter, QMessageBox, QToolButton, QScrollArea, QFrame, QLayout,
)

from scatelier.gui.widgets.controls import NoWheelComboBox
from scatelier.gui.appearance import GlassSurface, WorkspaceBackground
from scatelier.gui.widgets.chrome import icon
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.annotation_state import annotation_names, cluster_basis, markers_are_current

CLUSTER_COLUMNS = ("leiden_reference", "leiden", "leiden_harmony_r0p8", "louvain", "cell_type", "lineage_final", "annotation")
ZOOM_FACTOR = 1.25


def gene_index(data):
    exact = {}
    for gene in data.var_names:
        exact.setdefault(str(gene).casefold(), set()).add(str(gene))
    aliases = {}
    for column in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol", "name"):
        if column in data.var:
            for gene, symbol in zip(data.var_names, data.var[column]):
                if pd.notna(symbol) and str(symbol).strip():
                    aliases.setdefault(str(symbol).strip().casefold(), set()).add(str(gene))
    matches = {**aliases, **exact}
    ambiguous = {alias for alias, genes in matches.items() if len(genes) != 1}
    lookup = {alias: next(iter(genes)) for alias, genes in matches.items() if len(genes) == 1}
    return lookup, ambiguous


def label_counts(data, mask, key="cell_type", limit=3):
    """Summarize the selected cells, not the entire clusters containing them."""
    if key not in getattr(data, "obs", {}):
        return ""
    labels = data.obs.loc[mask, key].astype("string").fillna("Unknown")
    counts = labels.value_counts()
    pieces = [f"{name} {n:,}" for name, n in counts.iloc[:limit].items()]
    if len(counts) > limit:
        pieces.append(t("Other {n}").format(n=f"{counts.iloc[limit:].sum():,}"))
    return "  ·  ".join(pieces)


class GeneReadSignals(QObject):
    ready = Signal(object, str, object, int)
    failed = Signal(object, str, str, int)
    finished = Signal()


def read_expression(data, gene):
    if hasattr(data, "gene_vector"):
        return data.gene_vector(gene)
    matrix = data.layers["lognorm"] if "lognorm" in data.layers else data.X
    column = matrix[:, data.var_names.get_loc(gene)]
    return np.asarray(column.toarray() if hasattr(column, "toarray") else column).ravel()


class GeneReadTask(QRunnable):
    def __init__(self, data, gene, generation=0):
        super().__init__()
        self.data, self.gene = data, gene
        self.generation = generation
        self.signals = GeneReadSignals()

    def run(self):
        try:
            self.signals.ready.emit(self.data, self.gene, read_expression(self.data, self.gene), self.generation)
        except Exception as exc:
            self.signals.failed.emit(self.data, self.gene, str(exc), self.generation)
        finally:
            self.signals.finished.emit()


class CellExplorer(QWidget):
    """Embedding and marker review with persistent, membership-bound labels."""

    annotation_assigned = Signal(str, str)  # cluster_label, cell_type_name

    def __init__(self, parent=None):
        super().__init__(parent)
        self._context_getter: Optional[Callable] = None
        self._adata = None
        self._source_data = None
        self._subcluster_view = False
        self._coords = None
        self._cluster_key = "leiden"
        self._cluster_labels = None
        self._cluster_colors = None
        self._cluster_codes = None
        self._cluster_label_limit = 60
        self._expression = None
        self._gene_names = []
        self._current_gene = ""
        self._expression_positive_mask = None
        self._expr_colorbar = None
        self._gene_search_timer = None
        self._cluster_names: dict[str, str] = {}
        self._unique_clusters = []
        self._webgl = None
        self._gene_job = None
        self._pending_gene = None
        self._expression_gene = ""
        self._gene_lookup = {}
        self._ambiguous_genes = set()
        self._loaded_context = None
        self._annotation_basis = None
        self._annotation_notice = ""
        self._view_mode = "clusters"
        self._data_generation = 0
        self._has_plot_view = False
        self._fit_limits = None
        available_fonts = {font.name for font in fontManager.ttflist}
        self._plot_fonts = ["DejaVu Sans", *[name for name in ("PingFang SC", "Microsoft YaHei", "Noto Sans CJK SC", "Arial Unicode MS") if name in available_fonts]]

        self._setup_ui()

    def set_context_getter(self, getter: Callable):
        self._context_getter = getter

    def load_data(self, cluster_key=None, embedding_key=None):
        if not self._context_getter:
            return
        ctx = self._context_getter()
        if ctx is None or ctx.adata is None:
            return

        self._data_generation += 1
        self._has_plot_view = False
        self._fit_limits = None
        self._set_zoom_enabled(False)
        self._current_gene = self._expression_gene = ""
        self._expression = self._expression_positive_mask = self._pending_gene = None
        self._gene_search_timer.stop()
        self._gene_input.blockSignals(True)
        self._gene_input.clear()
        self._gene_input.blockSignals(False)
        self._gene_input.setStyleSheet("")
        self._view_mode = "clusters"
        self._expression_mode_btn.setEnabled(False)
        self._expression_mode_btn.setChecked(False)
        self._show_clusters_btn.setChecked(True)

        self._assign_btn.setEnabled(False)
        self._export_csv_btn.setEnabled(False)
        self._annotation_basis = None
        self._loaded_context = ctx
        self._clear_expression_colorbar()
        self._ax.clear()
        self._canvas.draw_idle()
        if self._webgl is not None:
            self._webgl.hide()

        if self._adata is not ctx.adata:
            self._cluster_names = {}
            self._current_gene = ""
            self._expression = None
            self._expression_gene = ""
            self._pending_gene = None
        self._source_data = ctx.adata
        self._subcluster_view = cluster_key is not None
        if self._subcluster_view:
            record = ctx.adata.uns.get("scatelier_subclusters", {}).get(cluster_key, {})
            if (cluster_key not in ctx.adata.obs or not ctx.is_complete("s12_subcluster") or record.get("basis") != cluster_basis(ctx.adata, cluster_key)
                    or embedding_key not in ctx.adata.obsm):
                self._adata = self._coords = self._cluster_labels = None
                self._status_bar.setText(t("Subcluster results are not current. Run the selected population again."))
                return
            coords = np.asarray(ctx.adata.obsm[embedding_key])
            mask = ctx.adata.obs[cluster_key].notna().to_numpy() & np.isfinite(coords[:, :2]).all(axis=1)
            self._adata = ctx.adata[mask, :]
            self._cluster_key = cluster_key
        else:
            self._adata = ctx.adata
        if hasattr(ctx, "configure_expression_cache"):
            ctx.configure_expression_cache()
        self._gene_lookup, self._ambiguous_genes = gene_index(self._adata)
        self._gene_names = sorted(set(map(str, self._adata.var_names)) | set(self._gene_lookup))

        self._coords = None
        embedding_keys = [embedding_key] if embedding_key else ["X_umap", "X_umap_harmony", "X_tsne", *sorted(self._adata.obsm)]
        for key in embedding_keys:
            if not embedding_key and key.startswith("X_umap_leiden_sub_"):
                continue
            if not key.lower().startswith(("x_umap", "x_tsne")):
                continue
            if key in self._adata.obsm:
                self._coords = self._adata.obsm[key]
                self._embedding_label.setText(t("Embedding") + f": {key}")
                if self._subcluster_view:
                    self._embedding_label.setText(t("Population") + ": " + str(record.get("population", "")))
                    self._embedding_label.setToolTip(key)
                break

        if self._coords is None:
            QMessageBox.warning(self, "Embedding required", "Run UMAP or tSNE before interactive annotation.")
            return

        for ck in ([cluster_key] if cluster_key else CLUSTER_COLUMNS):
            if ck in self._adata.obs.columns:
                self._cluster_key = ck
                break
        if self._cluster_key not in self._adata.obs:
            self._status_bar.setText(t("No cluster labels available."))
            return

        self._annotation_basis = cluster_basis(self._source_data, self._cluster_key)
        self._cluster_names, annotation_status = annotation_names(
            self._source_data, getattr(ctx, "plugin_data", {}), self._cluster_key, self._annotation_basis)
        self._annotation_notice = (t("Previous cluster names need review; they were not applied to this grouping.")
                                   if annotation_status in {"outdated", "unverified"} else "")
        prior = getattr(ctx, "plugin_data", {}).get("interactive_annotations", {}).get(self._cluster_key, {})
        name_completer = QCompleter(sorted({name for name in prior.values() if isinstance(name, str)}) if isinstance(prior, dict) else [], self)
        name_completer.setCaseSensitivity(Qt.CaseInsensitive)
        self._cluster_name_input.setCompleter(name_completer)
        self._assign_btn.setEnabled(hasattr(ctx, "assign_cluster_name"))
        self._export_csv_btn.setEnabled(True)

        self._cluster_labels = self._adata.obs[self._cluster_key].astype(str).values
        self._unique_clusters = sorted(set(self._cluster_labels),
                                       key=lambda x: (x.isdigit(), x))
        self._cluster_codes = pd.Categorical(self._cluster_labels, categories=self._unique_clusters).codes
        n_cl = len(self._unique_clusters)
        palette = cm.tab20(np.linspace(0, 1, n_cl)) if n_cl <= 20 else cm.tab20b(np.linspace(0, 1, n_cl))
        ctoc = {cl: palette[i % len(palette)] for i, cl in enumerate(self._unique_clusters)}
        self._cluster_colors = np.array([ctoc[cl] for cl in self._cluster_labels]) if self._adata.n_obs < 50000 else None

        completer = QCompleter(self._gene_names, self)
        completer.setCaseSensitivity(Qt.CaseInsensitive)
        completer.setFilterMode(Qt.MatchContains)
        self._gene_input.setCompleter(completer)

        self._cluster_dropdown.clear()
        self._cluster_dropdown.addItem(t("Select cluster"))
        for cl in self._unique_clusters:
            existing = self._cluster_names.get(str(cl), "")
            label = f"{t('Cluster')} {cl}  {existing}"
            self._cluster_dropdown.addItem(label, str(cl))

        self._refresh_named_list()
        self._plot_clusters()
        self._update_status()

    def _setup_ui(self):
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        background = WorkspaceBackground()
        outer.addWidget(background)
        layout = QHBoxLayout(background)

        left = QVBoxLayout()
        search_layout = QHBoxLayout()
        self._gene_input = QLineEdit()
        self._gene_input.setObjectName("search")
        self._gene_input.setMinimumHeight(34)
        self._gene_input.addAction(icon("Search"), QLineEdit.LeadingPosition)
        self._gene_input.setPlaceholderText(t("Search gene"))
        self._gene_input.returnPressed.connect(self._on_gene_search)
        self._gene_input.textChanged.connect(self._on_gene_text_changed)
        self._clear_gene_btn = QToolButton()
        self._clear_gene_btn.setIcon(icon("X"))
        self._clear_gene_btn.setObjectName("tool")
        self._clear_gene_btn.setFixedSize(34, 34)
        self._clear_gene_btn.setToolTip(t("Clear gene"))
        self._clear_gene_btn.setAccessibleName(t("Clear gene"))
        self._clear_gene_btn.clicked.connect(self._clear_gene)
        search_layout.addWidget(self._gene_input, stretch=1)
        search_layout.addWidget(self._clear_gene_btn)
        left.addLayout(search_layout)

        toggle_layout = QHBoxLayout()
        self._show_clusters_btn = QPushButton(t("Clusters"))
        self._show_clusters_btn.setCheckable(True)
        self._show_clusters_btn.setChecked(True)
        self._show_clusters_btn.clicked.connect(lambda: self._set_view_mode("clusters"))
        self._expression_mode_btn = QPushButton(t("Expression"))
        self._expression_mode_btn.setCheckable(True)
        self._expression_mode_btn.setEnabled(False)
        self._expression_mode_btn.clicked.connect(lambda: self._set_view_mode("expression"))
        for button in (self._show_clusters_btn, self._expression_mode_btn):
            button.setStyleSheet("QPushButton:checked { background: #e8f1ff; color: #005ecb; }")
        toggle_layout.addWidget(self._show_clusters_btn)
        toggle_layout.addWidget(self._expression_mode_btn)
        self._zoom_in_btn = self._view_button(t("Zoom in"), "+", 1 / ZOOM_FACTOR)
        self._zoom_out_btn = self._view_button(t("Zoom out"), "-", ZOOM_FACTOR)
        self._fit_view_btn = self._view_button(t("Fit plot"), None, None)
        self._fit_view_btn.setIcon(icon("RotateCcw"))
        for button in (self._zoom_in_btn, self._zoom_out_btn, self._fit_view_btn):
            toggle_layout.addWidget(button)
        toggle_layout.addStretch()
        self._embedding_label = QLabel(t("Embedding"))
        self._embedding_label.setStyleSheet("color: #6c7086; font-size: 11px;")
        toggle_layout.addWidget(self._embedding_label)
        left.addLayout(toggle_layout)

        self._figure = Figure(figsize=(8, 7), dpi=100, facecolor='#ffffff')
        self._ax = self._figure.add_subplot(111)
        self._canvas = FigureCanvas(self._figure)
        self._canvas.setMinimumSize(300, 300)
        self._canvas.mpl_connect("scroll_event", self._on_plot_scroll)
        self._plot_layout = left
        left.addWidget(self._canvas)

        self._status_bar = QLabel(t("Ready"))
        self._status_bar.setWordWrap(True)
        self._status_bar.setFixedHeight(42)
        self._status_bar.setStyleSheet("color: #6e6e73; font-size: 11px; padding: 4px;")
        left.addWidget(self._status_bar)

        right = QVBoxLayout()
        right.setContentsMargins(6, 0, 6, 0)
        right.setAlignment(Qt.AlignTop)
        right.setSizeConstraint(QLayout.SetMinAndMaxSize)

        sel_group = QGroupBox(t("Cluster"))
        sel_layout = QVBoxLayout(sel_group)
        self._cluster_dropdown = NoWheelComboBox()
        self._cluster_dropdown.currentIndexChanged.connect(self._on_cluster_selected)
        sel_layout.addWidget(self._cluster_dropdown)
        self._express_hint = QLabel("")
        self._express_hint.setTextFormat(Qt.PlainText)
        self._express_hint.setWordWrap(True)
        self._express_hint.hide()
        self._express_hint.setStyleSheet("color: #6e6e73; font-size: 12px;")
        sel_layout.addWidget(self._express_hint)
        self._auto_label = QLabel()
        self._auto_label.setTextFormat(Qt.PlainText)
        self._auto_label.setWordWrap(True)
        self._auto_label.setObjectName("subtitle")
        self._auto_label.hide()
        sel_layout.addWidget(self._auto_label)
        name_layout = sel_layout
        self._current_cluster_label = QLabel(t("No cluster selected"))
        self._current_cluster_label.setWordWrap(True)
        self._current_cluster_label.setStyleSheet("font-weight: 600; color: #1d1d1f;")
        self._current_cluster_label.hide()
        self._cluster_name_input = QLineEdit()
        self._cluster_name_input.setPlaceholderText(t("e.g. CD4+ T cells"))
        self._cluster_name_input.returnPressed.connect(self._assign_name)
        name_layout.addWidget(self._cluster_name_input)
        assign_btn = QPushButton(t("Name Cluster"))
        self._assign_btn = assign_btn
        assign_btn.setObjectName("run_button")
        assign_btn.clicked.connect(self._assign_name)
        name_layout.addWidget(assign_btn)
        right.addWidget(sel_group)

        named_group = QGroupBox(t("Named Clusters"))
        self._named_group = named_group
        named_layout = QVBoxLayout(named_group)
        self._named_list = QListWidget()
        self._named_list.setFixedHeight(110)
        self._named_list.setTextElideMode(Qt.ElideRight)
        self._named_list.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        named_layout.addWidget(self._named_list)
        right.addWidget(named_group)

        # Marker gene table for selected cluster
        marker_group = QGroupBox(t("Top Markers (selected cluster)"))
        marker_layout = QVBoxLayout(marker_group)
        self._marker_table = QLabel(t("Select a cluster to see top markers"))
        self._marker_table.setWordWrap(True)
        self._marker_table.setStyleSheet("color: #6e6e73; font-size: 11px;")
        marker_layout.addWidget(self._marker_table)
        right.addWidget(marker_group)

        export_layout = QHBoxLayout()
        self._export_csv_btn = QPushButton(t("Export CSV"))
        self._export_csv_btn.clicked.connect(self._export_annotations)
        export_layout.addWidget(self._export_csv_btn)
        export_layout.addStretch()
        right.addLayout(export_layout)

        quick_group = QGroupBox(t("Quick Markers"))
        quick_layout = QHBoxLayout(quick_group)
        self._quick_marker_combo = NoWheelComboBox()
        self._quick_markers = [
            ("CD3D - T cells", "CD3D"),
            ("CD4 - CD4 T", "CD4"),
            ("CD8A - CD8 T", "CD8A"),
            ("MS4A1 - B cells", "MS4A1"),
            ("NKG7 - NK", "NKG7"),
            ("CD14 - Monocyte", "CD14"),
            ("HBA1 - Erythroid", "HBA1"),
            ("MKI67 - Proliferating", "MKI67"),
        ]
        for label, gene in self._quick_markers:
            self._quick_marker_combo.addItem(label, gene)
        quick_btn = QPushButton(t("Search"))
        quick_btn.clicked.connect(self._quick_search_selected)
        quick_layout.addWidget(self._quick_marker_combo, stretch=1)
        quick_layout.addWidget(quick_btn)
        right.addWidget(quick_group)

        splitter = QSplitter(Qt.Horizontal)
        lw = QWidget()
        lw.setObjectName("content")
        lw.setAttribute(Qt.WA_StyledBackground)
        left.setContentsMargins(14, 14, 14, 10)
        lw.setLayout(left)
        rw = QWidget()
        rw.setObjectName("fields")
        rw.setLayout(right)
        self._right_scroll = QScrollArea()
        self._right_scroll.setWidgetResizable(True)
        self._right_scroll.setFrameShape(QFrame.NoFrame)
        self._right_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._right_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._right_scroll.setWidget(rw)
        self._right_scroll.setMinimumWidth(340)
        splitter.addWidget(lw)
        self._right_scroll.setObjectName("inspector_scroll")
        self._right_scroll.viewport().setAutoFillBackground(False)
        rw.setAutoFillBackground(False)
        inspector = GlassSurface()
        inspector.setObjectName("inspector")
        QVBoxLayout(inspector).addWidget(self._right_scroll)
        splitter.setHandleWidth(10)
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(inspector)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)
        layout.addWidget(splitter)

        self._gene_search_timer = QTimer(self)
        self._gene_search_timer.setSingleShot(True)
        self._gene_search_timer.timeout.connect(self._on_gene_search)
        for button in self.findChildren(QPushButton):
            button.setAutoDefault(False)
            button.setDefault(False)

    # === Plotting ===

    def _view_button(self, label, symbol, scale):
        button = QToolButton()
        if symbol is not None:
            button.setIcon(icon("Plus" if symbol == "+" else "Minus"))
        button.setObjectName("tool")
        button.setFixedSize(34, 34)
        button.setToolTip(label)
        button.setAccessibleName(label)
        button.setEnabled(False)
        button.clicked.connect(lambda: self._change_view(scale))
        return button

    def _set_zoom_enabled(self, enabled):
        for button in (self._zoom_in_btn, self._zoom_out_btn, self._fit_view_btn):
            button.setEnabled(enabled)

    def _on_webgl_rendered(self, _generation):
        if not self._webgl.isHidden():
            self._set_zoom_enabled(True)

    def _on_plot_scroll(self, event):
        if event.inaxes is not self._ax or event.xdata is None or event.ydata is None:
            return
        pixels = event.guiEvent.pixelDelta().y() if event.guiEvent is not None else 0
        steps = pixels / 40 if pixels else event.step
        if steps:
            self._change_view(ZOOM_FACTOR ** -float(np.clip(steps, -4, 4)), (event.xdata, event.ydata))

    def _change_view(self, scale, center=None):
        if self._webgl is not None and not self._webgl.isHidden():
            self._webgl.change_view(scale)
            return
        if not self._has_plot_view:
            return
        limits = self._fit_limits
        if scale is not None:
            current = np.asarray((self._ax.get_xlim(), self._ax.get_ylim()))
            if center is None:
                center = current.mean(axis=1)
            anchor = np.asarray(center)[:, None]
            limits = anchor + (current - anchor) * scale
        self._ax.set_xlim(limits[0])
        self._ax.set_ylim(limits[1])
        self._canvas.draw_idle()

    def _set_view_mode(self, mode):
        available = bool(self._adata is not None and self._current_gene in self._adata.var_names)
        self._view_mode = "expression" if mode == "expression" and available else "clusters"
        self._expression_mode_btn.setEnabled(available)
        self._expression_mode_btn.setChecked(self._view_mode == "expression")
        self._show_clusters_btn.setChecked(self._view_mode == "clusters")
        if self._view_mode == "expression":
            self._plot_expression_overlay()
        else:
            self._plot_clusters()
            self._update_status()

    def _begin_plot(self):
        limits = (self._ax.get_xlim(), self._ax.get_ylim()) if self._has_plot_view else None
        self._clear_expression_colorbar()
        self._ax.clear()
        return limits

    def _finish_plot(self, limits):
        for label in self._figure.findobj(Text):
            label.set_fontfamily(self._plot_fonts)
        self._figure.tight_layout()
        self._fit_limits = self._ax.get_xlim(), self._ax.get_ylim()
        if limits is not None:
            self._ax.set_xlim(limits[0])
            self._ax.set_ylim(limits[1])
        self._has_plot_view = True
        self._set_zoom_enabled(True)
        self._canvas.draw()

    def _plot_clusters(self):
        if self._coords is None or self._cluster_labels is None:
            return
        self._express_hint.clear()
        self._express_hint.hide()
        self._expression_positive_mask = None
        if self._use_webgl():
            self._webgl.render_cells(self._coords, self._cluster_codes, title=t("Clusters"))
            return
        limits = self._begin_plot()
        self._ax.scatter(self._coords[:, 0], self._coords[:, 1],
                        c=self._cluster_colors, s=3, alpha=0.75, rasterized=True, edgecolors='none')
        if len(self._unique_clusters) <= self._cluster_label_limit:
            for cl in self._unique_clusters:
                mask = self._cluster_labels == cl
                if mask.sum() < 10:
                    continue
                cx, cy = self._coords[mask].mean(axis=0)
                name = self._cluster_names.get(str(cl), str(cl))
                self._ax.annotate(name, (cx, cy), fontsize=7, fontweight='bold',
                                ha='center', va='center',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
        self._ax.set_facecolor('#ffffff')
        self._ax.set_xticks([])
        self._ax.set_yticks([])
        title = t("{count} clusters").format(count=len(self._unique_clusters)) + f" ({self._cluster_key})"
        if self._subcluster_view:
            population = self._source_data.uns["scatelier_subclusters"][self._cluster_key]["population"]
            title = t("Clusters") + f": {population} ({len(self._unique_clusters)})"
        if len(self._unique_clusters) > self._cluster_label_limit:
            title += " — labels hidden; use search/select"
        self._ax.set_title(title,
                          color='#1d1d1f', fontsize=12)
        self._finish_plot(limits)

    def _plot_expression_overlay(self, expression=None):
        if self._adata is None or self._coords is None or self._current_gene not in self._adata.var_names:
            return

        if expression is None and (hasattr(self._adata, "gene_vector") or self._adata.n_obs >= 50000):
            if self._expression_gene != self._current_gene or self._expression is None:
                self._plot_pending_expression()
                self._status_bar.setText(t("Reading gene expression...") + " " + self._gene_display_name())
                self._request_gene_read(self._adata, self._current_gene)
                return
            expression = self._expression
        if expression is None and self._expression_gene == self._current_gene and self._expression is not None:
            expression = self._expression
        expr = self._gene_expression(self._current_gene) if expression is None else expression
        self._expression = expr
        self._expression_gene = self._current_gene
        positive = np.isfinite(expr) & (expr > 0)
        self._expression_positive_mask = positive

        if self._use_webgl():
            self._webgl.render_cells(self._coords, self._cluster_codes, expr, title=self._gene_display_name())
            self._update_expression_status(expr)
            return

        limits = self._begin_plot()

        # Keep nonexpressing cells visible as spatial context,
        # while cells expressing the searched gene are drawn above them.
        self._ax.scatter(
            self._coords[:, 0], self._coords[:, 1],
            c='#d1d1d6', s=3, alpha=0.32, rasterized=True, edgecolors='none', zorder=1,
        )

        n_positive = int(positive.sum())
        pct_positive = n_positive / max(len(expr), 1) * 100
        cmap = colormaps.get_cmap('YlOrRd')
        if n_positive:
            expr_pos = expr[positive]
            vmin = float(np.percentile(expr_pos, 5))
            vmax = float(np.percentile(expr_pos, 99))
            if vmax <= vmin:
                vmax = float(expr_pos.max() or 1.0)
                vmin = 0.0
            denom = max(vmax - vmin, 1e-9)
            order = np.argsort(expr_pos)
            coords_pos = self._coords[positive][order]
            expr_sorted = expr_pos[order]
            intensity = np.clip((expr_sorted - vmin) / denom, 0, 1)
            colors = cmap(0.25 + intensity * 0.75)
            self._ax.scatter(
                coords_pos[:, 0], coords_pos[:, 1],
                c=colors, s=7, alpha=0.96, rasterized=True, edgecolors='none', zorder=2,
            )

            norm = Normalize(vmin=vmin, vmax=vmax)
            sm = cm.ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array([])
            self._expr_colorbar = self._figure.colorbar(sm, ax=self._ax, fraction=0.04, pad=0.02)
            self._expr_colorbar.set_label(self._gene_display_name(), fontsize=9)
            self._annotate_top_expression_clusters(expr)
        else:
            self._express_hint.setText(t("{gene}: no detected expression").format(gene=self._gene_display_name()))

        self._ax.set_facecolor('#ffffff')
        self._ax.set_xticks([])
        self._ax.set_yticks([])
        self._ax.set_title(
            t("{gene}: {cells} expressing cells ({percent}%)").format(
                gene=self._gene_display_name(), cells=f"{n_positive:,}", percent=f"{pct_positive:.1f}"),
            color='#1d1d1f', fontsize=12,
        )
        self._finish_plot(limits)
        self._update_expression_status(expr)

    def _plot_pending_expression(self, title=None):
        self._expression_positive_mask = None
        self._express_hint.hide()
        title = title or t("Reading gene expression...") + " " + self._gene_display_name()
        if self._use_webgl():
            self._webgl.render_cells(self._coords, self._cluster_codes,
                                     np.full(len(self._coords), np.nan, dtype=np.float32), title=title)
            return
        limits = self._begin_plot()
        self._ax.scatter(self._coords[:, 0], self._coords[:, 1], c="#d1d1d6", s=3, edgecolors="none")
        self._ax.set(xticks=[], yticks=[], title=title)
        self._finish_plot(limits)

    def _clear_expression_colorbar(self):
        if self._expr_colorbar is not None:
            try:
                self._expr_colorbar.remove()
            except Exception:
                pass
            self._expr_colorbar = None

    def _gene_expression(self, gene: str) -> np.ndarray:
        return read_expression(self._adata, gene)

    def _gene_display_name(self):
        for column in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol"):
            if column in self._adata.var:
                value = self._adata.var.loc[self._current_gene, column]
                if pd.notna(value) and str(value).strip():
                    return str(value)
        return self._current_gene

    def _resolve_gene_name(self, text: str) -> str:
        query = text.strip()
        if not query or self._adata is None:
            return ''
        if query in self._adata.var_names:
            return query
        if query.casefold() in self._ambiguous_genes:
            return ''
        if self._gene_lookup:
            return self._gene_lookup.get(query.casefold(), "")
        if query in self._adata.var_names:
            return query
        lowered = query.lower()
        var_name_map = {str(g).lower(): str(g) for g in self._adata.var_names}
        if lowered in var_name_map:
            return var_name_map[lowered]
        for col in ('gene_symbols', 'gene_symbol', 'feature_name', 'symbol', 'name'):
            if col not in self._adata.var.columns:
                continue
            series = self._adata.var[col].astype(str)
            matches = series.str.lower() == lowered
            if matches.any():
                return str(self._adata.var_names[np.flatnonzero(matches.to_numpy())[0]])
        return ''

    def _expression_cluster_stats(self, expr: np.ndarray) -> list[tuple[str, float, float, int]]:
        if self._cluster_labels is None:
            return []
        if self._cluster_codes is None:
            self._cluster_codes = pd.Categorical(self._cluster_labels, categories=self._unique_clusters).codes
        codes = self._cluster_codes
        n_groups = len(self._unique_clusters)
        finite = np.isfinite(expr)
        totals = np.bincount(codes, minlength=n_groups)
        valid = np.bincount(codes[finite], minlength=n_groups)
        sums = np.bincount(codes[finite], weights=expr[finite], minlength=n_groups)
        positives = np.bincount(codes[finite & (expr > 0)], minlength=n_groups)
        stats = [(str(label), float(sums[i] / valid[i]), float(positives[i] / totals[i] * 100), int(totals[i]))
                 for i, label in enumerate(self._unique_clusters) if totals[i] and valid[i]]
        stats.sort(key=lambda x: (x[1], x[2]), reverse=True)
        return stats

    def _annotate_top_expression_clusters(self, expr: np.ndarray):
        for cl, mean_expr, pct_expr, _n in self._expression_cluster_stats(expr)[:3]:
            if mean_expr <= 0:
                continue
            mask = self._cluster_labels == cl
            cx, cy = self._coords[mask].mean(axis=0)
            label = self._cluster_names.get(str(cl), f"{t('Cluster')} {cl}")
            self._ax.annotate(
                f"{label}\n{pct_expr:.0f}%+",
                (cx, cy), fontsize=7, fontweight='bold', ha='center', va='center', zorder=3,
                bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor='#ff9500', alpha=0.82),
            )

    def _update_expression_status(self, expr: np.ndarray):
        self._express_hint.show()
        stats = self._expression_cluster_stats(expr)
        top = [s for s in stats if s[1] > 0][:3]
        n_positive = int((np.isfinite(expr) & (expr > 0)).sum())
        pct_positive = n_positive / max(len(expr), 1) * 100
        if not top:
            message = t("{gene}: no detected expression").format(gene=self._gene_display_name())
            self._status_bar.setText(message)
            self._express_hint.setText(message)
            return
        top_text = "; ".join(t("Cluster {cluster}: mean {mean}, {percent}%+").format(
            cluster=cl, mean=f"{mean:.2f}", percent=f"{pct:.0f}") for cl, mean, pct, _n in top)
        self._status_bar.setText(
            t("{gene}: {cells} expressing cells ({percent}%)").format(
                gene=self._gene_display_name(), cells=f"{n_positive:,}", percent=f"{pct_positive:.1f}") + " | " + top_text
        )
        best = top[0]
        evidence = label_counts(self._adata, np.isfinite(expr) & (expr > 0))
        self._express_hint.setText(
            t("{gene} strongest in Cluster {cluster} (mean={mean}, {percent}% expressing).").format(
                gene=self._gene_display_name(), cluster=best[0], mean=f"{best[1]:.2f}", percent=f"{best[2]:.0f}")
            + ("\n" + t("Expressing cells") + ": " + evidence if evidence else "")
        )

    # === Gene Search ===

    def _on_gene_text_changed(self, text: str):
        if self._gene_search_timer is None:
            return
        if not text.strip():
            self._clear_gene()
            return
        if self._resolve_gene_name(text):
            self._gene_search_timer.start(350)
        else:
            self._gene_search_timer.stop()
            if text.strip():
                self._gene_input.setStyleSheet("")

    def _on_gene_search(self):
        self._gene_search_timer.stop()
        gene = self._resolve_gene_name(self._gene_input.text())
        if not gene:
            self._current_gene = ""
            self._expression = self._pending_gene = None
            self._expression_gene = ""
            self._set_view_mode("clusters")
            self._gene_input.setStyleSheet("border: 1px solid #d62728;")
            text = self._gene_input.text().strip()
            key = "Ambiguous gene symbol: {gene}. Search a feature ID." if text.casefold() in self._ambiguous_genes else "Gene not found: {gene}"
            self._status_bar.setText(t(key).format(gene=text))
            return
        self._gene_input.setStyleSheet("")
        self._gene_input.blockSignals(True)
        self._current_gene = gene
        if self._expression_gene != gene:
            self._expression = None
            self._expression_gene = ""
            self._expression_positive_mask = None
        self._gene_input.setText(self._gene_display_name())
        self._gene_input.blockSignals(False)
        self._set_view_mode("expression")
        if self._expression_gene == gene and self._expression is not None:
            self._select_expression_cluster()
            self._update_expression_status(self._expression)

    def _on_gene_ready(self, data, gene, values, generation=None):
        if data is not self._adata or gene != self._current_gene or (generation is not None and generation != self._data_generation):
            return
        self._expression = values
        self._expression_gene = gene
        if self._view_mode == "expression":
            self._plot_expression_overlay(values)
            self._select_expression_cluster()
            self._update_expression_status(values)

    def _request_gene_read(self, data, gene):
        if self._gene_job is not None:
            same = self._gene_job.data is data and self._gene_job.gene == gene and self._gene_job.generation == self._data_generation
            self._pending_gene = None if same else (data, gene)
            return
        self._gene_job = GeneReadTask(data, gene, self._data_generation)
        self._gene_job.signals.ready.connect(self._on_gene_ready)
        self._gene_job.signals.failed.connect(self._on_gene_failed)
        self._gene_job.signals.finished.connect(self._on_gene_read_finished)
        QThreadPool.globalInstance().start(self._gene_job)

    def _on_gene_read_finished(self):
        self._gene_job = None
        pending, self._pending_gene = self._pending_gene, None
        if pending is not None and pending[0] is self._adata and pending[1] == self._current_gene:
            self._request_gene_read(*pending)

    def _on_gene_failed(self, data, gene, message, generation=None):
        if data is self._adata and gene == self._current_gene and (generation is None or generation == self._data_generation):
            if self._view_mode == "expression":
                self._plot_pending_expression(t("Expression unavailable: {gene}").format(gene=self._gene_display_name()))
            self._status_bar.setText(message)

    def _select_expression_cluster(self):
        if self._expression is not None and self._cluster_labels is not None:
            stats = self._expression_cluster_stats(self._expression)
            top_cl = next((cl for cl, mean, _pct, _n in stats if mean > 0), None)
            if top_cl is not None:
                for i in range(self._cluster_dropdown.count()):
                    if self._cluster_dropdown.itemData(i) == str(top_cl):
                        self._cluster_dropdown.setCurrentIndex(i)
                        break

    def _quick_search(self, gene: str):
        self._gene_input.setText(gene)
        self._on_gene_search()

    def _quick_search_selected(self):
        gene = self._quick_marker_combo.currentData()
        if gene:
            self._quick_search(str(gene))

    def _clear_gene(self):
        self._current_gene = ""
        self._expression = None
        self._expression_gene = ""
        self._pending_gene = None
        self._expression_positive_mask = None
        if self._gene_search_timer is not None:
            self._gene_search_timer.stop()
        self._gene_input.blockSignals(True)
        self._gene_input.setText("")
        self._gene_input.blockSignals(False)
        self._gene_input.setStyleSheet("")
        self._set_view_mode("clusters")

    # === Cluster Selection + Naming ===

    def _on_cluster_selected(self, idx):
        self._auto_label.hide()
        if idx <= 0:
            return
        cl = self._cluster_dropdown.currentData()
        existing = self._cluster_names.get(str(cl), "")
        self._current_cluster_label.setText(f"{t('Cluster')} {cl}  {existing}")
        self._cluster_name_input.setText(existing if existing else "")
        n_cells = (self._cluster_labels == cl).sum()
        mask = self._cluster_labels == cl
        summary = label_counts(self._adata, mask)
        if summary:
            fine = label_counts(self._adata, mask, "celltypist_subtype")
            self._auto_label.setText(t("Cluster {cluster}").format(cluster=cl) + "\n" + summary
                                     + ("\n" + fine if fine else ""))
            self._auto_label.show()
        self._status_bar.setText(t("Cluster {cluster}: {cells} cells").format(cluster=cl, cells=f"{n_cells:,}"))
        self._show_markers_for_cluster(str(cl))

    def _assign_name(self):
        name = self._cluster_name_input.text().strip()
        if not name:
            return
        idx = self._cluster_dropdown.currentIndex()
        if idx <= 0:
            return
        cl = str(self._cluster_dropdown.currentData())
        try:
            ctx = self._context_getter() if self._context_getter else None
            if ctx is not self._loaded_context or ctx.adata is not self._source_data:
                raise ValueError(t("Project changed. Reopen interactive annotation before saving."))
            self._cluster_names = ctx.assign_cluster_name(self._cluster_key, cl, name, self._annotation_basis)
        except Exception as exc:
            self._status_bar.setText(t("Annotation was not saved.") + " " + str(exc))
            QMessageBox.warning(self, t("Could not save annotation"), str(exc))
            return

        self._refresh_named_list()
        self._cluster_dropdown.setItemText(idx, f"{t('Cluster')} {cl}  → {name}")
        self.annotation_assigned.emit(cl, name)
        self._annotation_notice = ""
        self._on_cluster_selected(idx)
        if self._view_mode == "expression":
            self._plot_expression_overlay()
        else:
            self._plot_clusters()
        self._status_bar.setText(t("Cluster {cluster} named: {name}").format(cluster=cl, name=name))

    def _refresh_named_list(self):
        self._named_list.clear()
        self._named_group.setVisible(bool(self._cluster_names))
        self._export_csv_btn.setEnabled(bool(self._cluster_names))
        for cluster, name in sorted(self._cluster_names.items()):
            count = int((self._cluster_labels == cluster).sum())
            self._named_list.addItem(t("Cluster {cluster}: {cells} cells").format(
                cluster=cluster, cells=f"{count:,}") + f" → {name}")
            self._named_list.item(self._named_list.count() - 1).setToolTip(name)

    def _update_status(self):
        if self._adata is not None:
            self._status_bar.setText(
                t("{cells} cells | {genes} genes | {clusters} clusters | {named} named").format(
                    cells=f"{self._adata.n_obs:,}", genes=f"{self._adata.n_vars:,}",
                    clusters=len(self._unique_clusters), named=len(self._cluster_names))
                + (" | " + self._annotation_notice if self._annotation_notice else "")
            )

    # === Marker Table ===

    def _show_markers_for_cluster(self, cl: str):
        """Compute and display top marker genes for the selected cluster."""
        if getattr(self._adata, "isbacked", False):
            self._marker_table.setText(t("Markers require a saved analysis; full expression is not loaded in browsing mode."))
            return
        context = self._context_getter() if self._context_getter else None
        if self._subcluster_view:
            record = self._source_data.uns.get("scatelier_subclusters", {}).get(self._cluster_key, {})
            if (context is None or not context.is_complete("s12_subcluster")
                    or record.get("basis") != cluster_basis(self._source_data, self._cluster_key)):
                self._marker_table.setText(t("Subcluster results are not current. Run the selected population again."))
                return
            result = record.get("marker_top", pd.DataFrame())
            self._render_marker_table(result, cl)
            return
        if (context is not None and hasattr(context, "is_complete") and not context.is_complete("s09_markers")) or not markers_are_current(self._adata, self._cluster_key):
            self._marker_table.setText(t("Run Marker Gene Detection for the current grouping before using saved markers."))
            return
        if self._adata is None or 'rank_genes_groups' not in self._adata.uns:
            self._marker_table.setText(t("Run Marker Gene Detection to view saved markers."))
            return

        try:
            result = self._adata.uns["scatelier_marker_top"]
            self._render_marker_table(result, cl)
        except Exception as e:
            self._marker_table.setText(f"(Markers unavailable: {e})")

    def _render_marker_table(self, result, cl):
        try:
            if not isinstance(result, pd.DataFrame) or "group" not in result:
                self._marker_table.setText(t("No significant markers for this subcluster."))
                return
            top = result[result["group"].astype(str).eq(cl)].head(15)
            if len(top) == 0:
                self._marker_table.setText(f"Cluster {cl}: no significant markers")
                return
            lines = [f"<b>{escape(t('Cluster'))} {escape(cl)}: {escape(t('Top Markers'))}</b><br>"]
            for _, row in top.iterrows():
                lines.append(
                    f"<b>{escape(str(row.get('display_name', row['names'])))}</b> "
                    f"(logFC={row.get('logfoldchanges',0):.2f}, "
                    f"padj={row.get('pvals_adj',1):.1e})"
                )
            self._marker_table.setText("<br>".join(lines))
        except Exception as e:
            self._marker_table.setText(f"(Markers unavailable: {e})")


    def _use_webgl(self):
        if self._adata.n_obs < 50000:
            if self._webgl is not None:
                self._webgl.hide()
            self._canvas.show()
            return False
        if self._webgl is None:
            from scatelier.gui.widgets.webgl_scatter import WebGLScatter
            self._webgl = WebGLScatter(self)
            self._webgl.render_error.connect(self._status_bar.setText)
            self._webgl.render_complete.connect(self._on_webgl_rendered)
            self._webgl.setMinimumSize(300, 300)
            self._webgl.cell_clicked.connect(self._on_cell_clicked)
            self._plot_layout.insertWidget(self._plot_layout.indexOf(self._canvas), self._webgl, stretch=1)
        self._canvas.hide()
        self._webgl.show()
        return True

    def _on_cell_clicked(self, index):
        if 0 <= index < len(self._cluster_labels):
            cluster = str(self._cluster_labels[index])
            match = self._cluster_dropdown.findData(cluster)
            if match >= 0:
                self._cluster_dropdown.setCurrentIndex(match)

    # === Lasso Split ===

    _lasso_active = False

    def _toggle_lasso_split(self):
        """Enable lasso selection to split the selected cluster."""
        from matplotlib.widgets import LassoSelector
        from matplotlib.path import Path

        if self._lasso_active:
            self._lasso_active = False
            self._lasso_split_btn.setText("Split Cluster")
            if hasattr(self, '_lasso_selector'):
                self._lasso_selector.set_active(False)
            return

        idx = self._cluster_dropdown.currentIndex()
        if idx <= 0:
            return
        cl = str(self._cluster_dropdown.currentData())
        self._lasso_active = True
        self._lasso_split_btn.setText("Drawing... Esc to cancel")

        def on_lasso(vertices):
            path = Path(vertices)
            mask = self._cluster_labels == cl
            coords_sub = self._coords[mask]
            inside = path.contains_points(coords_sub)
            selected_idx = np.where(mask)[0][inside]

            if len(selected_idx) < 10:
                self._status_bar.setText("Too few cells selected. Draw a larger region.")
                self._lasso_active = False
                self._lasso_split_btn.setText("Split Cluster")
                return

            # Create new cluster
            new_cl = str(max(int(c) for c in self._unique_clusters if c.isdigit()) + 1)
            self._cluster_labels[selected_idx] = new_cl
            self._unique_clusters = sorted(set(self._cluster_labels),
                                           key=lambda x: (x.isdigit(), x))

            # Update AnnData
            barcodes = self._adata.obs_names[selected_idx].tolist()
            self._adata.obs.loc[barcodes, self._cluster_key] = new_cl

            # Update dropdown
            self._cluster_dropdown.addItem(f"Cluster {new_cl} (split)", new_cl)
            self._status_bar.setText(
                f"Split: {len(selected_idx)} cells → new Cluster {new_cl}"
            )
            self._lasso_active = False
            self._lasso_split_btn.setText("Split Cluster")
            self._plot_clusters()

        self._lasso_selector = LassoSelector(self._ax, onselect=on_lasso,
                                            props=dict(color='#007aff', linewidth=2))

    # === Export ===

    def _export_annotations(self):
        """Save cluster annotations to CSV."""
        try:
            if self._annotation_basis != cluster_basis(self._source_data, self._cluster_key):
                raise ValueError(t("Clusters changed. Reopen interactive annotation before exporting."))
        except (AttributeError, ValueError) as exc:
            QMessageBox.warning(self, t("Could not export annotations"), str(exc))
            return
        from PySide6.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(self, "Export Annotations", "",
                                              "CSV Files (*.csv)")
        if not path:
            return
        df = pd.DataFrame({
            'cluster': list(self._cluster_names.keys()),
            'cell_type': list(self._cluster_names.values()),
            'n_cells': [(self._cluster_labels == c).sum() for c in self._cluster_names],
        })
        df.to_csv(path, index=False)
        self._status_bar.setText(f"Exported to {path}")

    def get_params(self) -> dict[str, Any]:
        return {"cluster_names": self._cluster_names, "cluster_key": self._cluster_key}
