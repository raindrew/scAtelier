"""Minimal shared workspace for analysis pages."""

from __future__ import annotations

import os
import re
from html import escape
from pathlib import Path
from typing import Any

import numpy as np
from matplotlib.figure import Figure
from matplotlib.image import imread
from PySide6.QtCore import Qt, QSize, QUrl, QFile
from PySide6.QtGui import QImage, QDesktopServices
from PySide6.QtWidgets import QLabel, QTextBrowser, QVBoxLayout, QWidget, QGroupBox, QToolButton, QScrollArea, QFrame, QHBoxLayout, QSizePolicy

from scatelier.engine.shared.i18n import TRANSLATIONS, get_language, t
from scatelier.engine.shared.output_files import MODULE_OUTPUT_DIRS
from scatelier.gui.help_text import module_help, render_help_html
from scatelier.gui.widgets.figure_viewer import FigureViewer
from scatelier.gui.widgets.chrome import icon, tool
from scatelier.gui.widgets.result_table import ResultTable
from scatelier.gui.widgets.controls import NoWheelComboBox
from scatelier.gui.widgets.param_editor import ParamEditor


def _figure_label(path):
    stem = Path(path).stem
    key = stem.lower()
    if key.endswith("_subtypes"):
        return t("Reference subtypes")
    if key.endswith("_celltypes"):
        return t("Broad types")
    if key == "heatmap_modules":
        return t("Gene sets")
    if key.startswith("violin_panel_"):
        return t("Violin plot {number}").format(number=key.rsplit("_", 1)[-1])
    for suffix, label in (("qc_violin", "Violin"), ("qc_scatter", "Scatter"),
                          ("umap_clusters", "UMAP by cluster"), ("umap_sample", "UMAP by sample")):
        if key.endswith(suffix):
            return t(label)
    return stem.replace("_", " ")


def _saved_text(message):
    """Translate previously rendered built-in messages without changing the project."""
    if get_language() == "zh":
        return t(message)
    for key, languages in TRANSLATIONS.items():
        if languages.get("zh") == message:
            return t(key)
    return message


def _program_text(message):
    # Legacy projects saved the formatted coverage, not its individual fields.
    pattern = r"(.+?)：(部分匹配|未评分)（匹配 (\d+)/(\d+)，其中另有 (\d+) 个名称有歧义）。"
    match = re.fullmatch(pattern, message) or re.fullmatch(
        r"(.+?): (Partial match|Not scored) \((\d+)/(\d+) matched; (\d+) ambiguous\)\.", message)
    if match:
        name, label, matched, total, ambiguous = match.groups()
        return t("{name}: {status} ({matched}/{total} matched; {ambiguous} ambiguous).").format(
            name=name, status=_saved_text(label), matched=matched, total=total, ambiguous=ambiguous)
    return _saved_text(message)


def _compatibility_notice(module, message):
    return module == "s10_annotation" and message.startswith(("Compatibility: scikit-learn ", "环境兼容：scikit-learn "))


def _summary_message(module, message, metrics):
    # Only replace recognized headlines; preserve custom output and diagnostics.
    if _compatibility_notice(module, message) and metrics.get("sklearn_training"):
        return t("Compatibility: scikit-learn {trained} (model) / {runtime} (local). Review predictions.").format(
            trained=metrics["sklearn_training"], runtime=metrics.get("sklearn_runtime", "?"))
    if module == "s10_annotation" and "unassigned_cells" in metrics and "n_cell_types" in metrics:
        if message.startswith(("Mixed clusters:", "混合群")):
            groups = metrics.get("mixed_clusters", [])
            if groups:
                return t("Mixed clusters: {count} (IDs: {groups}). Per-cell labels retained.").format(
                    count=len(groups), groups=", ".join(map(str, groups)))
        if re.match(r"^\d+ (broad types|cell types|个大类|种细胞类型)", message):
            template = ("{n} broad types · Unassigned: {unknown} broad, {fine} subtype"
                        if "unassigned_subtypes" in metrics else "{n} cell types · {unknown} unassigned")
            return t(template).format(n=metrics["n_cell_types"], unknown=metrics["unassigned_cells"],
                                      fine=metrics.get("unassigned_subtypes", 0))
    if module == "s11_modules":
        match = re.match(r"^(scanpy|aucell)(?:: scored | 已评分 )(\d+)/(\d+) ", message)
        if match:
            method, count, total = match.groups()
            summary = t("{method}: scored {count}/{total} gene sets. Scores are not probabilities or significance tests.").format(
                method=metrics.get("score_method", method), count=metrics.get("n_modules", count),
                total=metrics.get("set_count", total))
            names = metrics.get("unscored_sets")
            if names is None:
                legacy = re.search(r"(?:未评分：|Fewer than three matching features: )(.+)[.。]$", message)
                names = [legacy.group(1)] if legacy else []
            if names:
                summary += " " + t("Fewer than three matching features: {names}.").format(names=", ".join(names))
            return summary
    if module == "s06_cell_cycle" and message.startswith(("Cell cycle scored:", "细胞周期各阶段细胞数：")):
        counts = metrics.get("phase_counts", {})
        if isinstance(counts, dict) and counts and all(isinstance(n, int) for n in counts.values()):
            sep = "：" if get_language() == "zh" else ": "
            total = sum(counts.values()) or 1
            return t("Cell cycle scored: {counts}").format(
                counts=" · ".join(f"{phase}{sep}{n:,} ({100*n/total:.1f}%)" for phase, n in counts.items()))
    templates = {
        "s02_qc": ("QC preview:", "QC preview: {n_flagged:,} flagged out of {n_cells_before:,}. No cells removed. Apply in Filter Cells."),
        "s03_doublets": ("Detected ", "{total_doublets:,} predicted doublets among {tested_cells:,} tested cells. Untested: {untested_cells:,}. No cells removed."),
        "s04_filter": ("Filtered ", "Retained {n_after:,} of {n_before:,} cells ({pct_retained}%). Exclusions recorded."),
        "s05_normalize": ("Normalized to CP", "Target count: {target_sum:,}. Highly variable genes: {n_hvg:,} ({hvg_flavor})."),
        "s07_batch": ("batch_enabled=false", "Batch correction disabled. Step skipped."),
        "s08_clustering": ("Leiden (r=", "Leiden: {n_clusters} clusters at resolution {resolution}."),
        "s09_markers": ("Marker detection:", "Significant markers: {n_markers:,}."),
        "s10_annotation": ("Annotated ", "{n_cell_types} cell types annotated using {method}."),
        "s15_genepanel": ("Generated ", "Generated {n_figures} figures for {n_genes} genes."),
    }
    if module not in templates or not message.startswith(templates[module][0]):
        return _saved_text(message)
    values = dict(metrics)
    if "method" in values:
        values["method"] = t(str(values["method"]))
    try:
        return t(templates[module][1]).format(**values)
    except (KeyError, ValueError, TypeError):
        return message


def _qc_preview(info):
    counts = info["qc_directions"]
    rows = []
    for metric, label in (("total_counts", "Counts"), ("n_genes_by_counts", "Genes"), ("pct_counts_mt", "MT%")):
        row = counts.get(metric)
        if not row or (metric == "pct_counts_mt" and not info.get("qc_mt_available", True)):
            rows.append(f"{t(label)}: " + t("Not available"))
            continue
        upper = (f"{row['above_upper']:,}" if metric == "pct_counts_mt" or info.get("cap_high_rna", True)
                 else t("Off"))
        rows.append(f"{t(label)}: {row['below_lower']:,} / {upper} / {row['nonfinite']:,}")
    total = info["n_cells_before"]
    retained = total - info["n_flagged"]
    return [
        t("Would retain {n:,} ({pct:.1f}%). High RNA alone: {high:,}.").format(
            n=retained, pct=100 * retained / max(1, total), high=info["qc_high_rna_only"]),
        t("Low / high / invalid (overlap possible)") + "  ·  " + "  ·  ".join(rows),
    ]


def _analysis_notes(module, info):
    from scatelier.engine.shared.decision_review import selection_notes
    lines = selection_notes(info) if module in ("s02_qc", "s04_filter") else []
    if module == "s02_qc" and (info.get("qc_reason_counts") or info.get("qc_mt_available") is False):
        counts = info.get("qc_reason_counts") or {}
        limit = info.get("qc_mt_upper")
        mt = f" (>{limit:.2f}%)" if limit is not None else ""
        template = ("Flags may overlap: MT% unavailable · genes {genes:,} · counts {total:,}."
                    if info.get("qc_mt_available") is False
                    else "Flags may overlap: MT%{mt} {mito:,} · genes {genes:,} · counts {total:,}.")
        if info.get("qc_directions"):
            lines.extend(_qc_preview(info))
        else:
            lines.append(t(template).format(mt=mt, mito=counts.get("pct_counts_mt", 0),
                         genes=counts.get("n_genes_by_counts", 0), total=counts.get("total_counts", 0)))
        if info.get("qc_adaptive_only"):
            lines.append(t("Adaptive limits flagged {n:,} extra cells beyond fixed limits. Review before filtering.").format(
                n=info["qc_adaptive_only"]))
    elif module == "s02_qc" and info.get("qc_directions"):
        lines.extend(_qc_preview(info))
    if module == "s02_qc" and info.get("qc_boundary_review"):
        lines.append(t("{n:,} borderline cells retained. Check depth and MT%.").format(n=info["qc_boundary_review"]))
    if module == "s02_qc" and info.get("qc_low_rna_kept"):
        lines.append(t("Low RNA: {n:,} retained for review.").format(n=info["qc_low_rna_kept"]))
    if module == "s02_qc" and info.get("qc_mt_kept"):
        lines.append(t("Skewed MT%: {n:,} retained for review.").format(n=info["qc_mt_kept"]))
        if info.get("qc_method") == "adaptive_mt":
            lines.append(t("Compare doublet thresholds and unassigned clusters on a separate branch."))
    elif module == "s02_qc" and info.get("qc_lineage_candidates"):
        lines.append(t("Uneven MT loss: {n:,} flagged for review. RNA signals are not cell labels.").format(
            n=info["qc_lineage_candidates"]))
    elif module == "s02_qc" and info.get("qc_mt_candidates"):
        lines.append(t("{n:,} flagged cells qualify for optional MT review.").format(n=info["qc_mt_candidates"]))
    if module == "s02_qc":
        from scatelier.engine.research_evidence import mt_limits
        ranges = info.get("qc_ranges") or {}
        bounds = []
        for metric, name in (("total_counts", "Counts"), ("n_genes_by_counts", "Genes")):
            for direction, symbol in (("lower", "≥"), ("upper", "≤")):
                values = ranges.get(metric, {}).get(direction)
                if isinstance(values, list) and len(values) == 2 and all(type(v) in (float, int) for v in values):
                    label = " – ".join(dict.fromkeys(f"{v:.2f}" for v in values))
                    bounds.append(f"{t(name)} {symbol} {label}")
        if bounds:
            lines.append(t("Applied limits by library") + ": " + " · ".join(bounds))
        if mt := mt_limits(info):
            if info.get("qc_method") in {"adaptive", "strict_adaptive", "adaptive_raw", "adaptive_mt", "low_rna"} and info.get("qc_mt_available") is not False:
                mt += " " + t("Max MT% is a ceiling. Adaptive QC can set a lower limit per library.")
            lines.append(mt)
    if module == "s03_doublets" and isinstance(info.get("sample_stats"), dict):
        cutoffs = [row.get("threshold") for row in info["sample_stats"].values()
                   if isinstance(row, dict) and row.get("status") == "tested"]
        values = [v for v in cutoffs if type(v) in (int, float) and 0 <= v <= 1]
        if values:
            lines.append(t("Doublet Score Threshold") + ": " +
                         " – ".join(dict.fromkeys(f"{v:.4g}" for v in (min(values), max(values)))))
    if module == "s03_doublets" and info.get("priority_candidates"):
        lines.append(t("Possible missed doublets: review {n:,} candidates first. Kept by default.").format(
            n=info["priority_candidates"]))
    if module == "s03_doublets" and info.get("doublet_recovered"):
        if info.get("mix_recovered"):
            lines.append(t("{n:,} joint calls; {k:,} mixture calls kept by default.").format(
                n=info["doublet_recovered"], k=info["mix_recovered"]))
        elif info.get("refit_recovered"):
            lines.append(t("{n:,} joint calls, including {k:,} from repeat fits.").format(
                n=info["doublet_recovered"], k=info["refit_recovered"]))
        elif info.get("coex_recovered"):
            lines.append(t("{n:,} joint calls, including {k:,} from co-expression review.").format(
                n=info["doublet_recovered"], k=info["coex_recovered"]))
        else:
            lines.append(t("{n:,} joint calls included in doublet filtering.").format(n=info["doublet_recovered"]))
    if module == "s03_doublets" and info.get("doublet_watch"):
        lines.append(t("{n:,} watch only, kept.").format(n=info["doublet_watch"]))
    if module == "s03_doublets" and info.get("doublet_candidates"):
        lines.append(t("{n:,} additional candidates in Table. Kept by default.").format(n=info["doublet_candidates"]))
    if module == "s04_filter" and (info.get("excluded_mixture") or info.get("retained_mixture")):
        lines.append(t("Mixture review: {n:,} kept, {k:,} removed.").format(
            n=info.get("retained_mixture", 0), k=info.get("excluded_mixture", 0)))
    if module == "s04_filter" and info.get("excluded_candidates"):
        lines.append(t("Includes {n:,} review candidates.").format(n=info["excluded_candidates"]))
    if module == "s04_filter" and info.get("graph_guard_status") == "accepted":
        lines.append(t("Graph checks passed · {n:,} restored · {k:,} removed.").format(
            n=info["boundary_retained"], k=info["boundary_removed"]))
    elif module == "s04_filter" and info.get("boundary_version") and not info.get("graph_guard_status"):
        lines.append(t("Retest: {n:,} MT exclusions retained · {k:,} additional candidates removed.").format(
            n=info.get("boundary_retained", 0), k=info.get("boundary_removed", 0)))
    if module == "s02_qc" and info.get("qc_rna_review"):
        lines.append(t("{n:,} high-RNA cells kept for review. Check doublets separately.").format(n=info["qc_rna_review"]))
    if module == "s02_qc" and info.get("qc_retention_gap_pp") is not None:
        lines.append(t("Largest within-sample pass rate gap: {gap:g} pp (reference types with 20+ cells).").format(
            gap=info["qc_retention_gap_pp"]))
    if module == "s04_filter" and "excluded_qc" in info and "excluded_doublets" in info:
        lines.append(t("Excluded: QC {qc:,} · additional doublets {doublets:,}.").format(
            qc=info["excluded_qc"], doublets=info["excluded_doublets"]))
        if info.get("untested_qc"):
            lines.append(t("Not tested for doublets after QC: {n:,}. Not negative calls.").format(n=info["untested_qc"]))
    if module == "s09_markers" and info.get("n_markers"):
        if "unique_markers" in info:
            lines.append(t("{n:,} distinct genes.").format(n=info["unique_markers"]))
        lines.append(t("Absolute score order · Top 10 by |log2 FC| per cluster." if info.get("absolute_rank")
                       else "Score order · Top 10 by |log2 FC| per cluster."))
    if module == "s10_annotation" and "unassigned_cells" in info:
        if info.get("cell_version") == "cell-first-v1" and all(
                type(info.get(key)) is int for key in ("cell_changes", "partition_changes", "graph_low")):
            lines.append(t("Reviewed: {n:,} changes · {k:,} by cell markers · {low:,} low support.").format(
                n=info["partition_changes"], k=info["cell_changes"], low=info["graph_low"]))
        elif info.get("graph_version") == "graph-consensus-v1" and all(
                type(info.get(key)) is int for key in ("graph_changes", "graph_low")):
            lines.append(t("Graph review: {n:,} changes · {k:,} cells with low support.").format(
                n=info["graph_changes"], k=info["graph_low"]))
        elif info.get("neighborhood_changes"):
            lines.append(t("Labels adjusted: {n:,} · {k:,} by neighborhood.").format(
                n=info["partition_changes"], k=info["neighborhood_changes"]))
        elif info.get("partition_version"):
            lines.append(t("Five partitions: {n:,} changes · {k:,} conflicts kept.").format(
                n=info.get("partition_changes", 0), k=info.get("partition_conflicts", 0)))
        if (info.get("stable_version") == "stable-mt-v1"
                and all(type(info.get(k)) is int for k in ("stable_suggested", "stable_tagged", "stable_conflicts"))):
            lines.append(t("QC sensitivity: {n:,} RNA suggestions · {k:,} singlet tags in agreement. Primary counts unchanged.").format(
                n=info["stable_suggested"], k=info["stable_tagged"]))
            if info.get("stable_conflicts"):
                lines.append(t("{n:,} suggestions with doublet tags excluded from both counts.").format(
                    n=info["stable_conflicts"]))
        if info.get("granulocyte_updates"):
            lines.append(t("Granulocyte review: {n:,} revised. Check markers and original model calls.").format(
                n=info["granulocyte_updates"]))
        if info.get("lineage_revised") or info.get("lineage_conflict") or info.get("lineage_isolated"):
            lines.append(t("Review: {n:,} revised · {k:,} kept their original label. Unassigned counts only Unknown.").format(
                n=info.get("lineage_revised", 0), k=info.get("lineage_conflict", 0) + info.get("lineage_isolated", 0)))
            lines.append(t("Conflicts: {n:,} · isolated signals: {k:,}.").format(
                n=info.get("lineage_conflict", 0), k=info.get("lineage_isolated", 0)))
        if info.get("lineage_limited_panel"):
            lines.append(t("Insufficient marker coverage for {n:,} cells. Cluster labels kept.").format(
                n=info["lineage_limited_panel"]))
        if info.get("competing_clusters"):
            lines.append(t("Review competing immune labels in Cluster evidence: {ids}.").format(
                ids=", ".join(map(str, info["competing_clusters"][:12]))))
        if info.get("lineage_review_pct", 0) >= 5:
            lines.append(t("Lineage, precursor or ILC labels: {pct:g}%. Check tissue markers and subtype pairs; labels are not merged.").format(
                pct=info["lineage_review_pct"]))
        if info.get("atypical_pairs"):
            lines.append(t("Unusual pairs: {n:,} cells differ from the usual broad label for their subtype. Review even high scores.").format(
                n=info["atypical_pairs"]))
        labels = info.get("rare_labels")
        if labels is None:
            labels = {k: n for k, n in info.get("composition", {}).items() if k != "Unknown" and 0 < n <= 3}
        if labels:
            lines.append(t("Review labels with 1-3 cells: {labels}.").format(
                labels=", ".join(f"{name} ({n})" for name, n in labels.items())))
        if info.get("mixed_clusters"):
            lines.append(t("Mixed: at least two known labels, each with 3+ cells and at least 5% of the cluster."))
    if module == "s11_modules":
        for key, title in (("symbol_updates", "Updated symbols"), ("filtered_symbols", "Removed by filtering"),
                           ("absent_symbols", "Not found before filtering")):
            values = info.get(key)
            if values:
                items = [f"{k} → {v}" for k, v in values.items()] if isinstance(values, dict) else values
                lines.append(t(title) + ": " + ", ".join(items))
    return lines


class AnalysisWorkspace(QWidget):
    """Shared, low-noise UI for module parameters and results."""

    def __init__(self, module_id: str, parent=None):
        super().__init__(parent)
        self.module_id = module_id
        self._has_figure = False
        self._summary_height = 140
        self.param_editor = ParamEditor(module_id=module_id)
        self.figure_viewer = FigureViewer()
        self.figure_choice = NoWheelComboBox()
        self.figure_choice.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.figure_choice.setMinimumWidth(178)
        self.figure_choice.setMaximumWidth(210)
        self.figure_choice.setAccessibleName(t("Result figure"))
        self.figure_choice.activated.connect(self._choose_figure)
        self.figure_choice.hide()
        self.figure_viewer._toolbar.addWidget(self.figure_choice)
        self.status_label = QLabel(t("Ready"))
        self.status_label.setStyleSheet("color: #6e6e73; font-size: 12px;")
        self.status_label.hide()

        self.result_summary = QTextBrowser()
        self.result_summary.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.result_summary.setReadOnly(True)
        self.result_summary.setOpenLinks(False)
        self.result_summary.setOpenExternalLinks(False)
        self.result_summary.anchorClicked.connect(self._open_export_folder)
        self._export_folder = None
        self.result_summary.setMaximumHeight(140)
        self.result_summary.setStyleSheet(
            "background: #ffffff; color: #20242b; border: none; border-top: 1px solid #e2e6ec; "
            "padding: 6px 0; font-size: 12px;"
        )
        self.result_summary.hide()
        self.figure_viewer.hide()

        self.help_box = QGroupBox()
        help_layout = QVBoxLayout(self.help_box)
        self.help_label = QLabel(render_help_html(module_id, module_help(module_id)))
        self.help_label.setTextFormat(Qt.RichText)
        self.help_label.setWordWrap(True)
        self.help_label.setStyleSheet("color: #1d1d1f; font-size: 12px;")
        self.help_label.setAlignment(Qt.AlignTop)
        self.help_scroll = QScrollArea()
        self.help_scroll.setWidgetResizable(True)
        self.help_scroll.setFrameShape(QFrame.NoFrame)
        self.help_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.help_scroll.setWidget(self.help_label)
        help_layout.addWidget(self.help_scroll)
        self.help_box.setMaximumHeight(300)
        self.help_box.setMinimumHeight(180)
        self.help_box.hide()
        self.help_toggle = QToolButton()
        self.help_toggle.setObjectName("disclosure")
        self.help_toggle.setIcon(icon("CircleHelp"))
        self.help_toggle.setToolTip(t("Guide"))
        self.help_toggle.setAutoRaise(True)
        self.help_toggle.setText(t("Guide"))
        self.help_toggle.setCheckable(True)
        self.help_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.help_toggle.toggled.connect(self.help_box.setVisible)
        self.help_toggle.toggled.connect(self._toggle_help)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(7)
        self.actions = QHBoxLayout()
        self.actions.addWidget(self.help_toggle)
        self.time_label = QLabel()
        self.time_label.setObjectName("subtitle")
        self.time_label.hide()
        self.actions.addWidget(self.time_label)
        self.actions.addStretch()
        self.table = None
        if module_id in {"s02_qc", "s03_doublets", "s04_filter", "s09_markers", "s10_annotation"}:
            self.table = ResultTable()
            self.table_controls = QHBoxLayout()
            self.table_controls.addWidget(self.table.choice)
            self.table_controls.addWidget(self.table.limit)
            self.table_controls.addStretch()
            self.table_toggle = tool("Table2", "Table", False)
            self.table_toggle.setText(t("Table"))
            self.table_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
            self.table_toggle.setFixedWidth(94)
            self.table_toggle.toggled.connect(lambda _: self._toggle_help(self.help_toggle.isChecked()))
            self.save_table = tool("Download", "Save table")
            self.table.available.connect(self._update_table_export)
            self.save_table.clicked.connect(self.table.save_csv)
            self.table.available.connect(self.save_table.setEnabled)
            for button in (self.table_toggle, self.save_table):
                self.actions.addWidget(button)
                button.hide()
        if self.module_id not in {"s08_clustering", "s02_qc"}:
            self.actions.addWidget(self.figure_viewer.tools)
            self.figure_viewer.tools.hide()
        layout.addLayout(self.actions)
        self.intro = QLabel()
        self.intro.setTextFormat(Qt.RichText)
        self.intro.setAlignment(Qt.AlignTop)
        self.intro.setWordWrap(True)
        self.intro.setStyleSheet("color: #40576c; padding: 6px 0;")
        self.intro.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        layout.addWidget(self.intro)
        layout.addWidget(self.help_box)
        # The main window docks the editor in the shared inspector. Standalone
        # workspaces keep it inline (e.g. an embedded export view).
        layout.addWidget(self.param_editor)
        layout.addWidget(self.status_label)
        layout.addWidget(self.result_summary)
        if self.table is not None:
            layout.addLayout(self.table_controls)
            layout.addWidget(self.table, stretch=1)
        layout.addWidget(self.figure_viewer, stretch=1)
        if self.table is None:
            layout.setAlignment(Qt.AlignTop)

    def _update_table_export(self, available):
        filtered = available and self.table.filtered_cells()
        button = self.save_table
        button.setText(t("Export all") if filtered else "")
        button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon if filtered else Qt.ToolButtonIconOnly)
        button.setFixedWidth(48 + button.fontMetrics().horizontalAdvance(button.text()) if filtered else 34)
        button.setToolTip(t("Export all cells, including those outside the filter") if filtered
                          else t("Save entire selected CSV (all rows)"))
        button.setAccessibleName(button.toolTip())

    def _toggle_help(self, expanded):
        self.intro.setVisible(not expanded and self.result_summary.isHidden())
        viewing = False
        if self.table is not None:
            available = bool(self.table.sources)
            viewing = available and (not self._has_figure or self.table_toggle.isChecked())
            self.table_toggle.setVisible(available and self._has_figure and not expanded)
            self.table_toggle.setText(t("Figures") if viewing else t("Table"))
            self.table_toggle.setIcon(icon("Images" if viewing else "Table2"))
            self.table_toggle.setToolTip(self.table_toggle.text())
            self.table_toggle.setAccessibleName(self.table_toggle.text())
            self.table.setVisible(viewing and not expanded)
            self.table.show_controls(viewing and not expanded)
            self.save_table.setVisible(viewing and not expanded)
        self.figure_viewer.setVisible(not expanded and self._has_figure and not viewing)
        self.figure_viewer.tools.setVisible(not expanded and self._has_figure and not viewing)
        if not self.result_summary.isHidden():
            self.result_summary.setMaximumHeight(120 if expanded else self._summary_height)

    def set_parameter_definitions(self, definitions):
        self.param_editor.set_definitions(definitions)
        content = module_help(self.module_id)
        self.intro.setText(f"<p>{escape(content.overview)}</p><p><b>{escape(t('Outputs'))}</b></p>"
                           f"<p>{escape(content.outputs)}</p>")
        parts = [render_help_html(self.module_id, content)]
        for label, explanation in self.param_editor.help_entries():
            if explanation:
                parts.append(f"<p><b>{escape(label)}</b><br>{escape(explanation)}</p>")
        self.help_label.setText("".join(parts))
        if self.module_id == "s19_export":
            # The active project already determines the destination.
            self.param_editor.set_field_visible("project_dir", False)

    def get_params(self) -> dict[str, Any]:
        values = self.param_editor.get_values()
        if self.module_id == "s19_export":
            values.pop("project_dir", None)
        return values

    def insert_before_figure(self, widget: QWidget) -> None:
        layout = self.layout()
        idx = layout.indexOf(self.figure_viewer)
        layout.insertWidget(max(idx, 0), widget)

    def set_results(self, result) -> None:
        self.figure_choice.clear()
        self.figure_choice.hide()
        self._export_folder = None
        self._has_figure = False
        self.help_toggle.setChecked(False)
        self.intro.hide()
        self.status_label.hide()
        self.figure_viewer.clear(redraw=False)
        self.figure_viewer.hide()
        self.figure_viewer.tools.hide()
        self.result_summary.setMaximumHeight(220 if self.module_id == "s19_export" else 140)
        messages = list(getattr(result, "messages", []) or [])
        warnings = list(getattr(result, "warnings", []) or [])
        errors = list(getattr(result, "errors", []) or [])
        artifacts = dict(getattr(result, "artifacts", {}) or {})
        metrics = dict(getattr(result, "metrics", {}) or {})
        seconds = metrics.get("execution_seconds")
        self.time_label.setVisible(isinstance(seconds, (float, int)))
        if isinstance(seconds, (float, int)):
            self.time_label.setText(t("Time: {seconds:.2f} s").format(seconds=seconds))
        sizes = [artifacts.get(k) for k in ("input_shape", "output_shape")]
        dimensions = [" × ".join(f"{n:,}" for n in pair) for pair in sizes
                      if isinstance(pair, list) and len(pair) == 2 and all(isinstance(n, int) for n in pair)]
        self.time_label.setToolTip((t("Cells × genes") + ": " + " → ".join(dimensions)) if dimensions else "")
        status = getattr(result, "status", "") or ("failed" if errors else "warning" if warnings else "success")

        title = {
            "success": t("Complete"),
            "warning": t("Completed with warnings"),
            "failed": t("Failed"),
            "skipped": t("Skipped"),
        }.get(status, t("Complete"))
        self.status_label.setText(title)

        if self.module_id == "s19_export":
            if artifacts.get("archive") and not errors:
                messages = [t("Results archive created."), t("Expression matrices are not included; keep the original project and source files.")]
                if artifacts.get("methods_en") and artifacts.get("methods_zh"):
                    messages.insert(1, t("Methods drafts: Methods.en.md and Methods.zh-CN.md"))
            if "archive_files" in metrics:
                messages.append(t("Step outputs: {outputs} · ZIP files including metadata: {files}").format(
                    outputs=metrics.pop("result_files", 0), files=metrics["archive_files"]))
            archive_bytes = metrics.get("archive_bytes")
            metrics = {t("Result Files"): metrics["result_files"]} if "result_files" in metrics else {}
            if archive_bytes is not None:
                metrics[t("Archive Size (MiB)")] = round(archive_bytes / 1024**2, 2)

        lines: list[str] = []
        info = {**artifacts, **metrics}
        notices = []
        for message in messages:
            target = notices if _compatibility_notice(self.module_id, message) else lines
            target.append(_summary_message(self.module_id, message, info))
        if self.module_id != "s10_annotation":
            lines.extend(_analysis_notes(self.module_id, info))
        elif info.get("transfer_version") == "immune-transfer-v1" and "transfer_changed" in info:
            lines.insert(1, t("Atlas review: {changed:,} updated. Scores refer to the original models.").format(
                changed=info["transfer_changed"]))
            if info.get("axis_version") == "myeloid-axis-v1" and info.get("axis_scored"):
                lines.insert(2, t("Myeloid axis: {n:,} scored, {changed:,} revised, {kept:,} disagreements at this step.").format(
                    n=info["axis_scored"], changed=info["axis_revised"], kept=info["axis_disagreed"]))
            if "reliability" in info:
                from scatelier.engine.shared.annotation_advice import merge_annotation, verify
                info = merge_annotation({"artifacts": artifacts, "metrics": metrics})
                if verify(info):
                    audit = info["reliability"]
                    if screen := audit.get("lineage"):
                        limited = sum(info["composition"].values()) - screen["supported"]
                        pending = screen["review"] + screen["sparse"]
                        if screen["granulocytes"] or screen["withheld"] or limited or pending:
                            lines.insert(1, t("Lineage: {g:,} granulocyte updates, {w:,} labels withheld, {r:,} to review, {n:,} with limited panels.").format(
                                g=screen["granulocytes"], w=screen["withheld"], r=pending, n=limited))
                    if fit := audit.get("embedding"):
                        from scatelier.engine.shared.embedding_atlas import limited_labels
                        for name, matched, size in limited_labels(fit, info["composition"]):
                            lines.insert(1, t("Low atlas coverage: {label} {n:,}/{total:,}.").format(
                                label=t(name), n=matched, total=size))
                        lines.insert(1, t("SCimilarity: {n:,} matched, {other:,} not used. {k:,} revised, {r:,} provisional.").format(
                            n=fit["matched"], other=sum(fit[key] for key in ("panel", "shallow", "distant", "ambiguous")),
                            k=fit["switch"], r=fit["provisional"]))
                    flagged = sum(audit[k] for k in ("gate", "shift", "low"))
                    samples = audit.get("sample_review", {})
                    if samples.get("mixed") or samples.get("gaps"):
                        lines.insert(1, t("Sample review: {mixed} possible mixtures, {gaps} support gaps.").format(
                            mixed=samples["mixed"], gaps=samples["gaps"]))
                    if audit["scope"]:
                        lines.insert(1, t("Check the immune subset: {n:,} not scored.").format(
                            n=audit["scope"]))
                    if flagged:
                        lines.insert(1, t("Review {n:,}/{total:,} myeloid labels in the cell table.").format(
                            n=flagged, total=audit["assessed"]))
        elif "rare_adjusted" in info:
            lines.insert(1, t("Marker review: {changed:,} reassigned, {conflicts:,} conflicts kept. Scores refer to original predictions.").format(
                changed=info["rare_adjusted"], conflicts=info["rare_conflicts"]))
            if info.get("immune_tissue") in ("blood", "lung", "gut", "cross_tissue"):
                lines.insert(1, t("{tissue}: {count:,} DC2 calls, {updates:,} tissue refinements.").format(
                    tissue=t(info["immune_tissue"]), count=info["dc2_calls"], updates=info["tissue_updates"]))
                if info.get("sorted_skipped"):
                    lines.insert(2, t("Insufficient markers for sorted reference."))
                if info.get("state_version"):
                    states = info.get("state_counts", {})
                    check = sum(states.get(key, 0) for key in ("uncertain", "discordant", "insufficient"))
                    lines.append(t("Blood reference: {n:,} DC2 added, {k:,} need review.").format(
                        n=info["state_updates"], k=check))
                if info.get("bridge_updates"):
                    lines.append(t("DC2 added: {n:,} by consensus, {k:,} by atlas, {m:,} by cross-tissue review.").format(
                        n=info.get("dc2_consensus_updates", 0), k=info.get("atlas_updates", 0), m=info["bridge_updates"]))
                elif info.get("atlas_updates"):
                    lines.append(t("DC2 added: {n:,} by consensus, {k:,} by atlas.").format(
                        n=info.get("dc2_consensus_updates", 0), k=info["atlas_updates"]))
                elif info.get("dc2_consensus_updates"):
                    lines.append(t("DC2 added by consensus: {n:,}.").format(n=info["dc2_consensus_updates"]))
                if info.get("sorted_updates") or info.get("sorted_conflicts"):
                    lines.insert(2, t("Sorted reference: {n:,} revised · {k:,} conflicts kept.").format(
                        n=info["sorted_updates"], k=info["sorted_conflicts"]))
                if info.get("dc2_overlap"):
                    lines.insert(2, t("Review {n:,} DC2 calls with macrophage markers.").format(n=info["dc2_overlap"]))
                audit = info.get("dc2_audit_counts")
                if audit and not info.get("dc2_audit_missing") and any(audit.values()):
                    lines.insert(2, t("DC2 review: {a:,} supported, {b:,} unclear, {c:,} conflicts, {d:,} candidates.").format(
                        a=audit["supported"], b=audit["ambiguous"] + audit["insufficient"],
                        c=audit["conflict"], d=audit["candidate"]))
        if self.module_id == "s03_doublets" and artifacts.get("qc_excluded"):
            lines.append(t("{count:,} untested cells were flagged by QC. Apply exclusions in Filter Cells.").format(
                count=artifacts["qc_excluded"]))
        if self.module_id == "s19_export" and artifacts.get("upstream_notes"):
            from scatelier.engine.registry import get_module
            statuses = artifacts.get("upstream_statuses", {})
            notes = []
            for key, value in statuses.items():
                module = get_module(key)
                label = {"warning": "Completed with warnings", "skipped": "Skipped", "failed": "Failed"}.get(value, value)
                notes.append(f"{t(module.name) if module else key}: {t(label)}")
            if not notes:
                for item in artifacts["upstream_notes"]:
                    notes.append(": ".join(_saved_text(x) for x in item.split(": ")))
            lines.append(t("Earlier analyses to review:") + " " + "; ".join(notes))
        render = _program_text if self.module_id == "s11_modules" else _saved_text
        for warning in warnings:
            if (self.module_id == "s10_annotation" and info.get("rare_disabled")
                    and warning.startswith(("Missing markers; review skipped for:", "缺少标记，未执行以下复核："))):
                warning = t("Missing markers; review skipped for: {rules}.").format(rules=info["rare_disabled"])
            if (self.module_id == "s10_annotation" and "rare_adjusted" in info
                    and re.fullmatch(r"\d+ (?:cells remain Unknown after marker review\.|个细胞复核后仍为 Unknown。)", warning)):
                warning = t("{n} cells remain Unknown after marker review.").format(n=info["unassigned_cells"])
            if (self.module_id == "s10_annotation" and info.get("b_lineage_cells")
                    and re.match(r"^[\d,]+ (cells were labeled B-cell lineage|个细胞只标注到 B 细胞谱系)", warning)):
                warning = t("{n:,} cells were labeled B-cell lineage, not B cells. Check subtypes and tissue-specific markers before combining labels.").format(
                    n=info["b_lineage_cells"])
            if (self.module_id == "s10_annotation" and "unassigned_cells" in info
                    and re.fullmatch(r"\d+ (?:cells lacked sufficient model support and remain Unknown\.|个细胞的模型支持不足，保留为 Unknown。)", warning)):
                warning = t("{n} cells lacked sufficient model support and remain Unknown.").format(n=info["unassigned_cells"])
            if (self.module_id == "s10_annotation" and info.get("sklearn_training")
                    and warning.startswith(("Model trained with scikit-learn ", "模型训练所用 scikit-learn "))):
                warning = t("Model trained with scikit-learn {trained}; runtime {runtime}. Review predictions.").format(
                    trained=info["sklearn_training"], runtime=info.get("sklearn_runtime", "?"))
            lines.append(f"{t('Warning')}: {render(warning)}")
        if self.module_id == "s10_annotation":
            lines.extend(_analysis_notes(self.module_id, info))
        lines.extend(notices)
        lines.extend([f"{t('Error')}: {t(e)}" for e in errors])

        for key, value in artifacts.items():
            if self.module_id == "s19_export":
                break
            if key in metrics:
                continue
            if isinstance(value, (str, int, float, bool)):
                metrics[key] = value

        figure_paths = self._figure_paths(artifacts)
        if figure_paths:
            if self._preview_first_figure(figure_paths):
                self._has_figure = True
                height = {"s02_qc": 180, "s03_doublets": 128, "s10_annotation": 180, "s11_modules": 108}.get(self.module_id, 72)
                self.result_summary.setMaximumHeight(height)
                self.figure_viewer.setMinimumHeight(220)
                self.figure_viewer.tools.show()
                self.figure_viewer.show()
                if self.module_id not in {"s17_cellchat", "s18_knk"}:
                    for path in dict.fromkeys(figure_paths):
                        if Path(path).is_file() and path.lower().endswith((".pdf", ".png", ".jpg", ".jpeg")):
                            label = _figure_label(path)
                            if self.module_id == "s02_qc":
                                label += f" ({Path(path).suffix[1:].upper()})"
                            self.figure_choice.addItem(label, path)
                            self.figure_choice.setItemData(self.figure_choice.count() - 1, label, Qt.ToolTipRole)
                    self._sync_choice()
                    self.figure_choice.setVisible(self.figure_choice.count() > 1)

        metrics = {key: value for key, value in metrics.items()
                   if key not in {"analysis_run_id", "run_output_dir", "execution_seconds", "data_save_seconds"}}
        metrics = {key: value for key, value in metrics.items()
                   if isinstance(value, (int, float, bool)) or (isinstance(value, str) and len(value) < 96 and "/" not in value)}
        summarized = {"s02_qc", "s03_doublets", "s04_filter", "s05_normalize", "s06_cell_cycle",
                      "s07_batch", "s08_clustering", "s09_markers", "s10_annotation", "s11_modules", "s15_genepanel"}
        if metrics and (self.module_id not in summarized or not messages):
            lines.append(f"{t('Metrics')}:")
            lines.extend([f"- {key}: {value}" for key, value in metrics.items()])

        self.result_summary.setPlainText("\n".join(lines) if lines else t("Step completed."))
        self.result_summary.verticalScrollBar().setValue(0)
        archive = artifacts.get("archive")
        if self.module_id == "s19_export" and archive and Path(str(archive)).is_file():
            self._export_folder = Path(archive).resolve().parent
            url = QUrl.fromLocalFile(str(self._export_folder)).toString()
            save = (f' · <a href="scatelier:save-copy">{escape(t("Save a copy"))}</a>'
                    if Path(archive).name == "analysis_bundle.zip" and not Path(archive).is_symlink() else "")
            self.result_summary.append(f'<p><a href="{escape(url, quote=True)}">{escape(t("Open Export Folder"))}</a>'
                                       f'{save}<br>{escape(str(Path(archive).resolve()))}</p>')
            self.result_summary.verticalScrollBar().setValue(0)
        self._summary_height = self.result_summary.maximumHeight()
        self.result_summary.show()
        if self.table is not None:
            if status not in {"success", "warning"}:
                self.table.clear()
            elif self.table.load(self.module_id, artifacts, self._project_output_dir()):
                self._summary_height = {"s10_annotation": 160, "s02_qc": 180, "s03_doublets": 128}.get(self.module_id, 100)
            self.table_toggle.setChecked(self.module_id not in {"s02_qc", "s03_doublets"})
            self._toggle_help(False)

    def clear_results(self):
        self.time_label.hide()
        if self.table is not None:
            self.table.clear()
            self.table_toggle.hide()
            self.save_table.hide()
        self.figure_choice.clear()
        self.figure_choice.hide()
        self._has_figure = False
        self.intro.setVisible(not self.help_toggle.isChecked())
        self._export_folder = None
        self.figure_viewer.clear(redraw=False)
        self.figure_viewer.hide()
        self.figure_viewer.tools.hide()
        self.result_summary.setMaximumHeight(140)
        self.result_summary.clear()
        self.result_summary.hide()
        self.status_label.hide()

    def _open_export_folder(self, url):
        if self._export_folder is not None and url == QUrl("scatelier:save-copy"):
            from PySide6.QtWidgets import QFileDialog, QMessageBox
            archive = self._export_folder / "analysis_bundle.zip"
            target, _ = QFileDialog.getSaveFileName(self, t("Save a copy"), archive.name, "ZIP (*.zip)",
                                                     options=QFileDialog.DontConfirmOverwrite)
            if target and (not archive.is_file() or archive.resolve() != archive or not QFile.copy(str(archive), target)):
                QMessageBox.warning(self, t("Save a copy"), t("Cannot save the archive. Choose a new file name and check permissions."))
            return
        if (self._export_folder is not None and url.isLocalFile()
                and Path(url.toLocalFile()).resolve() == self._export_folder and self._export_folder.is_dir()):
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self._export_folder)))

    def _figure_paths(self, artifacts: dict[str, Any]) -> list[str]:
        figures = artifacts.get("figures", []) or []
        if isinstance(figures, (str, os.PathLike)):
            figures = [figures]
        out_dir = artifacts.get("qc_dir") or artifacts.get("batch_dir") or artifacts.get("output_dir") or ""
        project_output = self._project_output_dir()
        paths = []
        for fig_name in figures:
            fig_str = str(fig_name)
            if os.path.isabs(fig_str):
                paths.append(fig_str)
                continue
            candidates = []
            if out_dir:
                candidates.append(Path(str(out_dir)) / fig_str)
            if project_output:
                candidates.append(project_output / fig_str)
                module_dir = self._module_output_dir(project_output)
                if module_dir:
                    candidates.append(module_dir / fig_str)
            resolved = next((candidate for candidate in candidates if candidate.exists()), None)
            paths.append(str(resolved or (candidates[0] if candidates else Path(fig_str))))
        return paths

    def _project_output_dir(self) -> Path | None:
        context = getattr(self.window(), "context", None)
        output_dir = getattr(context, "output_dir", "") if context is not None else ""
        return Path(output_dir) if output_dir else None

    def _module_output_dir(self, output_dir: Path) -> Path | None:
        folder = MODULE_OUTPUT_DIRS.get(self.module_id)
        return output_dir / folder if folder else None

    def _sync_choice(self):
        path = self.figure_viewer._source_path
        self.figure_choice.setCurrentIndex(self.figure_choice.findData(str(path)))
        self.figure_choice.setToolTip((self.figure_choice.currentText() + "\n" + path.name) if path else t("Result figure"))

    def _choose_figure(self, index):
        if self._preview_first_figure([self.figure_choice.itemData(index)]):
            self.status_label.hide()
        else:
            self.status_label.setText(t("Selected figure is unavailable."))
            self.status_label.show()
        self._sync_choice()

    def _preview_first_figure(self, paths: list[str]) -> bool:
        for path in paths:
            if not os.path.exists(path):
                continue
            try:
                if path.lower().endswith((".png", ".jpg", ".jpeg")):
                    image = imread(path)
                elif path.lower().endswith(".pdf"):
                    image = self._render_pdf_first_page(path)
                else:
                    continue
                fig = Figure(figsize=(8, 6))
                ax = fig.add_axes((0, 0, 1, 1))
                ax.imshow(image)
                ax.axis("off")
                self.figure_viewer.set_figure(fig)
                self.figure_viewer.set_source_path(path)
                return True
            except Exception:
                continue
        return False

    def _render_pdf_first_page(self, path: str) -> np.ndarray:
        from PySide6.QtPdf import QPdfDocument

        document = QPdfDocument()
        document.load(path)
        if document.pageCount() < 1:
            raise ValueError(f"PDF has no pages: {path}")
        points = document.pagePointSize(0)
        width = 1200
        height = max(1, int(width * points.height() / max(points.width(), 1)))
        rendered = document.render(0, QSize(width, height)).convertToFormat(QImage.Format_RGBA8888)
        rows = np.frombuffer(rendered.bits(), dtype=np.uint8, count=rendered.sizeInBytes())
        rows = rows.reshape(rendered.height(), rendered.bytesPerLine() // 4, 4)
        return rows[:, :rendered.width(), :].copy()
