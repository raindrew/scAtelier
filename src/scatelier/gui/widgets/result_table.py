"""Read the active run's summary CSV in pages, without loading a second matrix."""

import csv
from itertools import islice
import math
from pathlib import Path
import shutil

from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt, Signal
from PySide6.QtWidgets import QFileDialog, QHeaderView, QLabel, QMessageBox, QTableView, QVBoxLayout

from scatelier.engine.shared.i18n import t
from scatelier.gui.widgets.controls import NoWheelComboBox, NoWheelDoubleSpinBox


ANNOTATION_TABLES = {
    "cell_type_summary.csv": "Broad types",
    "cluster_annotation_labels.csv": "Cluster evidence",
    "lineage_review.csv": "Lineage review",
    "partition_review.csv": "Partition stability",
    "stable_composition.csv": "QC sensitivity",
    "stable_review.csv": "Excluded cells",
    "dc2_review.csv": "DC2 review",
    "rare_review.csv": "Rare cell review",
    "sample_review.csv": "Sample review",
    "subtype_summary.csv": "Reference subtypes",
    "celltypist_evidence.csv": "Individual cells",
    "atypical_pairs.csv": "Unusual pairs",
    "subtype_pairs.csv": "Subtype and broad type",
}


def _below(row, limit):
    try:
        score = float(row.get("celltypist_confidence") or "nan")
    except ValueError:
        return True
    return not math.isfinite(score) or score <= limit


class ResultModel(QAbstractTableModel):
    def __init__(self, path, fields, parent, limit=1.0):
        super().__init__(parent)
        self.path = path
        self.rows = []
        self.file = path.open(encoding="utf-8-sig", newline="")
        self.reader = csv.DictReader(self.file)
        try:
            self.fields = [(key, title) for key, title in fields if key in (self.reader.fieldnames or [])]
            if not self.fields:
                raise ValueError("No recognized columns")
            if limit < 1 and "celltypist_confidence" in self.reader.fieldnames:
                self.reader = (row for row in self.reader if _below(row, limit))
        except Exception:
            self.file.close()
            raise

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return len(self.fields)

    def headerData(self, section, orientation, role):
        if orientation == Qt.Horizontal and role == Qt.DisplayRole and 0 <= section < len(self.fields):
            return t(self.fields[section][1])
        return None

    def data(self, index, role):
        if not index.isValid():
            return None
        if role == Qt.TextAlignmentRole:
            return Qt.AlignCenter
        if role not in (Qt.DisplayRole, Qt.ToolTipRole):
            return None
        key = self.fields[index.column()][0]
        value = self.rows[index.row()].get(key) or ""
        if key in {"proposed_admission", "proposed_removal"}:
            return "✓" if value == "True" else ""
        if key == "reason" and value in {"boundary_retained", "boundary_doublet"}:
            return t("Retained after retest" if value == "boundary_retained" else "Additional high-risk candidate")
        if key == "review_status":
            return t({"supported": "Tag + RNA", "rna_only": "RNA only", "tag_conflict": "Doublet tag",
                      "discordant": "No consensus", "limited": "Insufficient evidence",
                      "not_scored": "Not scored", "pair_risk": "Pair score high"}.get(value, value))
        if key in {"hash_tag", "tag"}:
            return t({"unavailable": "Not available", "unassigned": "Not available", "negative": "Negative tag",
                      "singlet": "Singlet tag", "doublet": "Doublet tag"}.get(value, value))
        if key == "pair_max" and role == Qt.ToolTipRole:
            return t("Highest of three pair scores. Not a probability or a Scrublet call.")
        if key == "pass_low_pct" and value:
            if role == Qt.ToolTipRole:
                return t("Within-sample Wilson interval, not donor uncertainty.")
            try:
                upper = float(self.rows[index.row()]["pass_high_pct"])
                return f"{float(value):.1f}–{upper:.1f}"
            except (KeyError, TypeError, ValueError):
                return ""
        if key == "doublet_sim_pct" and role == Qt.ToolTipRole:
            return t("Rank among simulated doublet scores in this library, not doublet probability.")
        if key == "doublet_coex_pct" and role == Qt.ToolTipRole:
            return t("Unusual co-expression within this library. A high percentile alone never removes cells.")
        if key == "atlas_margin" and role == Qt.ToolTipRole:
            return t("DC2 rank similarity minus the closest alternative. Not a probability.")
        if key == "doublet_refit_min" and role == Qt.ToolTipRole:
            return t("Lowest pair score across three fits, not a probability.")
        if key == "doublet_mix_pct" and role == Qt.ToolTipRole:
            return t("Rank of improvement from fitting two profiles instead of one. Not a probability.")
        if key == "state_review":
            return t({"revised": "Revised", "discordant": "Conflict: kept", "supported": "Supported",
                      "uncertain": "Inconclusive", "insufficient": "Insufficient evidence"}.get(value, value))
        if key == "state_stability" and value:
            if role == Qt.ToolTipRole:
                return t("Agreement on DC2 vs other across eight gene omissions. Not accuracy.")
            try:
                return f"{float(value):.1%}"
            except ValueError:
                return value
        if key == "dc2_review":
            return t({"supported": "Reference supports DC2", "ambiguous": "Inconclusive",
                      "conflict": "Conflict: kept", "insufficient": "Insufficient evidence",
                      "candidate": "Possible missed DC2"}.get(value, value))
        if key in {"dc2_tail", "non_dc2_tail"} and value:
            if role == Qt.ToolTipRole:
                return t("Lower values mean less compatible. Not a probability of cell identity.")
            try:
                return f"{float(value):.3%}"
            except ValueError:
                return value
        if key == "graph_confidence":
            if role == Qt.ToolTipRole:
                return t("Support across graphs and cell markers, not a probability. Review low support first.")
            return t({"high": "High support", "moderate": "Moderate support", "low": "Low support"}.get(value, value))
        if key == "cell_proposal" and role == Qt.ToolTipRole:
            return t("RNA evidence from this cell alone. Blank means no proposal.")
        if key == "reference_family" and value and self.rows[index.row()].get("reference_conflict") == "True":
            return t("Disagrees: {label}").format(label=value)
        if key == "decision" and role == Qt.ToolTipRole:
            row = self.rows[index.row()]
            hits = [f"{name}: {row[name]}" for name in ("T Cells", "NK Cells", "Dendritic Cells",
                    "Monocytes", "Macrophages", "Leukocyte", "Myeloid", "Epithelial", "Red cell") if row.get(name)]
            if hits:
                return t("Detected markers") + "\n" + "\n".join(hits)
        if key == "decision":
            return t({"revised": "Revised", "conflict": "Conflict: kept", "supported": "Supported",
                      "consensus": "Consensus", "neighborhood": "Neighborhood support",
                      "cross_graph": "Graph consensus", "reference_graph": "Graph + reference",
                      "cell_first": "Cell markers",
                      "review": "Disagreement: kept", "kept": "Unchanged",
                      "limited_panel": "Insufficient panel", "isolated": "Isolated: kept",
                      "cluster_only": "Cluster only", "unchanged": "Not reviewed"}.get(value, value))
        if key == "names" and role == Qt.DisplayRole:
            return self.rows[index.row()].get("display_name") or value
        if key == "tier":
            if value == "candidate" and self.rows[index.row()].get("doublet_priority") == "True":
                return t("Review first")
            if value == "recovered" and self.rows[index.row()].get("doublet_mix_call") == "True":
                return t("Joint + mixture")
            if value == "recovered" and self.rows[index.row()].get("doublet_refit_call") == "True":
                return t("Joint + repeat fits")
            if value == "recovered" and self.rows[index.row()].get("doublet_coex_call") == "True":
                return t("Joint + co-expression")
            return t({"recovered": "Joint call", "candidate": "Review candidate", "watch": "Watch only"}.get(value, value))
        if key == "label_check":
            if value == "scope" and self.rows[index.row()].get("structural_signal") == "True":
                return t("Structural RNA")
            return t({"low": "Weak reference support", "shift": "Tissue-sensitive",
                      "gate": "Sorted contrast", "scope": "Check immune subset"}.get(value, value))
        if key == "mixed" and self.path.name == "sample_review.csv":
            reasons = []
            if value == "True":
                reasons.append(t("Mixed tissue?"))
            if self.rows[index.row()].get("gap") == "True":
                reasons.append(t("Support gap"))
            return " / ".join(reasons)
        if key in {"original_error", "candidate_error", "tested"} and role == Qt.ToolTipRole and "tag" not in self.rows[index.row()]:
            return t("Held-out donor comparisons only. Lower Brier error is better. Predictions unchanged.")
        if key == "structural_pct" and role == Qt.ToolTipRole:
            return t("Dominant epithelial, stromal or vascular RNA. Does not prove cell identity.")
        if key == "outside" and role == Qt.ToolTipRole:
            return t("Reference names outside Monocytes and Macrophages. Check synonyms before interpreting mismatches.")
        if key == "pooled_support" and role == Qt.ToolTipRole:
            return t("Combines broad and reference scores for matching labels only. Not accuracy in this tissue.")
        if key == "cohort_spread" and role == Qt.ToolTipRole:
            return t("Range across six fits, each omitting one cancer cohort. Not a confidence interval.")
        if key == "gate_contrast" and role == Qt.ToolTipRole:
            return t("Positive: closer to CD163+ CD206+ sorted synovial RNA. Not a protein measurement.")
        if key == "deep_fit":
            return t({"panel": "Limited panel", "shallow": "Low RNA coverage", "distant": "Outside atlas",
                      "ambiguous": "Unclear match", "matched": "Atlas match"}.get(value, value))
        if key == "deep_review":
            return t({"agree": "Agreement", "conflict": "Disagreement: kept", "switch": "Cross-tissue revision",
                      "provisional": "Provisional assignment"}.get(value, value))
        if key in {"deep_similarity", "deep_gap", "deep_other"} and role == Qt.ToolTipRole:
            return t("Cosine similarity or gap between classes, not accuracy.")
        if key == "axis_review":
            return t({"disagreed": "Disagreement: kept", "revised": "Revised", "consensus": "Cross-tissue revision",
                      "recovered": "Provisional assignment",
                      "supported": "Supported", "insufficient": "Insufficient evidence",
                      "uncertain": "Inconclusive", "dc_conflict": "DC conflict: kept"}.get(value, value))
        if key in {"endpoint_mean", "endpoint_min"} and role == Qt.ToolTipRole:
            return t("Four RNA scores for the proposed change, not accuracy. Compare with the original label.")
        if key == "axis_position" and role == Qt.ToolTipRole:
            return t("0: monocyte-like. 1: macrophage-like. RNA state, not a time course.")
        if key == "axis_support" and role == Qt.ToolTipRole:
            return t("Calibrated support for the reference proposal, not accuracy of the final label.")
        if key == "granulocyte_support" and role == Qt.ToolTipRole:
            return t("RNA support, not accuracy. Lower bound for missing features. Blank if coverage is too low.")
        if key == "panel_status":
            if role == Qt.ToolTipRole:
                return t("Features listed in this library, not evidence of expression in this cell.")
            return t({"supported": "Core panels covered", "granulocyte_gap": "Limited granulocyte panel",
                      "structural_gap": "Limited tissue panel", "both_gaps": "Both panels limited"}.get(value, value))
        if key == "lineage_signal":
            if role == Qt.ToolTipRole:
                if value == "sparse_myeloid":
                    return t("No distinguishing RNA detected. Check panel coverage and paired protein before interpreting this label.")
                if value == "granulocyte_review":
                    return t("Competing signals or incomplete evidence. Not a granulocyte assignment.")
            return t({"granulocyte_review": "Check granulocytes", "sparse_myeloid": "Sparse myeloid evidence",
                      "granulocyte_reference": "Low-RNA reference", "neuronal": "Neuronal RNA",
                      "glial": "Glial RNA", "contractile": "Contractile RNA", "erythroid": "Erythroid RNA",
                      "granulocyte": "Granulocyte evidence", "epithelium": "Epithelial RNA", "basal": "Basal RNA",
                      "vascular": "Vascular RNA", "matrix": "Matrix RNA", "mural": "Mural RNA",
                      "hepatic": "Hepatic RNA", "intestinal": "Intestinal RNA", "alveolar": "Alveolar RNA"}.get(value, value))
        if key == "transfer_reason":
            markers = self.rows[index.row()].get("transfer_markers")
            if role == Qt.ToolTipRole and markers:
                return markers.replace(";", ", ")
            return t({"outside_scope": "Outside immune scope", "weak_support": "Weak support",
                      "granulocyte": "Granulocyte evidence", "structural_evidence": "Structural RNA: withheld",
                      "scope_hold": "Structural RNA: kept unknown",
                      "resident_dominant": "Dominant resident signal", "resident": "Resident program",
                      "recruitment": "Monocyte support", "t_receptor": "T receptor RNA",
                      "dc_support": "DC support", "nk_support": "NK support", "retained": "Unchanged"
                      }.get(value, value))
        if key == "sorted_review":
            return t({"revised": "Revised", "discordant": "Conflict: kept", "supported": "Supported",
                      "insufficient_panel": "Insufficient panel"}.get(value, value))
        if key == "rare_rule" and value == "consensus:DC2":
            return t("Tissue agreement")
        if key == "rare_rule" and value == "atlas:DC2":
            return t("Atlas agreement")
        if key == "rare_rule" and value == "cross:DC2":
            return t("Cross-tissue support")
        if key == "rare_rule" and value == "state:DC2":
            return t("Blood state mapping")
        if key == "rare_rule" and value == "sorted:DC2":
            return t("Sorted reference")
        if key == "rare_rule" and value in ("granulocyte", "granulocyte_reference"):
            return t("Low-RNA reference" if value == "granulocyte_reference" else "Granulocyte evidence")
        if key == "rare_rule" and value == "monocyte":
            return t("DC / monocyte conflict")
        if key == "rare_rule" and value.startswith("tissue:"):
            return t("Tissue reference")
        if key == "rare_rule" and not value and self.rows[index.row()].get("resident_markers"):
            return t("Original call kept")
        if key in {"rare_markers", "resident_markers"}:
            return value.replace(";", ", ")
        if role == Qt.DisplayRole and key in {"logfoldchanges", "pvals_adj", "scores", "best_score", "margin", "pass_pct",
                                               "celltypist_confidence", "celltypist_subtype_score", "myeloid_score",
                                               "transfer_score", "transfer_gap", "axis_position", "axis_support",
                                               "granulocyte_support",
                                               "endpoint_mean", "endpoint_min", "deep_similarity", "deep_gap",
                                               "deep_other", "deep_fraction",
                                               "pooled_support", "cohort_spread", "gate_contrast",
                                               "sorted_margin", "atlas_margin", "state_margin", "doublet_coex_pct",
                                               "doublet_refit_min", "doublet_mix_pct", "mt_loss_pct",
                                               "library_mt_loss_pct", "peer_limit",
                                               "pair_max", "doublet_score", "doublet_cross_score", "doublet_sim_pct"}:
            try:
                number = float(value)
                rounded = f"{number:.4g}"
                if key == "pvals_adj" and number == 0:
                    return t("Underflow")
                support = key in {"myeloid_score", "transfer_score", "pooled_support", "granulocyte_support"}
                if (key.startswith(("celltypist_", "axis_")) or support) and number < 1 and rounded == "1":
                    return ">0.9999"
                return rounded
            except ValueError:
                pass
        return value

    def canFetchMore(self, parent):
        return not parent.isValid() and not self.file.closed

    def fetchMore(self, parent):
        if not self.canFetchMore(parent):
            return
        try:
            rows = list(islice(self.reader, 200))
        except (UnicodeError, OSError, csv.Error):
            self.file.close()
            QMessageBox.warning(self.parent(), t("Table"), t("Cannot read the result table."))
            return
        if len(rows) < 200:
            self.file.close()
        if rows:
            self.beginInsertRows(parent, len(self.rows), len(self.rows) + len(rows) - 1)
            self.rows.extend(rows)
            self.endInsertRows()


class ResultTable(QTableView):
    available = Signal(bool)

    def __init__(self):
        super().__init__()
        self.setShowGrid(False)
        self.setStyleSheet("QTableView::item { padding: 0 6px; }")
        self.setHorizontalScrollMode(QTableView.ScrollPerPixel)
        self.setSelectionBehavior(QTableView.SelectRows)
        self.setEditTriggers(QTableView.NoEditTriggers)
        self.verticalHeader().hide()
        self.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.horizontalHeader().setMinimumSectionSize(80)
        self.setMinimumHeight(190)
        self.setWordWrap(False)
        self.empty = QLabel()
        self.empty.setAlignment(Qt.AlignCenter)
        self.empty.hide()
        QVBoxLayout(self.viewport()).addWidget(self.empty)
        self.choice = NoWheelComboBox(self)
        self.choice.setAccessibleName(t("Annotation table"))
        self.choice.setMinimumWidth(108)
        self.choice.setMaximumWidth(172)
        self.choice.activated.connect(self._switch)
        self.limit = NoWheelDoubleSpinBox(self)
        self.limit.setRange(0, 1)
        self.limit.setSingleStep(.05)
        self.limit.setValue(1)
        self.limit.setPrefix(t("Score <= "))
        self.limit.setKeyboardTracking(False)
        self.limit.setToolTip(t("Maximum broad label score for review. Export includes all cells."))
        self.limit.valueChanged.connect(self._reload)
        self.choice.hide()
        self.limit.hide()
        self.sources = {}
        self.hide()

    def clear(self):
        self.hide()
        self.choice.hide()
        self.choice.clear()
        self.limit.hide()
        self.sources.clear()
        self.limit.setValue(1)
        self._close_model()

    def _close_model(self):
        self.available.emit(False)
        self.empty.hide()
        old = self.model()
        if old is not None:
            self.setModel(None)
            old.file.close()
            old.deleteLater()

    def load(self, module, artifacts, output):
        self.clear()
        if output is None:
            return False
        if module == "s02_qc":
            files = artifacts.get("tables") or []
            allowed = {"qc_reference_retention.csv": "QC by reference",
                       "qc_lineage_retention.csv": "QC by RNA signal"}
        elif module == "s03_doublets":
            files = artifacts.get("tables") or []
            allowed = {"doublet_candidates.csv": "Review candidates"}
        elif module == "s04_filter":
            files = artifacts.get("tables") or []
            allowed = {"cell_filter_decisions.csv": "Filter decisions", "doublet_tag_audit.csv": "HTO cross-check"}
        elif module == "s09_markers":
            files = [artifacts.get("marker_csv")]
            allowed = {"all_markers.csv": "Markers"}
        elif module == "s10_annotation":
            files = artifacts.get("tables") or []
            allowed = ANNOTATION_TABLES
            self._tissue_review = "immune_tissue" in artifacts
        else:
            return False
        for source in files:
            if not isinstance(source, (str, Path)) or Path(source).name not in allowed:
                continue
            try:
                path = Path(source).resolve(strict=True)
                if path.name == Path(source).name and path.is_relative_to(output.resolve()) and path.is_file():
                    self.sources[path.name] = path
            except (OSError, ValueError, RuntimeError):
                continue
        for name, title in allowed.items():
            if name in self.sources:
                self.choice.addItem(t(title), name)
        return self._reload()

    def show_controls(self, visible):
        self.choice.setVisible(visible and self.choice.count() > 1)
        self.limit.setVisible(visible and self.choice.currentData() == "celltypist_evidence.csv")

    def _switch(self, index):
        self.choice.setCurrentIndex(index)
        self.show_controls(not self.isHidden())
        self._reload()

    def _reload(self):
        filename = self.choice.currentData()
        if filename not in self.sources:
            return False
        path = self.sources[filename]
        detail = filename in {"celltypist_evidence.csv", "atypical_pairs.csv", "rare_review.csv", "dc2_review.csv"}
        if filename == "sample_review.csv":
            fields = [("sample", "Sample"), ("mixed", "Review priority"), ("cells", "Cells"),
                      ("structural_pct", "Structural (%)"), ("assessed", "Assessed"), ("withheld", "Not scored"),
                      ("comparable", "Comparable"), ("monocytes", "Ref. monocytes"),
                      ("macrophages", "Ref. macrophages"), ("outside", "Other labels"), ("support", "Support (%)"),
                      ("agreement", "Agreement (%)"),
                      ("tested", "Held out"), ("original_error", "Original Brier"), ("candidate_error", "Candidate Brier")]
        elif filename == "qc_lineage_retention.csv":
            fields = [("sample", "Sample"), ("rna_proxy", "RNA signal"), ("cells", "Cells"),
                      ("mt_loss_pct", "MT-only loss (%)"), ("library_mt_loss_pct", "Library loss (%)"),
                      ("adaptive_mt_only", "MT-only exclusions"), ("peer_limit", "Review limit (%)")]
        elif filename == "qc_reference_retention.csv":
            fields = [("sample", "Sample"), ("reference", "Reference group"), ("cells", "Cells"),
                      ("pass_pct", "Pass (%)"), ("pass_low_pct", "95% interval (%)"), ("fixed_failed", "Fixed exclusions"),
                      ("gene_floor_only", "Gene floor only"), ("adaptive_only", "Adaptive only"),
                      ("boundary_retained", "Borderline kept"),
                      ("low_rna_kept", "Low RNA kept"), ("mt_candidates", "MT candidates"),
                      ("mt_kept", "MT review kept"), ("above_mt_limit", "Above MT cap")]
        elif filename == "doublet_tag_audit.csv":
            fields = [("sample", "Sample"), ("tag", "Hash tag"), ("cells", "Cells"), ("tested", "Tested"),
                      ("untested", "Untested"), ("predicted", "RNA calls"), ("not_called", "Tested, no call"),
                      ("excluded_qc", "QC exclusions"), ("excluded_doublets", "Doublet exclusions"),
                      ("retained", "Retained"), ("retained_predicted", "Called, retained"),
                      ("retained_not_called", "No call, retained"), ("retained_priority", "Of these, priority"),
                      ("retained_untested", "Untested, retained")]
        elif filename == "cell_filter_decisions.csv":
            fields = [("cell_id", "Cell ID"), ("retained", "Retained"), ("reason", "Reason"),
                      ("doublet_status", "Doublet status"), ("boundary_score", "Retest score"),
                      ("boundary_limit", "Retest limit"), ("proposed_admission", "Proposed admission"),
                      ("proposed_removal", "Proposed removal")]
        elif filename == "doublet_candidates.csv":
            fields = [("cell_id", "Cell ID"), ("sample", "Sample"), ("tier", "Decision"), ("doublet_score", "Scrublet"),
                      ("doublet_cross_score", "Pair score"), ("doublet_sim_pct", "Sim. percentile"),
                      ("doublet_coex_pct", "Co-expr. percentile"), ("doublet_refit_min", "Min. pair score"),
                      ("doublet_mix_pct", "Mixture percentile")]
        elif filename == "dc2_review.csv":
            fields = [("dc2_review", "Independent check"), ("myeloid_label", "Myeloid detail"),
                      ("state_review", "Blood reference"), ("state_stability", "Stability"),
                      ("dc2_tail", "DC2 tail"), ("non_dc2_tail", "Other tail"),
                      ("cell_id", "Cell ID"), ("sorted_review", "Sorted reference"),
                      ("celltypist_subtype_prediction", "Original subtype"),
                      ("atlas_label", "Atlas match"), ("atlas_margin", "Atlas margin"),
                      ("state_match", "Closest state"), ("state_margin", "State margin")]
        elif filename == "rare_review.csv":
            after = ("myeloid_label", "Myeloid detail") if self._tissue_review else ("cell_type", "After")
            fields = [("celltypist_label", "Before"), ("transfer_before", "Before transfer"), after,
                      ("transfer_reason", "Atlas evidence"), ("transfer_prediction", "Atlas prediction"),
                      ("transfer_score", "Atlas score"), ("transfer_gap", "Score gap"),
                      ("resident_markers", "Macrophage markers"),
                      ("rare_rule", "Evidence"), ("sorted_review", "Sorted reference"),
                      ("rare_markers", "Detected markers"), ("cell_id", "Cell ID"),
                      ("dc2_votes", "DC2 votes (of 3)"), ("dc2_before_consensus", "Before consensus"),
                      ("myeloid_prediction", "Tissue prediction"), ("myeloid_score", "Tissue score"),
                      ("myeloid_initial", "Before comparison"), ("sorted_prediction", "Closest profile"),
                      ("sorted_margin", "DC2 margin"),
                      ("celltypist_prediction", "Raw prediction"), ("celltypist_confidence", "Original score"),
                      ("celltypist_runner_up", "Runner-up")]
        elif detail:
            fields = [("cell_id", "Cell ID"), ("cell_type", "Broad types"),
                      ("transfer_reason", "Atlas evidence"), ("transfer_before", "Before transfer"),
                      ("celltypist_confidence", "Score"), ("celltypist_subtype", "Reference subtypes"),
                      ("celltypist_subtype_score", "Subtype score"), ("celltypist_runner_up", "Runner-up")]
            if filename == "atypical_pairs.csv":
                fields.insert(2, ("usual_broad_label", "Usual for subtype"))
            if "rare_review.csv" in self.sources:
                fields = [(k, "Original score" if k == "celltypist_confidence" else title) for k, title in fields]
                fields.insert(2, ("celltypist_prediction", "Raw prediction"))
                fields.insert(-2, ("celltypist_subtype_prediction", "Original subtype"))
            fields.insert(2, ("myeloid_label", "Myeloid detail"))
        elif filename == "stable_composition.csv":
            fields = [("library", "Sample"), ("cell_type", "Cell Types"), ("primary", "Primary count"),
                      ("tag_supported", "Tag + RNA"), ("sensitivity_only", "What-if count")]
        elif filename == "stable_review.csv":
            fields = [("cell_id", "Cell ID"), ("library", "Sample"), ("review_status", "Evidence"),
                      ("suggestion", "RNA suggestion"), ("cluster", "Cluster"), ("votes", "Min votes / 15"),
                      ("hash_tag", "Hash tag"), ("pair_max", "Max pair score")]
        elif filename == "partition_review.csv":
            fields = [("cluster", "Cluster"), ("before", "Before"), ("after", "After"),
                      ("cell_proposal", "Cell RNA"),
                      ("graph_confidence", "Cell confidence"), ("graph_votes", "Graphs / 3"),
                      ("reference_family", "Reference support"),
                      ("decision", "Evidence"), ("votes", "Support / 5"), ("cell_id", "Cell ID"),
                      ("local_label", "RNA signal"), ("near_support", "Neighbors / 12"),
                      ("wide_support", "Neighbors / 30")]
        elif filename == "lineage_review.csv":
            fields = [("cluster", "Cluster"), ("initial", "Before"), ("final", "After"),
                      ("decision", "Evidence"), ("cell_id", "Cell ID")]
        elif filename == "cluster_annotation_labels.csv":
            fields = [("cluster", "Cluster"), ("annotation_label", "Before" if "lineage_review.csv" in self.sources else "Cell Types"),
                      ("reviewed_majority", "Majority"),
                      ("best_label", "Top candidate"), ("second_label", "Alternative"),
                      ("best_score", "Score"), ("margin", "Score gap")]
        elif filename == "subtype_pairs.csv":
            fields = [("subtype", "Reference subtypes"), ("broad", "Broad types"),
                      ("cells", "Cells"), ("pct", "Within subtype (%)")]
        elif filename == "all_markers.csv":
            fields = [("group", "Cluster"), ("names", "Gene"), ("logfoldchanges", "log2 FC"),
                      ("pvals_adj", "Adjusted P"), ("scores", "Score")]
        else:
            title = "Reference subtypes" if filename == "subtype_summary.csv" else "Cell Types"
            fields = [("cell_type", title), ("n_cells", "Cells"), ("pct", "Share (%)")]
        if detail:
            fields[4:4] = [("lineage_signal", "Lineage signal"), ("panel_status", "Marker coverage"),
                           ("granulocyte_support", "Granulocyte support"),
                           ("deep_fit", "Atlas fit"), ("deep_review", "SCimilarity review"),
                           ("deep_before", "Before SCimilarity"), ("deep_label", "Nearest class"),
                           ("deep_similarity", "Similarity"), ("deep_gap", "Class gap"),
                           ("deep_other", "Second donor"), ("deep_genes", "Detected in panel"),
                           ("deep_fraction", "RNA in panel"),
                           ("label_check", "Review priority"), ("pooled_support", "Pooled support"),
                           ("cohort_spread", "Tissue sensitivity"), ("gate_contrast", "Sorted RNA contrast"),
                           ("axis_review", "Axis review"), ("axis_before", "Before axis"),
                           ("axis_prediction", "Axis proposal"), ("axis_position", "Mono to macro"),
                           ("axis_support", "Reference support"), ("endpoint_mean", "Mean support"),
                           ("endpoint_min", "Lowest support")]
        self._close_model()
        self.empty.setText(t("Cannot read the result table."))
        self.empty.show()
        try:
            if path.resolve(strict=True) != path:
                return False
            model = ResultModel(path, fields, self, self.limit.value() if self.filtered_cells() else 1)
        except (OSError, ValueError, RuntimeError, UnicodeError, csv.Error):
            return False
        model.fetchMore(QModelIndex())
        if not model.rows and not detail:
            model.deleteLater()
            return False
        self.setModel(model)
        self.available.emit(True)
        self.empty.setText(t("No cells in this score range."))
        self.empty.setVisible(not model.rows)
        fit = detail or filename in {"sample_review.csv", "subtype_pairs.csv", "qc_reference_retention.csv", "doublet_candidates.csv",
                                     "cell_filter_decisions.csv", "doublet_tag_audit.csv", "stable_review.csv", "stable_composition.csv",
                                     "partition_review.csv", "qc_lineage_retention.csv"}
        self.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents if fit else QHeaderView.Stretch)
        if not detail:
            self.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.horizontalHeader().setMaximumSectionSize(330 if filename == "rare_review.csv" else 270)
        self.scrollToTop()
        return True

    def filtered_cells(self):
        return self.choice.currentData() == "celltypist_evidence.csv" and self.limit.value() < 1

    def save_csv(self):
        if self.model() is None:
            return
        source = self.model().path
        title = t("Export all cells, including those outside the filter") if self.filtered_cells() else t("Save table")
        target, _ = QFileDialog.getSaveFileName(self, title, source.name, "CSV (*.csv)")
        if target:
            try:
                if source.resolve(strict=True) != source:
                    raise OSError(t("Cannot read the result table."))
                if Path(target).resolve() != source:
                    shutil.copyfile(source, target)
            except (OSError, RuntimeError) as exc:
                QMessageBox.warning(self, t("Save table"), str(exc))
