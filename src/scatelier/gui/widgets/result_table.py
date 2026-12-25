"""Read the active run's summary CSV in pages, without loading a second matrix."""

import csv
from itertools import islice
from pathlib import Path
import shutil

from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt
from PySide6.QtWidgets import QFileDialog, QHeaderView, QMessageBox, QTableView

from scatelier.engine.shared.i18n import t


class ResultModel(QAbstractTableModel):
    def __init__(self, path, fields, parent):
        super().__init__(parent)
        self.path = path
        self.rows = []
        self.file = path.open(encoding="utf-8-sig", newline="")
        self.reader = csv.DictReader(self.file)
        try:
            self.fields = [(key, title) for key, title in fields if key in (self.reader.fieldnames or [])]
            if not self.fields:
                raise ValueError("No recognized columns")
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
        if role == Qt.DisplayRole and key in {"logfoldchanges", "pvals_adj", "scores"}:
            try:
                return f"{float(value):.4g}"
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
    def __init__(self):
        super().__init__()
        self.setShowGrid(False)
        self.setSelectionBehavior(QTableView.SelectRows)
        self.setEditTriggers(QTableView.NoEditTriggers)
        self.verticalHeader().hide()
        self.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.horizontalHeader().setMinimumSectionSize(80)
        self.setMinimumHeight(190)
        self.setWordWrap(False)
        self.hide()

    def clear(self):
        self.hide()
        old = self.model()
        if old is not None:
            self.setModel(None)
            old.file.close()
            old.deleteLater()

    def load(self, module, artifacts, output):
        self.clear()
        if output is None:
            return False
        if module == "s09_markers":
            source = artifacts.get("marker_csv")
            filename = "all_markers.csv"
            fields = [("group", "Cluster"), ("names", "Gene"), ("logfoldchanges", "log2 FC"),
                      ("pvals_adj", "Adjusted P"), ("scores", "Score")]
        elif module == "s10_annotation":
            filename = "cell_type_summary.csv"
            source = next((p for p in (artifacts.get("tables") or []) if isinstance(p, str)
                           and Path(p).name == filename), None)
            fields = [("cell_type", "Cell Types"), ("n_cells", "Cells"), ("pct", "Share (%)")]
        else:
            return False
        if not isinstance(source, (str, Path)) or not source:
            return False
        try:
            path = Path(source).resolve(strict=True)
            if path.name != filename or not path.is_relative_to(output.resolve()) or not path.is_file():
                return False
            model = ResultModel(path, fields, self)
        except (OSError, ValueError, RuntimeError, UnicodeError, csv.Error):
            return False
        model.fetchMore(QModelIndex())
        if not model.rows:
            model.deleteLater()
            return False
        self.setModel(model)
        self.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.horizontalHeader().setMaximumSectionSize(270)
        return True

    def save_csv(self):
        if self.model() is None:
            return
        source = self.model().path
        target, _ = QFileDialog.getSaveFileName(self, t("Save table"), source.name, "CSV (*.csv)")
        if target:
            try:
                if source.resolve(strict=True) != source:
                    raise OSError(t("Cannot read the result table."))
                if Path(target).resolve() != source:
                    shutil.copyfile(source, target)
            except (OSError, RuntimeError) as exc:
                QMessageBox.warning(self, t("Save table"), str(exc))
