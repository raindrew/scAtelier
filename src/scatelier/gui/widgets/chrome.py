"""Desktop navigation and controls shared by the analysis views."""

from functools import lru_cache
import json
from pathlib import Path

from PySide6.QtCore import Qt, QSize, QRect
from PySide6.QtGui import QColor, QIcon, QPainter, QPixmap, QLinearGradient
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QStyledItemDelegate, QStyle, QToolButton

from scatelier.engine.shared.i18n import t


@lru_cache(maxsize=1)
def _shapes():
    return json.loads((Path(__file__).resolve().parents[2] / "resources/lucide.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=180)
def icon(name, color="#344e68"):
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="{color}" '
           f'stroke-width="1.85" stroke-linecap="round" stroke-linejoin="round">{_shapes()[name]}</svg>')
    image = QPixmap(48, 48)
    image.fill(Qt.transparent)
    painter = QPainter(image)
    QSvgRenderer(svg.encode()).render(painter)
    painter.end()
    return QIcon(image)


def tool(name, text, checked=None):
    button = QToolButton()
    button.setIcon(icon(name))
    button.setObjectName("tool")
    button.setToolTip(t(text))
    button.setAccessibleName(t(text))
    button.setFixedSize(34, 34)
    button.setIconSize(QSize(18, 18))
    if checked is not None:
        button.setCheckable(True)
        button.setChecked(checked)
    return button


class NavigationDelegate(QStyledItemDelegate):
    """Group captions share the first row's space, never a selectable fake step."""

    GLYPHS = {
        "home": "House", "setup": "FolderOpen", "s02_qc": "Gauge", "s03_doublets": "Combine",
        "s04_filter": "Funnel", "s05_normalize": "ChartColumn", "s06_cell_cycle": "CircleDashed",
        "s07_batch": "Layers3", "s08_clustering": "ChartScatter", "s09_markers": "ScanSearch",
        "s10_annotation": "Fingerprint", "s11_modules": "ListChecks", "s12_subcluster": "Split",
        "s13_deg": "GitCompareArrows", "s14_gsea": "Network", "s15_genepanel": "Dna",
        "s16_trajectory": "GitFork", "s17_cellchat": "Waypoints", "s18_knk": "Braces",
        "s19_export": "PackageOpen",
    }
    GROUPS = {"s02_qc": "Preprocessing", "s08_clustering": "Clustering & annotation",
              "s13_deg": "Further analysis"}
    STATES = {"success": ("Check", "#00745e"), "skipped": ("CircleMinus", "#516476"),
              "invalidated": ("RotateCcw", "#955000"),
              "warning": ("CircleAlert", "#955000"), "failed": ("CircleX", "#b32736")}

    def __init__(self, parent):
        super().__init__(parent)
        self.row_height = 30

    def sizeHint(self, option, index):
        return QSize(170, self.row_height + (23 if index.data(Qt.UserRole) in self.GROUPS else 0))

    def paint(self, painter, option, index):
        painter.save()
        painter.setRenderHint(QPainter.Antialiasing)
        key = index.data(Qt.UserRole)
        rect = QRect(option.rect)
        font = option.font
        if key in self.GROUPS:
            font.setPixelSize(11)
            font.setBold(True)
            painter.setFont(font)
            painter.setPen(QColor("#475f74"))
            painter.drawText(rect.adjusted(10, 3, 0, -self.row_height), Qt.AlignVCenter, t(self.GROUPS[key]))
            rect.adjust(0, 23, 0, 0)
        active = bool(option.state & QStyle.State_Selected)
        if active or option.state & QStyle.State_MouseOver:
            sheen = QLinearGradient(rect.topLeft(), rect.bottomLeft())
            sheen.setColorAt(0, QColor(255, 255, 255, 248 if active else 164))
            sheen.setColorAt(1, QColor(248, 253, 255, 185 if active else 95))
            painter.setPen(QColor(255, 255, 255, 230))
            painter.setBrush(sheen)
            radius = min(16, (rect.height() - 2) // 2)
            painter.drawRoundedRect(rect.adjusted(1, 1, -2, -1), radius, radius)
        color = "#065bb8" if active else "#21374b"
        font.setPixelSize(13)
        font.setBold(active)
        painter.setFont(font)
        painter.setPen(QColor(color))
        y = rect.center().y()
        icon(self.GLYPHS.get(key, "Layers3"), color).paint(painter, rect.left()+10, y-8, 16, 16)
        space = rect.adjusted(35, 0, -23, 0)
        painter.drawText(space, Qt.AlignVCenter, painter.fontMetrics().elidedText(index.data(), Qt.ElideRight, space.width()))
        state = self.STATES.get(index.data(Qt.UserRole + 1))
        if state:
            icon(*state).paint(painter, rect.right()-20, y-7, 14, 14)
        painter.restore()
