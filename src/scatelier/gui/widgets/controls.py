"""Small Qt controls used across the scAtelier GUI."""

from __future__ import annotations

from PySide6.QtCore import QRect
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QSpinBox, QTabBar, QSlider


from scatelier.gui.widgets.chrome import icon


class NoWheelSlider(QSlider):
    def wheelEvent(self, event):
        event.ignore()


class NoWheelComboBox(QComboBox):
    """Combo box that changes only by explicit click/keyboard selection."""

    def wheelEvent(self, event):  # noqa: N802 - Qt override
        event.ignore()

    def paintEvent(self, event):  # noqa: N802 - Qt override
        super().paintEvent(event)
        painter = QPainter(self)
        icon("ChevronDown").paint(
            painter, QRect(self.width() - 24, (self.height() - 12) // 2, 12, 12))


class NoWheelTabBar(QTabBar):
    """Mode tabs require explicit selection, never a stray wheel gesture."""

    def wheelEvent(self, event):  # noqa: N802 - Qt override
        event.ignore()


class NoWheelSpinBox(QSpinBox):
    """Spin box that ignores mouse-wheel changes to avoid accidental edits."""

    def wheelEvent(self, event):  # noqa: N802 - Qt override
        event.ignore()


class NoWheelDoubleSpinBox(QDoubleSpinBox):
    """Double spin box that ignores mouse-wheel changes to avoid accidental edits."""

    def wheelEvent(self, event):  # noqa: N802 - Qt override
        event.ignore()

    def textFromValue(self, value):  # noqa: N802 - Qt override
        text = super().textFromValue(value)
        decimal = self.locale().decimalPoint()
        return text.rstrip("0").rstrip(decimal) if decimal in text else text
