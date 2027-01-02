"""Scrollable log viewer widget."""

from PySide6.QtWidgets import QTextEdit
from PySide6.QtGui import QFontDatabase
from datetime import datetime
from html import escape


class LogViewer(QTextEdit):
    """Read-only scrollable log output."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setReadOnly(True)
        self.setMaximumHeight(200)
        self.setFont(QFontDatabase.systemFont(QFontDatabase.FixedFont))
        self.setStyleSheet("""
            QTextEdit {
                background: #fbfbfd;
                color: #1d1d1f;
                border: 1px solid #d2d2d7;
                border-radius: 8px;
                padding: 8px;
                font-size: 12px;
            }
        """)

    def append(self, message: str):
        """Append a timestamped message."""
        ts = datetime.now().strftime("%H:%M:%S")
        super().append(f"<span>[{ts}] {escape(message)}</span>".replace("\n", "<br>"))
        scrollbar = self.verticalScrollBar()
        scrollbar.setValue(scrollbar.maximum())
