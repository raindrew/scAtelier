"""LLM Chat Panel — PySide6 widget for the scAtelier AI Assistant.

Provides a collapsible chat panel with:
  - Conversation display (user messages left, assistant right)
  - Text input with Enter-to-send
  - Quick-skill buttons (literature, report, explain, suggest)
  - Typing indicator during LLM response
  - Conversation export
"""

from __future__ import annotations

from html import escape

from PySide6.QtCore import Signal, QTimer
from PySide6.QtWidgets import (
    QVBoxLayout, QHBoxLayout, QTextEdit, QLineEdit,
    QPushButton, QLabel, QToolButton,
)
from PySide6.QtGui import QTextCursor
from datetime import datetime

from scatelier.engine.shared.i18n import t
from scatelier.gui.appearance import GlassSurface
from scatelier.gui.widgets.chrome import icon


class LLMPanel(GlassSurface):
    """Collapsible LLM chat assistant panel."""

    message_sent = Signal(str)   # user message
    visibility_changed = Signal(bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._typing = False
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 14, 14, 14)

        # === Header ===
        header = QHBoxLayout()
        title = QLabel(t("AI Assistant"))
        title.setStyleSheet("font-weight: 600; font-size: 14px; color: #1d1d1f;")
        header.addWidget(title)
        header.addStretch()
        self._close_btn = QToolButton()
        self._close_btn.setIcon(icon("X"))
        self._close_btn.setToolTip(t("Close Assistant"))
        self._close_btn.setAccessibleName(t("Close Assistant"))
        self._close_btn.setFixedSize(30, 30)
        self._close_btn.clicked.connect(self.hide)
        header.addWidget(self._close_btn)
        layout.addLayout(header)

        # === Chat display ===
        self._chat_display = QTextEdit()
        self._chat_display.setReadOnly(True)
        self._chat_display.setStyleSheet("""
            QTextEdit {
                background: #ffffff;
                color: #1d1d1f;
                border: 1px solid #d2d2d7;
                border-radius: 8px;
                padding: 8px;
                font-size: 13px;
                line-height: 1.5;
            }
        """)
        layout.addWidget(self._chat_display, stretch=1)

        # === Input area ===
        input_layout = QHBoxLayout()
        self._input = QLineEdit()
        self._input.setPlaceholderText(t("Ask a question..."))
        self._input.returnPressed.connect(self._send_message)
        input_layout.addWidget(self._input, stretch=1)

        send_btn = QPushButton(t("Send"))
        self._send_btn = send_btn
        self._send_btn.clicked.connect(self._send_message)
        self._send_btn.setObjectName("run_button")
        self._send_btn.setFixedWidth(84)
        input_layout.addWidget(self._send_btn)

        layout.addLayout(input_layout)

        welcome = t("llm.welcome") if t("llm.welcome") != "llm.welcome" else (
            "AI Assistant ready.\n\n"
            "I can explain single-cell concepts offline, inspect the current project state, "
            "suggest next steps, and turn natural-language requests into confirmed scAtelier plans. "
            "Online model calls need a provider/API key on Home → Settings."
        )
        self._append_message("assistant", welcome)

    def clear_conversation(self):
        self._chat_display.clear()
        self._input.clear()
        self._typing = False
        self._input.setEnabled(True)
        self._send_btn.setEnabled(True)

    def showEvent(self, event):
        super().showEvent(event)
        self.visibility_changed.emit(True)

    def hideEvent(self, event):
        super().hideEvent(event)
        self.visibility_changed.emit(False)

    def _send_message(self):
        if self._typing:
            return
        text = self._input.text().strip()
        if not text:
            return
        self._input.clear()
        self._append_message("user", text)
        self._show_typing()
        self.message_sent.emit(text)

    def _show_typing(self):
        self._typing = True
        self._input.setEnabled(False)
        self._send_btn.setEnabled(False)
        self._append_message("assistant", t("Thinking..."))
        # Placeholder — actual typing indicator would use a timer
        QTimer.singleShot(10, lambda: None)

    def show_response(self, text: str):
        """Display the LLM's response and hide typing indicator."""
        # Remove typing placeholder
        cursor = self._chat_display.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.select(QTextCursor.BlockUnderCursor)
        if self._typing and t("Thinking...") in cursor.selectedText():
            cursor.removeSelectedText()
        self._append_message("assistant", text)
        self._typing = False
        self._input.setEnabled(True)
        self._send_btn.setEnabled(True)
        self._input.setFocus()

    def show_error(self, error: str):
        cursor = self._chat_display.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.select(QTextCursor.BlockUnderCursor)
        if self._typing and t("Thinking...") in cursor.selectedText():
            cursor.removeSelectedText()
        self._append_message("assistant", f"{t('Error')}: {error}")
        self._typing = False
        self._input.setEnabled(True)
        self._send_btn.setEnabled(True)

    def _append_message(self, role: str, text: str):
        """Append a formatted message to the chat display."""
        ts = datetime.now().strftime("%H:%M")

        if role == "user":
            color = "#007aff"
            prefix = t("You")
        else:
            color = "#34c759"
            prefix = "AI"

        # HTML formatting
        text_html = escape(str(text)).replace("\n", "<br>")
        html = (
            f'<div style="margin: 6px 0;">'
            f'<span style="color: {color}; font-weight: bold;">{prefix}</span>'
            f'<span style="color: #585b70; font-size: 10px;"> [{ts}]</span><br>'
            f'<span style="color: #1d1d1f;">{text_html}</span>'
            f'</div>'
        )
        self._chat_display.append(html)

        # Scroll to bottom
        scrollbar = self._chat_display.verticalScrollBar()
        scrollbar.setValue(scrollbar.maximum())

    def update_context_display(self, completed_steps: list[str], cell_types: list[str]):
        """Update context info displayed to the user (not sent to LLM)."""
        if completed_steps:
            steps_str = " → ".join(completed_steps[-5:])
            self._append_message(
                "assistant",
                f"{t('Complete')}: {steps_str}" +
                (f"\nCell types: {', '.join(cell_types[:8])}" if cell_types else "")
            )
