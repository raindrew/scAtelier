"""LLM Chat Panel — PySide6 widget for the scAtelier AI Assistant.

Provides a collapsible chat panel with:
  - Conversation display (user messages left, assistant right)
  - Text input with Enter-to-send
  - Local interpretation of the selected analysis
  - Typing indicator during LLM response
"""

from __future__ import annotations

from html import escape

from PySide6.QtCore import Qt, Signal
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
    explain_requested = Signal()
    visibility_changed = Signal(bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._typing = False
        self._last_insight = ""
        self._setup_ui()

    def _setup_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 14, 14, 14)

        # === Header ===
        header = QHBoxLayout()
        title = QLabel(t("AI Assistant") + "\n" + t("Experimental"))
        title.setStyleSheet("font-weight: 600; font-size: 14px; color: #1d1d1f;")
        header.addWidget(title)
        title.setToolTip(t("Check model suggestions against the local results."))
        header.addStretch()
        self._explain_btn = QToolButton()
        self._explain_btn.setIcon(icon("ScanSearch", "#0469c9"))
        self._explain_btn.setText(t("Explain result"))
        self._explain_btn.setAccessibleName(t("Explain result"))
        self._explain_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._explain_btn.setToolTip(t("Interpret this page locally without sending data."))
        self._explain_btn.clicked.connect(self.explain_requested.emit)
        header.addWidget(self._explain_btn)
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
        self._input.setToolTip(t("Local evidence uses the interface language."))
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
        self._last_insight = ""
        self._chat_display.clear()
        self._explain_btn.setEnabled(True)
        self._input.clear()
        self._typing = False
        self._input.setEnabled(True)
        self._send_btn.setEnabled(True)

    def showEvent(self, event):
        super().showEvent(event)
        self.visibility_changed.emit(True)

    def preview_insight(self, text):
        if not self._typing and text and text != self._last_insight:
            self._last_insight = text
            self._append_message("local", text)

    def hideEvent(self, event):
        super().hideEvent(event)
        self.visibility_changed.emit(False)

    def _send_message(self):
        from scatelier.engine.assistant_harness import ProviderError, looks_like_credential

        if self._typing:
            return
        text = self._input.text().strip()
        if not text:
            return
        self._input.clear()
        if looks_like_credential(text):
            self.show_error(str(ProviderError("credential")))
            return
        self._append_message("user", text)
        self._show_typing()
        self.message_sent.emit(text)

    def _show_typing(self):
        self._typing = True
        self._input.setEnabled(False)
        self._send_btn.setEnabled(False)
        self._append_message("assistant", t("Thinking..."))
        self._explain_btn.setEnabled(False)

    def show_response(self, text: str, *, local=False, provider=""):
        """Display the LLM's response and hide typing indicator."""
        # Remove typing placeholder
        cursor = self._chat_display.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.select(QTextCursor.BlockUnderCursor)
        if self._typing and t("Thinking...") in cursor.selectedText():
            cursor.removeSelectedText()
        self._append_message("local" if local else "assistant", text, provider=provider)
        self._explain_btn.setEnabled(True)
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
        self._explain_btn.setEnabled(True)
        self._typing = False
        self._input.setEnabled(True)
        self._send_btn.setEnabled(True)

    def _append_message(self, role: str, text: str, *, provider=""):
        """Append a formatted message to the chat display."""
        ts = datetime.now().strftime("%H:%M")

        if role == "user":
            color = "#005dbb"
            prefix = t("You")
        elif role == "local":
            color = "#005dbb"
            prefix = t("Local interpretation")
        else:
            color = "#147342"
            prefix = {"deepseek": "DeepSeek", "openai": "OpenAI", "anthropic": "Anthropic",
                      "moonshot": "Kimi", "qwen": "Qwen", "zhipu": "GLM", "ollama": "Ollama"}.get(provider, "AI")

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

    def update_context_display(self, name: str, status: str):
        """Keep the current attempt separate from any reply in progress."""
        label = {"skipped": "Skipped", "warning": "Completed with warnings"}.get(status, "Complete")
        self._append_message("assistant", f"{name}: {t(label)}")
