"""A single stable action row and a restrained progress track."""

from PySide6.QtCore import Qt, Signal

from scatelier.engine.shared.i18n import t
from PySide6.QtWidgets import (
    QHBoxLayout, QVBoxLayout, QProgressBar,
    QPushButton, QLabel, QStackedLayout, QSizePolicy,
)
from scatelier.gui.appearance import GlassSurface
from scatelier.gui.widgets.chrome import icon


class ProgressPanel(GlassSurface):
    """Bottom panel with progress bar, run/stop buttons, and status."""

    run_clicked = Signal()
    stop_clicked = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._setup_ui()

    def _setup_ui(self):
        self._bar_style = ""
        layout = QVBoxLayout(self)
        layout.setContentsMargins(17, 7, 12, 7)
        layout.setSpacing(3)

        # Status text
        self._messages = QStackedLayout()
        self._status_label = QLabel(t("Ready"))
        self._notice = QLabel()
        for label in (self._status_label, self._notice):
            label.setTextFormat(Qt.PlainText)
            label.setStyleSheet("color: #555b65; font-size: 12px; background: transparent;")
            label.setWordWrap(True)
            label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
            label.setMaximumHeight(36)
            self._messages.addWidget(label)

        # Progress bar
        self._progress_bar = QProgressBar()
        self._progress_bar.setRange(0, 100)
        self._progress_bar.setValue(0)
        self._progress_bar.setTextVisible(False)
        self._progress_bar.setFixedHeight(3)
        self._set_bar_color("#0b57b5")

        # Buttons
        btn_layout = QHBoxLayout()
        self._run_btn = QPushButton(t("Run Analysis"))
        self._run_btn.setObjectName("run_button")
        self._run_btn.setIcon(icon("Play", "#ffffff"))
        self._run_btn.setFixedSize(144, 36)
        self._run_btn.clicked.connect(self.run_clicked.emit)

        self._stop_btn = QPushButton(t("Stop"))
        self._stop_btn.setIcon(icon("Square"))
        self._stop_btn.setFixedHeight(36)
        self._stop_btn.setEnabled(False)
        self._stop_btn.setVisible(False)
        self._stop_btn.clicked.connect(self.stop_clicked.emit)

        btn_layout.addLayout(self._messages, stretch=1)
        btn_layout.addWidget(self._stop_btn)
        btn_layout.addWidget(self._run_btn)

        layout.addLayout(btn_layout)
        layout.addWidget(self._progress_bar)

    def show_notice(self, text):
        self._notice.setText(text)
        self._messages.setCurrentWidget(self._notice if text else self._status_label)

    def _set_bar_color(self, color: str):
        self._progress_bar.setStyleSheet(
            "QProgressBar { border: none; border-radius: 2px; background: #e1e6ed; }"
            f"QProgressBar::chunk {{ background: {color}; border-radius: 2px; }}"
        )

    def reset(self):
        self._stopping = False
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(True)
        self._stop_btn.setEnabled(False)
        self._stop_btn.hide()
        self._progress_bar.setValue(0)
        self._set_bar_color("#0b57b5")
        self._status_label.setText(t("Ready"))

    def set_progress(self, percent: int, message: str = ""):
        if getattr(self, "_stopping", False):
            return
        downloading = message == t("Downloading reference models. The first run may take several minutes.")
        self._progress_bar.setRange(0, 0 if downloading else 100)
        self._progress_bar.setValue(percent)
        if message:
            self._status_label.setText(message)

    def set_stopping(self, message: str):
        self._stopping = True
        self._stop_btn.setEnabled(False)
        self._messages.setCurrentWidget(self._status_label)
        self._status_label.setText(message)

    def set_running(self, running: bool, message: str = ""):
        self._stopping = False
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(not running)
        self._stop_btn.setEnabled(running)
        self._stop_btn.setVisible(running)
        if running:
            self._set_bar_color("#0b57b5")
            self._progress_bar.setValue(0)
        if message:
            self._status_label.setText(message)

    def set_complete(self, message: str = "Complete"):
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(True)
        self._stop_btn.setEnabled(False)
        self._stop_btn.setVisible(False)
        self._set_bar_color("#217a46")
        self._progress_bar.setValue(100)
        self._status_label.setText(message)

    def set_warning(self, message: str = "Complete with warnings"):
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(True)
        self._stop_btn.setEnabled(False)
        self._stop_btn.setVisible(False)
        self._set_bar_color("#9a6500")
        self._progress_bar.setValue(100)
        self._status_label.setText(message)

    def set_failed(self, message: str = "Failed"):
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(True)
        self._stop_btn.setEnabled(False)
        self._stop_btn.setVisible(False)
        self._set_bar_color("#b42318")
        self._progress_bar.setValue(100)
        self._status_label.setText(message)

    def set_cancelled(self, message: str = "Cancelled"):
        self._progress_bar.setRange(0, 100)
        self._run_btn.setEnabled(True)
        self._stop_btn.setEnabled(False)
        self._stop_btn.setVisible(False)
        self._set_bar_color("#86868b")
        self._status_label.setText(message)
