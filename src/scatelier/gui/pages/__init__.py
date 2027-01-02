"""scAtelier PySide6 analysis pages.

Each page is a QWidget that:
  - Provides a get_params() method for parameter collection
  - Has a set_context_getter() to access AnalysisContext
  - Displays figures via FigureViewer widgets
"""

from typing import Any, Callable, Optional
from PySide6.QtCore import Qt, Signal, QTimer
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QGroupBox,
    QTextEdit, QPushButton, QFileDialog, QLineEdit, QScrollArea, QFrame, QToolButton, QDialog, QMenu,
    QStackedWidget, QLayout, QDialogButtonBox,
)
from scatelier.engine.context import AnalysisContext
from scatelier.engine.preflight import check_environment, format_environment_report
from scatelier.engine.shared.i18n import t, set_language, get_language, load_config, save_config
from scatelier.gui.help_text import page_help, render_help_html
from scatelier.gui.widgets.analysis_workspace import AnalysisWorkspace
from scatelier.gui.widgets.chrome import icon
from scatelier.gui.widgets.controls import NoWheelComboBox, NoWheelTabBar


def _help_group(title: str, content) -> QGroupBox:
    group = QGroupBox(title)
    layout = QVBoxLayout(group)
    label = QLabel(render_help_html(title, content))
    label.setTextFormat(Qt.RichText)
    label.setWordWrap(True)
    label.setStyleSheet("color: #1d1d1f; font-size: 12px;")
    layout.addWidget(label)
    return group


class BasePage(QWidget):
    """Base class for all analysis pages."""

    def __init__(self, parent=None, scrollable: bool = False):
        super().__init__(parent)
        self._context_getter: Optional[Callable[[], Optional[AnalysisContext]]] = None
        self._scroll_area = None
        if scrollable:
            outer_layout = QVBoxLayout(self)
            outer_layout.setContentsMargins(0, 0, 0, 0)
            self._scroll_area = QScrollArea()
            self._scroll_area.setWidgetResizable(True)
            self._scroll_area.setFrameShape(QFrame.NoFrame)
            self._scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
            self._scroll_area.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            self._scroll_area.setStyleSheet(
                "QScrollArea { background: #ffffff; border: none; } "
                "QScrollArea > QWidget > QWidget { background: #ffffff; }"
            )
            container = QWidget()
            container.setObjectName("page_scroll_content")
            container.setStyleSheet("QWidget#page_scroll_content { background: #ffffff; }")
            self._layout = QVBoxLayout(container)
            self._layout.setSizeConstraint(QLayout.SetMinAndMaxSize)
            self._scroll_area.setWidget(container)
            outer_layout.addWidget(self._scroll_area)
        else:
            self._layout = QVBoxLayout(self)

    def set_context_getter(self, getter: Callable[[], Optional[AnalysisContext]]):
        self._context_getter = getter

    def showEvent(self, event):
        super().showEvent(event)
        if hasattr(self, "refresh_data"):
            self.refresh_data()

    @property
    def context(self) -> Optional[AnalysisContext]:
        if self._context_getter:
            return self._context_getter()
        return None

    def get_params(self) -> dict[str, Any]:
        """Override to return page-specific parameters."""
        return {}

    def set_results(self, result):
        """Display step results on this page. Override for custom display."""
        pass


class HomePage(BasePage):
    """Home page with project and assistant settings."""

    def __init__(self, parent=None):
        super().__init__(parent, scrollable=True)
        self._layout.setSpacing(16)

        project_box = QGroupBox(t("Project"))
        project_layout = QVBoxLayout(project_box)
        project_layout.setSpacing(10)

        self._project_name = QLabel()
        self._project_name.setStyleSheet("font-weight: 600; font-size: 15px;")
        self._project_name.setWordWrap(True)
        project_layout.addWidget(self._project_name)

        self._project_path = QLabel("")
        self._project_path.setWordWrap(True)
        self._project_path.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._project_path.setStyleSheet("color: #6e6e73; font-size: 12px;")
        project_layout.addWidget(self._project_path)

        self._project_metrics = QLabel(t("Create or open a project on Home before loading data."))
        self._project_metrics.setStyleSheet("color: #1d1d1f; font-size: 13px; line-height: 1.45;")
        self._project_metrics.setWordWrap(True)
        for label in (self._project_name, self._project_path, self._project_metrics):
            label.setTextFormat(Qt.PlainText)
        project_layout.addWidget(self._project_metrics)
        self._history_toggle = QToolButton()
        self._history_toggle.setObjectName("disclosure")
        self._history_toggle.setText(t("Analysis history"))
        self._history_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._history_toggle.setArrowType(Qt.RightArrow)
        self._history_toggle.setCheckable(True)
        self._history_toggle.toggled.connect(self._show_history)
        project_layout.addWidget(self._history_toggle, 0, Qt.AlignLeft)
        self._history = QLabel()
        self._history.setTextFormat(Qt.PlainText)
        self._history.setWordWrap(True)
        self._history.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._history.hide()
        project_layout.addWidget(self._history)

        project_buttons = QHBoxLayout()
        self._new_project_btn = QPushButton(t("Create Project"))
        self._new_project_btn.setIcon(icon("FolderPlus", "#ffffff"))
        self._new_project_btn.setObjectName("run_button")
        self._new_project_btn.setToolTip(t("Choose where to create the project folder"))
        self._new_project_btn.setMinimumHeight(34)
        self._new_project_btn.clicked.connect(self._create_project)
        self._open_project_btn = QPushButton(t("Open Project"))
        self._open_project_btn.setIcon(icon("FolderOpen"))
        self._open_project_btn.setToolTip(t("Drop a project folder to open it"))
        self._open_project_btn.setMinimumHeight(34)
        self._open_project_btn.clicked.connect(self._open_project)
        project_buttons.addWidget(self._new_project_btn)
        project_buttons.addWidget(self._open_project_btn)
        project_buttons.addStretch()
        project_layout.addLayout(project_buttons)
        self._demo_btn = QToolButton()
        self._demo_btn.setObjectName("disclosure")
        self._demo_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._demo_btn.setIcon(icon("ChartScatter"))
        self._demo_btn.setText(t("Try a demo with 720 simulated cells"))
        self._demo_btn.setToolTip(t("Creates a separate practice project offline. No data or account needed."))
        self._demo_btn.clicked.connect(lambda: self.window()._on_demo())
        project_layout.addWidget(self._demo_btn, 0, Qt.AlignLeft)
        branch_row = QHBoxLayout()
        self._branch_label = QLabel(t("Analysis Branch"))
        branch_row.addWidget(self._branch_label)
        self._branch_selector = NoWheelComboBox()
        self._branch_selector.setMinimumWidth(160)
        self._branch_selector.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._branch_selector.setAccessibleName(t("Analysis Branch"))
        self._branch_selector.currentIndexChanged.connect(self._select_branch)
        branch_row.addWidget(self._branch_selector, stretch=1)
        self._branch_menu = QToolButton()
        self._branch_menu.setIcon(icon("Ellipsis"))
        self._branch_menu.setToolTip(t("Branch Options"))
        self._branch_menu.setAccessibleName(t("Branch Options"))
        self._branch_menu.setObjectName("tool")
        self._branch_menu.setFixedSize(34, 34)
        self._branch_menu.setIconSize(self._new_project_btn.iconSize())
        menu = QMenu(self._branch_menu)
        menu.addAction(t("New Analysis Branch"), lambda: self.window()._on_create_branch())
        menu.addAction(t("Rename Branch"), lambda: self.window()._on_rename_branch())
        self._branch_menu.setMenu(menu)
        self._branch_menu.setPopupMode(QToolButton.InstantPopup)
        branch_row.addWidget(self._branch_menu)
        project_layout.addLayout(branch_row)
        self._branch_selector.setEnabled(False)
        self._branch_menu.setEnabled(False)
        self._layout.addWidget(project_box)

        self._guide_toggle = QToolButton()
        self._guide_toggle.setText(t("Guide"))
        self._guide_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._guide_toggle.setIcon(icon("CircleHelp"))
        self._guide_toggle.setObjectName("disclosure")
        self._guide_toggle.setCheckable(True)
        self._guide_body = _help_group(t("Guide"), page_help("home"))
        self._guide_body.hide()
        self._guide_toggle.toggled.connect(self._guide_body.setVisible)
        disclosures = QHBoxLayout()
        disclosures.addWidget(self._guide_toggle)
        self._layout.addLayout(disclosures)
        self._layout.addWidget(self._guide_body)

        self._settings_toggle = QToolButton()
        self._settings_toggle.setText(t("Settings"))
        self._settings_toggle.setCheckable(True)
        self._settings_toggle.setIcon(icon("Settings2"))
        self._settings_toggle.setObjectName("disclosure")
        self._settings_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        disclosures.addWidget(self._settings_toggle)
        self._back_btn = QToolButton()
        self._back_btn.setText(t("Back to analysis"))
        self._back_btn.setObjectName("disclosure")
        self._back_btn.setIcon(icon("RotateCcw"))
        self._back_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._back_btn.clicked.connect(lambda: self.window()._return_from_settings())
        self._back_btn.hide()
        disclosures.addWidget(self._back_btn)
        disclosures.addStretch()
        settings_box = QGroupBox(t("Settings"))
        self._settings_box = settings_box
        settings_box.hide()
        self._settings_toggle.toggled.connect(settings_box.setVisible)
        settings_layout = QVBoxLayout(settings_box)
        selectors = QHBoxLayout()
        settings_layout.addLayout(selectors)

        ui_lang_layout = QVBoxLayout()
        ui_lang_layout.addWidget(QLabel(t("UI Language")))
        self._ui_lang = NoWheelComboBox()
        self._ui_lang.addItem("English", "en")
        self._ui_lang.addItem("简体中文", "zh")
        self._ui_lang.setCurrentIndex(self._ui_lang.findData(get_language()))
        self._ui_lang.currentIndexChanged.connect(self._on_lang_change)
        ui_lang_layout.addWidget(self._ui_lang)
        selectors.addLayout(ui_lang_layout)

        llm_layout = QVBoxLayout()
        llm_layout.addWidget(QLabel(t("AI provider (experimental)")))
        self._llm_provider = NoWheelComboBox()
        from scatelier.engine.modules.s20_llm import PROVIDERS
        for provider in PROVIDERS:
            self._llm_provider.addItem(t(provider), provider)
        saved = load_config().get("llm_provider", "offline")
        self._llm_provider.setCurrentIndex(self._llm_provider.findData(saved if saved in PROVIDERS else "offline"))
        self._llm_provider.currentIndexChanged.connect(self._on_llm_provider_change)
        llm_layout.addWidget(self._llm_provider)
        selectors.addLayout(llm_layout)

        self._model_settings = QWidget()
        api_layout = QVBoxLayout(self._model_settings)
        api_layout.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self._model_name = QLineEdit()
        self._model_name.setMaxLength(128)
        self._model_name.setAccessibleName(t("Model Name"))
        row.addWidget(QLabel(t("Model Name")))
        row.addWidget(self._model_name, 1)
        self._test_model = QToolButton()
        self._test_model.setText(t("Test connection"))
        self._test_model.setIcon(icon("Network"))
        self._test_model.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._test_model.setToolTip(t("Fixed test request only. No project data. API charges may apply."))
        row.addWidget(self._test_model)
        api_layout.addLayout(row)
        self._api_key = QLineEdit()
        self._api_key.setAccessibleName(t("API Key"))
        self._api_key.setEchoMode(QLineEdit.Password)
        api_layout.addWidget(self._api_key)
        self._model_note = QLabel()
        self._model_note.setWordWrap(True)
        self._model_note.setStyleSheet("color: #44586b; font-size: 12px;")
        api_layout.addWidget(self._model_note)
        self._connection_status = QLabel()
        self._connection_status.setTextFormat(Qt.PlainText)
        self._connection_status.setWordWrap(True)
        self._connection_status.hide()
        api_layout.addWidget(self._connection_status)
        settings_layout.addWidget(self._model_settings)
        self._model_name.textChanged.connect(self._connection_status.hide)
        self._api_key.textChanged.connect(self._connection_status.hide)
        self._show_model_fields(self._llm_provider.currentData())

        self._layout.addWidget(settings_box)

        env_box = QGroupBox(t("Runtime Check"))
        env_box.hide()
        self._settings_toggle.toggled.connect(env_box.setVisible)
        self._settings_toggle.toggled.connect(self.reveal_settings)
        env_layout = QVBoxLayout(env_box)
        self._env_status = QLabel(t("Run a quick environment check before starting a new analysis."))
        self._env_status.setWordWrap(True)
        self._env_status.setStyleSheet("color: #1d1d1f; font-size: 13px;")
        env_layout.addWidget(self._env_status)
        check_btn = QPushButton(t("Check Runtime"))
        check_btn.clicked.connect(self._refresh_environment_status)
        env_layout.addWidget(check_btn)
        self._layout.addWidget(env_box)
        self._refresh_environment_status()

        self._layout.addStretch()

    def reveal_settings(self, expanded=True):
        if expanded:
            QTimer.singleShot(0, self, lambda: self._scroll_area.ensureWidgetVisible(self._settings_box, 0, 12))

    def _show_history(self, expanded):
        self._history_toggle.setArrowType(Qt.DownArrow if expanded else Qt.RightArrow)
        self._history.setVisible(expanded)

    def set_project_context(self, ctx: Optional[AnalysisContext]) -> None:
        for widget in (self._branch_label, self._branch_selector, self._branch_menu, self._project_path,
                       self._project_name):
            widget.setVisible(ctx is not None)
        self._demo_btn.setVisible(ctx is None)
        has_history = bool(ctx and (ctx.completed_steps or ctx.step_results or ctx.plugin_data.get("analysis_attempts")))
        self._history_toggle.setVisible(has_history)
        if not has_history:
            self._history_toggle.setChecked(False)
            self._history.clear()
        self._branch_selector.blockSignals(True)
        self._branch_selector.clear()
        if ctx is not None:
            for identifier, branch in ctx.to_dict()["branches"].items():
                label = t("Main") if identifier == "main" and branch["name"] == "Main" else branch["name"]
                self._branch_selector.addItem(label, identifier)
            self._branch_selector.setCurrentIndex(self._branch_selector.findData(ctx.active_branch))
        self._branch_selector.setEnabled(ctx is not None)
        self._branch_menu.setEnabled(ctx is not None)
        self._branch_selector.blockSignals(False)
        if ctx is None:
            self._project_name.setText(t("No project selected"))
            self._project_path.setText("")
            self._project_path.setToolTip("")
            self._project_metrics.setText(t("A project folder keeps your analysis, results and progress together."))
            return
        name = ctx.project_name or "scAtelier Project"
        self._project_name.setText(t(name) if name == "Synthetic demo" else name)
        self._project_path.setText(ctx.project_dir)
        self._project_path.setToolTip(ctx.project_dir)
        self._project_metrics.setText(self._project_summary(ctx, compact=True))
        if has_history:
            self._history.setText(self._project_summary(ctx))

    def _select_branch(self, index):
        if index >= 0 and self._branch_selector.currentData():
            self.window()._on_switch_branch(self._branch_selector.currentData())

    def _project_summary(self, ctx: AnalysisContext, *, compact=False) -> str:
        from scatelier.engine.registry import get_module

        def step_name(key):
            if key == "s08_clustering" and getattr(ctx.adata, "isbacked", False):
                return t("Reference Analysis")
            module = get_module(key)
            return t(module.name) if module is not None else key

        lines = []
        if compact and ctx.adata is not None:
            lines.append(t("Data: {cells} cells, {genes} genes").format(cells=f"{ctx.adata.n_obs:,}", genes=f"{ctx.adata.n_vars:,}"))
            from scatelier.gui.guidance import cell_summary
            summary = cell_summary(ctx)
            if summary:
                lines.append(summary)
        elif compact:
            lines.append(t("Ready to import a 10x matrix, an AnnData file or a sample table."))
        elif ctx.adata is not None and ctx.adata.obsm:
            lines.append(t("Embeddings:") + " " + ", ".join(map(str, ctx.adata.obsm.keys())))
        failed = sorted(key for key in set(ctx.step_results) | set(ctx.plugin_data.get("analysis_attempts", {}))
                        if ctx.step_status(key) == "failed")
        if compact:
            if failed:
                lines.append(t("Failed:") + " " + ", ".join(map(step_name, failed)))
            return "\n".join(lines)
        skipped = sorted(key for key in ctx.step_results if ctx.step_status(key) == "skipped")
        completed = sorted(set(ctx.completed_steps).difference(failed, skipped))
        if completed:
            lines.append(t("Completed: {count} step(s)").format(count=len(completed)) + "  " + ", ".join(map(step_name, completed)))
        if skipped:
            lines.append(t("Skipped: {steps}").format(steps=", ".join(map(step_name, skipped))))
        if failed:
            lines.append(t("Failed:") + " " + ", ".join(map(step_name, failed)))
        if ctx.output_dir:
            lines.append(t("Outputs:") + " " + ctx.output_dir)
        latest = ctx.latest_checkpoint_label()
        if latest:
            lines.append(t("Latest checkpoint:") + " " + step_name(latest))
            lines.append(t("Keep the latest and pre-filter checkpoints per branch. Older run paths are historical."))
        return "\n".join(lines)

    def _refresh_environment_status(self):
        provider = self._llm_provider.currentData() if hasattr(self, "_llm_provider") else "deepseek"
        api_key = self._api_key.text().strip() if hasattr(self, "_api_key") else ""
        report = check_environment(provider=provider, api_key=api_key)
        status = format_environment_report(report)
        self._env_status.setText(status)
        if report.ready and report.llm_ready:
            self._env_status.setStyleSheet("color: #1d1d1f; font-size: 13px;")
        elif report.ready:
            self._env_status.setStyleSheet("color: #6e6e73; font-size: 13px;")
        else:
            self._env_status.setStyleSheet("color: #b00020; font-size: 13px;")

    def llm_settings(self) -> dict[str, str]:
        return {
            "provider": self._llm_provider.currentData(),
            "model": self._model_name.text().strip(),
            "api_key": self._api_key.text().strip(),
            "language": "zh-Hans" if get_language() == "zh" else "en",
        }

    def _create_project(self):
        w = self.window()
        if hasattr(w, "_on_new_project"):
            w._on_new_project()

    def _open_project(self):
        w = self.window()
        if hasattr(w, "_on_open_project"):
            w._on_open_project()

    def _show_model_fields(self, provider):
        from scatelier.engine.modules.s20_llm import PROVIDERS

        config = PROVIDERS[provider]
        self._model_settings.setVisible(provider != "offline")
        self._model_name.clear()
        self._model_name.setPlaceholderText(config["default_model"])
        self._api_key.setVisible(bool(config["env_key"]))
        self._api_key.setPlaceholderText(t("API key for this session or {env}").format(env=config["env_key"]))
        self._model_note.setText(t("Local Ollama. Use an installed model name.") if provider == "ollama" else
            t("Online: question, recent chat and aggregate results. Testing sends no project data and may incur a small fee."))
        self._connection_status.hide()

    def connection_notice(self, message, busy=False):
        self._connection_status.setText(message)
        self._connection_status.show()
        for field in (self._test_model, self._api_key, self._model_name, self._llm_provider):
            field.setEnabled(not busy)

    def _on_llm_provider_change(self, index: int):
        provider = self._llm_provider.itemData(index)
        self._api_key.clear()
        self._show_model_fields(provider)
        cfg = load_config()
        cfg["llm_provider"] = provider
        save_config(cfg)
        self._refresh_environment_status()

    def _on_lang_change(self, index):
        lang = self._ui_lang.itemData(index)
        if lang == get_language():
            return
        from PySide6.QtWidgets import QMessageBox
        window = self.window()
        self._ui_lang.setCurrentIndex(self._ui_lang.findData(get_language()))
        if hasattr(window, "operation_in_progress") and window.operation_in_progress():
            QMessageBox.information(self, t("Running"), t("Wait for the current operation before changing language."))
            return
        label = self._ui_lang.itemText(index)
        prompt = QMessageBox(self)
        prompt.setOption(QMessageBox.Option.DontUseNativeDialog)
        prompt.setWindowTitle(t("Restart required", lang))
        prompt.setText(t("Restart to switch to {language}?", lang).format(language=label))
        prompt.setInformativeText(t("The assistant conversation will be cleared on restart.", lang))
        restart = prompt.addButton(t("Restart", lang), QMessageBox.AcceptRole)
        cancel = prompt.addButton(t("Cancel", lang), QMessageBox.RejectRole)
        prompt.setDefaultButton(cancel)
        prompt.setEscapeButton(cancel)
        prompt.exec()
        accepted = prompt.clickedButton() is restart
        prompt.deleteLater()
        if accepted:
            import sys
            import os
            env = os.environ.copy()
            env["SCATELIER_RESUME_MAXIMIZED"] = "1" if window.isMaximized() else "0"
            if self.context and self.context.project_dir:
                env["SCATELIER_RESUME_AFTER_LANGUAGE_CHANGE"] = self.context.project_dir
            args = [] if getattr(sys, "frozen", False) else ["-m", "scatelier.gui.app"]
            previous = get_language()
            try:
                set_language(lang)
                os.execve(sys.executable, [sys.executable, *args], env)
            except OSError as exc:
                set_language(previous)
                QMessageBox.warning(self, t("Error"), str(exc))

    def _open_llm(self):
        w = self.window()
        if hasattr(w, '_llm_panel'):
            w._llm_panel.show()


class SetupPage(BasePage):
    """Project setup and data loading."""

    def __init__(self, parent=None):
        super().__init__(parent, scrollable=True)
        self._setup_ui()

    def _setup_ui(self):
        guide = _help_group(t("Guide"), page_help("setup"))
        guide.hide()
        self._guide_toggle = QToolButton()
        self._guide_toggle.setText(t("Guide"))
        self._guide_toggle.setCheckable(True)
        self._guide_toggle.setIcon(icon("CircleHelp"))
        self._guide_toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._guide_toggle.setObjectName("disclosure")
        self._guide_toggle.toggled.connect(guide.setVisible)
        self._layout.addWidget(self._guide_toggle)
        self._layout.addWidget(guide)
        # Data type selection
        gb = QGroupBox(t("Data Source"))
        gb_layout = QVBoxLayout(gb)

        self._data_type = NoWheelComboBox()
        for value in ["10X Genomics Folder", "10X HDF5 (.h5)", "AnnData (.h5ad)", "Sample table (.csv)"]:
            self._data_type.addItem(t(value), value)
        gb_layout.addWidget(QLabel(t("Data Type:")))
        gb_layout.addWidget(self._data_type)

        self._data_path = QLineEdit()
        gb_layout.addWidget(QLabel(t("Data Path:")))
        source = QHBoxLayout()
        source.addWidget(self._data_path, 1)
        browse_btn = QPushButton(t("Browse"))
        browse_btn.setIcon(icon("FolderOpen"))
        browse_btn.clicked.connect(self._browse)
        source.addWidget(browse_btn)
        gb_layout.addLayout(source)
        self._format_note = QLabel(t("10x import reads RNA only, not ADT. Review species in QC."))
        self._format_note.setWordWrap(True)
        self._format_note.setObjectName("subtitle")
        gb_layout.addWidget(self._format_note)
        self._data_type.currentIndexChanged.connect(self._format_changed)
        self._format_changed()

        advanced = QToolButton()
        advanced.setText(t("Advanced Options"))
        advanced.setCheckable(True)
        advanced.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        advanced.setArrowType(Qt.RightArrow)
        details = QWidget()
        details_layout = QVBoxLayout(details)
        self._load_mode = NoWheelComboBox()
        for value in ("auto", "memory", "backed"):
            self._load_mode.addItem(t(value), value)
        self._raw_data_path = QLineEdit()
        self._cell_metadata = QLineEdit()
        from scatelier.gui.help_text import param_help
        self._load_mode.setToolTip(param_help("s01_load", "load_mode"))
        self._raw_data_path.setToolTip(param_help("s01_load", "raw_data_path"))
        self._cell_metadata.setToolTip(param_help("s01_load", "cell_metadata"))
        details_layout.addWidget(QLabel(t("H5AD Loading")))
        details_layout.addWidget(self._load_mode)
        details_layout.addWidget(QLabel(t("Raw Droplet Matrix")))
        details_layout.addLayout(self._file_field(self._raw_data_path, "10X HDF5 (*.h5)"))
        details_layout.addWidget(QLabel(t("Cell Metadata Table")))
        details_layout.addLayout(self._file_field(self._cell_metadata, "CSV (*.csv)"))
        details.hide()
        advanced.toggled.connect(details.setVisible)
        advanced.toggled.connect(lambda checked: advanced.setArrowType(Qt.DownArrow if checked else Qt.RightArrow))
        gb_layout.addWidget(advanced)
        gb_layout.addWidget(details)

        self._load_btn = QPushButton(t("Load Data"))
        self._load_btn.setObjectName("run_button")
        self._load_btn.clicked.connect(self._on_load_data)

        self._load_status = QLabel("")
        self._load_status.setStyleSheet("color: #34c759; font-size: 13px; padding: 8px 0;")
        self._load_status.setWordWrap(True)

        self._layout.addWidget(gb)

        gb2 = QGroupBox(t("Sample"))
        gb2_layout = QVBoxLayout(gb2)
        self._sample_name = QLineEdit("sample")
        self._sample_group = QLineEdit("sample")
        self._sample_summary = QLabel("")
        self._sample_summary.setWordWrap(True)
        self._sample_summary.setStyleSheet("color: #6e6e73; font-size: 12px;")
        gb2_layout.addWidget(QLabel(t("Sample Name:")))
        gb2_layout.addWidget(self._sample_name)
        gb2_layout.addWidget(QLabel(t("Group:")))
        gb2_layout.addWidget(self._sample_group)
        gb2_layout.addWidget(self._sample_summary)

        self._sample_info = QTextEdit()
        self._sample_info.hide()
        self._data_path.textChanged.connect(self._source_path_changed)
        self._layout.addWidget(gb2)
        self._layout.addWidget(self._load_btn, 0, Qt.AlignLeft)
        self._layout.addWidget(self._load_status)
        self._layout.addWidget(self._sample_info)
        self._layout.addStretch()

    def _format_changed(self):
        kind = self._data_type.currentData()
        self._data_path.setPlaceholderText({"10X HDF5 (.h5)": "filtered_feature_bc_matrix.h5",
                                            "AnnData (.h5ad)": "data.h5ad",
                                            "Sample table (.csv)": "samples.csv"}.get(kind, "filtered_feature_bc_matrix/"))
        self._format_note.setVisible(kind.startswith("10X"))

    def _source_path_changed(self, path):
        self._sample_info.clear()
        suffix = path.strip().strip("'\"").lower()
        data_type = ("AnnData (.h5ad)" if suffix.endswith(".h5ad") else
                     "10X HDF5 (.h5)" if suffix.endswith(".h5") else
                     "Sample table (.csv)" if suffix.endswith(".csv") else "10X Genomics Folder")
        self._data_type.setCurrentIndex(self._data_type.findData(data_type))

    def _file_field(self, field, file_filter):
        row = QHBoxLayout()
        row.addWidget(field, 1)
        browse = QToolButton()
        browse.setIcon(icon("FolderOpen"))
        browse.setToolTip(t("Browse"))

        def choose():
            path, _ = QFileDialog.getOpenFileName(self, t("Browse"), self._dialog_directory(field.text()), file_filter)
            if path:
                field.setText(path)
        browse.clicked.connect(choose)
        row.addWidget(browse)
        return row

    def _dialog_directory(self, text=""):
        from pathlib import Path
        from PySide6.QtCore import QStandardPaths

        if text.strip():
            path = Path(text.strip().strip("'\"")).expanduser()
            candidate = path if path.is_dir() else path.parent
            if candidate.is_dir():
                return str(candidate)
        if self.context and Path(self.context.project_dir).is_dir():
            return self.context.project_dir
        documents = QStandardPaths.writableLocation(QStandardPaths.DocumentsLocation)
        return documents if documents and Path(documents).is_dir() else str(Path.home())

    def _browse(self):
        if self._data_type.currentData() in {"AnnData (.h5ad)", "10X HDF5 (.h5)", "Sample table (.csv)"}:
            file_filter = {"AnnData (.h5ad)": "AnnData (*.h5ad)", "10X HDF5 (.h5)": "10X HDF5 (*.h5)", "Sample table (.csv)": "CSV (*.csv)"}[self._data_type.currentData()]
            path, _ = QFileDialog.getOpenFileName(
                self, t("Select Data File"), self._dialog_directory(self._data_path.text()), f"{file_filter};;All Files (*)"
            )
        else:
            path = QFileDialog.getExistingDirectory(
                self, t("Select Data Directory"), self._dialog_directory(self._data_path.text()))
        if path:
            self._data_path.setText(path)

    def _on_load_data(self):
        """Load data using the s01_load module."""
        if hasattr(self.window(), "_active_workers") and (
            self.window()._active_workers() or self.window()._pages["s08_clustering"].reading_gene()
        ):
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.information(self, t("Running"), t("An analysis is already running."))
            return
        import json
        data_path = self._data_path.text().strip().strip("'\"")
        samples_text = self._sample_info.toPlainText().strip()
        sample_name = self._sample_name.text().strip() or "sample"
        sample_group = self._sample_group.text().strip() or sample_name

        if not data_path:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, t("Error"), t("Please enter a data path."))
            return

        # Build samples list
        try:
            if samples_text.startswith("["):
                samples = json.loads(samples_text)
                if len(samples) == 1:
                    samples[0] = {**samples[0], "name": sample_name, "group": sample_group}
            else:
                # Single path: auto-detect as h5ad or 10X directory
                import os
                data_path_lower = data_path.lower()
                if data_path_lower.endswith(".h5ad"):
                    samples = [{"name": sample_name, "data_path": data_path, "data_type": "h5ad", "group": sample_group}]
                elif data_path_lower.endswith(".csv"):
                    from scatelier.engine.shared.samples import read_sample_table
                    samples = read_sample_table(data_path)
                elif data_path_lower.endswith(".h5"):
                    samples = [{"name": sample_name, "data_path": data_path, "data_type": "10X", "group": sample_group}]
                elif os.path.isdir(data_path):
                    samples = [{"name": sample_name, "data_path": data_path, "data_type": "10X", "group": sample_group}]
                else:
                    from PySide6.QtWidgets import QMessageBox
                    QMessageBox.warning(self, t("Error"), f"{t('Path not found')}: {data_path}")
                    return
        except (json.JSONDecodeError, ValueError, OSError) as exc:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, t("Error"), t("Invalid sample information.") + "\n" + str(exc))
            return

        # Call s01_load
        from scatelier.engine.registry import get_module
        mod = get_module("s01_load")
        if mod is None:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, t("Error"), t("Load module not found."))
            return

        ctx = self.context
        if ctx is None:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(
                self,
                t("No Project"),
                t("Create or open a project on Home before loading data."),
            )
            return

        from pathlib import Path
        if not ctx.output_dir:
            ctx.output_dir = str(Path(ctx.project_dir) / "outputs")
        Path(ctx.output_dir).mkdir(parents=True, exist_ok=True)

        if getattr(self, "_load_worker", None) is not None and self._load_worker.isRunning():
            return

        from scatelier.gui.workers import PipelineWorker

        self._pending_samples = samples
        self._load_btn.setEnabled(False)
        self._load_status.setStyleSheet("color: #007aff; font-size: 13px; padding: 8px 0;")
        self._load_status.setText(t("Loading data..."))
        self._load_worker = PipelineWorker(
            mod,
            ctx,
            {"samples": samples, "min_cells": 0, "min_genes": 0,
             "load_mode": self._load_mode.currentData(), "raw_data_path": self._raw_data_path.text().strip(),
             "cell_metadata": self._cell_metadata.text().strip()},
            parent=self,
        )
        self._load_worker.progress_updated.connect(
            lambda percent, message: self._load_status.setText(f"{percent}%  {message}")
        )
        self._load_worker.step_finished.connect(self._on_load_finished)
        self._load_worker.step_error.connect(self._on_load_error)
        self._load_worker.finished.connect(self._on_load_worker_finished)
        self._load_worker.start()

    @staticmethod
    def _load_time(metrics):
        elapsed = metrics.get("execution_seconds")
        return "  " + t("Time: {seconds:.2f} s").format(seconds=elapsed) if isinstance(elapsed, (float, int)) else ""

    def _on_load_finished(self, result):
        ctx = self.context
        if ctx is None or result.adata is None:
            self._on_load_error(t("Load failed"))
            return
        n_cells = result.adata.n_obs
        n_genes = result.adata.n_vars
        samples = list(getattr(self, "_pending_samples", []) or [])
        self._load_status.setStyleSheet("color: #248a3d; font-size: 13px; padding: 8px 0;")
        self._load_status.setText(
            t("Data loaded: {cells} cells, {genes} genes.").format(
                cells=f"{n_cells:,}", genes=f"{n_genes:,}")
            + self._load_time(getattr(result, "metrics", {}))
            + self._mt_hint(getattr(result, "artifacts", {}))
            + ("\n" + t("On-demand browsing; keep the source file available.") if getattr(result.adata, "isbacked", False) else "")
        )
        sample_names = [sample.get("name", "?") for sample in samples]
        self._sample_summary.setText(
            t("Inputs: {n}").format(n=len(samples)) + " · " + ", ".join(sample_names)
            + "\n" + t("Data loaded: {cells} cells, {genes} genes.").format(
                cells=f"{n_cells:,}", genes=f"{n_genes:,}")
        )
        window = self.window()
        for callback in ("_refresh_nav_status", "_refresh_project_home", "_update_workflow_tip"):
            if hasattr(window, callback):
                getattr(window, callback)()

    @staticmethod
    def _mt_hint(artifacts):
        from scatelier.engine.shared.input_profile import profile_hint
        profile = artifacts.get("input_profile", {})
        hint = profile_hint(profile)
        if artifacts.get("standard_mt_found") is False and profile.get("counts") not in {"non_counts", "unavailable"}:
            hint = "\n".join(filter(None, [hint, t("No MT-/mt- symbols found. Check gene names and the MT pattern in QC.")]))
        return "\n" + hint if hint else ""

    def _on_load_error(self, error: str):
        from PySide6.QtWidgets import QMessageBox

        self._load_status.setStyleSheet("color: #b00020; font-size: 13px; padding: 8px 0;")
        self._load_status.setText(f"{t('Load failed')}: {error}")
        QMessageBox.warning(self, t("Error"), f"{t('Load failed')}: {error}")

    def _on_load_worker_finished(self):
        self._load_btn.setEnabled(True)
        worker = getattr(self, "_load_worker", None)
        if worker is not None:
            worker.deleteLater()
        self._load_worker = None

    def restore_context(self, context):
        import json

        params = context.params.get("s01_load", {})
        samples = context.samples
        sample = samples[0] if samples else {}
        path = str(params.get("sample_table") or sample.get("data_path", sample.get("path", "")))
        self._data_path.setText(path)
        self._sample_info.clear()
        if samples and not params.get("sample_table"):
            self._sample_info.setPlainText(json.dumps(samples))
        data_type = ("Sample table (.csv)" if params.get("sample_table") else
                     "AnnData (.h5ad)" if path.lower().endswith(".h5ad") else
                     "10X HDF5 (.h5)" if path.lower().endswith(".h5") else "10X Genomics Folder")
        self._data_type.setCurrentIndex(self._data_type.findData(data_type))
        self._sample_name.setText(str(sample.get("name", "sample")))
        self._sample_group.setText(str(sample.get("group", sample.get("name", "sample"))))
        mode = self._load_mode.findData(params.get("load_mode", "auto"))
        self._load_mode.setCurrentIndex(max(mode, 0))
        self._raw_data_path.setText(str(params.get("raw_data_path", "")))
        self._cell_metadata.setText(str(params.get("cell_metadata", "")))
        self._load_status.clear()
        self._sample_summary.clear()
        self._pending_samples = []
        if samples:
            self._sample_summary.setText(t("{count} sample(s): {names}").format(
                count=len(samples), names=", ".join(str(item.get("name", "?")) for item in samples)))
        if context.adata is not None:
            self._load_status.setStyleSheet("color: #248a3d; font-size: 13px; padding: 8px 0;")
            self._load_status.setText(t("Data loaded: {cells} cells, {genes} genes.").format(
                cells=f"{context.adata.n_obs:,}", genes=f"{context.adata.n_vars:,}")
                + self._load_time(context.step_results.get("s01_load", {}).get("metrics", {}))
                + self._mt_hint(context.step_results.get("s01_load", {}).get("artifacts", {})))

    def get_params(self) -> dict[str, Any]:
        return {
            "data_type": self._data_type.currentData(),
            "data_path": self._data_path.text(),
            "samples": self._sample_info.toPlainText(),
        }


class AnalysisPage(BasePage):
    """Base for pages using the shared minimal analysis workspace."""

    def __init__(self, module_id: str, parent=None, scrollable=False):
        super().__init__(parent, scrollable=scrollable)
        self._module_id = module_id
        self._workspace = AnalysisWorkspace(module_id)
        self._param_editor = self._workspace.param_editor
        self._fig_viewer = self._workspace.figure_viewer
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.addWidget(self._workspace, 1)

        from scatelier.engine.registry import get_module
        mod = get_module(module_id)
        if mod:
            self._workspace.set_parameter_definitions(mod.parameters())

    def get_params(self) -> dict[str, Any]:
        return self._workspace.get_params()

    def _add_interactive_annotation_tools(self, title: str):
        subset = self._module_id == "s12_subcluster"
        group = QWidget()
        layout = QHBoxLayout(group)
        layout.setContentsMargins(0, 0, 0, 0)
        self._cell_explorer_status = QLabel(t("Run the selected population before opening subcluster annotation.") if self._module_id == "s12_subcluster" else t("Waiting for X_umap or X_tsne."))
        self._cell_explorer_status.setWordWrap(True)
        self._cell_explorer_status.setStyleSheet("color: #6e6e73; font-size: 12px;")
        open_btn = QPushButton(t("Review Cells"))
        self._cell_explorer_btn = open_btn
        open_btn.setEnabled(subset)
        open_btn.setToolTip(t("Open Cell Explorer"))
        open_btn.setIcon(icon("ScanSearch"))
        open_btn.clicked.connect(self._open_cell_explorer)
        if subset:
            self._cell_explorer_status.hide()
            layout.addStretch()
        else:
            layout.addWidget(self._cell_explorer_status)
        layout.addWidget(open_btn)

        self._workspace.insert_before_figure(group)
        self._cell_explorer_widget = None

    def _open_cell_explorer(self):
        from PySide6.QtWidgets import QMessageBox
        from scatelier.gui.pages.cell_explorer import CLUSTER_COLUMNS

        ctx = self.context
        window = self.window()
        if hasattr(window, "_active_workers") and window._active_workers():
            QMessageBox.warning(self, t("Running"), t("Finish the current analysis before opening interactive annotation."))
            return
        if ctx is None or ctx.adata is None:
            QMessageBox.warning(self, "No data", "Load data before interactive annotation.")
            return

        adata = ctx.adata
        options = {}
        if hasattr(self, "_subcluster_browser_options"):
            try:
                options = self._subcluster_browser_options()
            except ValueError as exc:
                QMessageBox.warning(self, t("Subcluster Analysis"), str(exc))
                return
        embedding = options.get("embedding_key") or next((key for key in adata.obsm
            if key.lower().startswith(("x_umap", "x_tsne")) and not key.startswith("X_umap_leiden_sub_")), None)
        if embedding is None:
            QMessageBox.warning(
                self,
                "Embedding required",
                "Run clustering/UMAP or tSNE before interactive annotation.",
            )
            self._cell_explorer_status.setText("Run clustering/UMAP or tSNE first.")
            return

        cluster_key = options.get("cluster_key") or next((key for key in CLUSTER_COLUMNS if key in adata.obs), None)
        if cluster_key is None:
            QMessageBox.warning(
                self,
                "Clusters required",
                "Run clustering or annotation before naming clusters interactively.",
            )
            self._cell_explorer_status.setText("Run clustering or annotation first.")
            return

        if self._cell_explorer_widget is None:
            from scatelier.gui.pages.cell_explorer import CellExplorer

            self._browser_dialog = QDialog(self)
            self._browser_dialog.setWindowModality(Qt.WindowModal)
            self._browser_dialog.setWindowTitle(t("Interactive Cell Type Annotation"))
            self._browser_dialog.resize(1200, 800)
            browser_layout = QVBoxLayout(self._browser_dialog)
            self._cell_explorer_widget = CellExplorer(self._browser_dialog)
            self._cell_explorer_widget.set_context_getter(lambda: self.context)
            self._cell_explorer_widget.annotation_assigned.connect(self._on_interactive_annotation)
            browser_layout.addWidget(self._cell_explorer_widget)
            buttons = QDialogButtonBox(self._browser_dialog)
            close = buttons.addButton(t("Close Cell Explorer"), QDialogButtonBox.RejectRole)
            close.setAutoDefault(False)
            buttons.rejected.connect(self._browser_dialog.reject)
            browser_layout.addWidget(buttons)

        self._cell_explorer_status.setText(t("Population") + ": " + str(self.get_params().get("lineages", ""))
                                       if options else f"Using {embedding} and {cluster_key}.")
        self._cell_explorer_widget.load_data(**options)
        if hasattr(window, "_apply_style"):
            window._apply_style()
        self._browser_dialog.show()
        self._browser_dialog.raise_()

    def _on_interactive_annotation(self, cluster_label: str, cell_type_name: str):
        self._cell_explorer_status.setText(t("Cluster {cluster} named: {name}").format(cluster=cluster_label, name=cell_type_name))
        window = self.window()
        if hasattr(window, "_refresh_nav_status"):
            window._refresh_nav_status()
            window._refresh_project_home()
            if window._llm_bridge is not None:
                window._llm_bridge.load_context(self.context)

    def set_results(self, result):
        self._workspace.set_results(result)


class FilterPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s04_filter", parent)
        self._param_editor._widgets["filter_mode"].currentIndexChanged.connect(self.refresh_data)
        for name in ("filter_doublets", "filter_recovered", "filter_candidates", "filter_mixture"):
            self._param_editor._widgets[name].toggled.connect(self.refresh_data)
        self._param_editor.values_restored.connect(self.refresh_data)
        self.refresh_data()

    def refresh_data(self):
        params = super().get_params()
        data = self.context.adata if self.context is not None else None
        info = data.uns.get("scatelier_doublets", {}) if data is not None else {}
        manual = params["filter_mode"] == "manual" or (data is not None and "qc_pass" not in data.obs)
        for key in ("min_genes", "min_counts", "max_counts", "max_pct_mt"):
            self._param_editor.set_field_visible(key, manual)
        enabled = params["filter_doublets"]
        joint = enabled and params["filter_recovered"]
        self._param_editor.set_field_visible("filter_recovered", enabled)
        self._param_editor.set_field_visible("filter_mixture", joint and bool(info.get("mix_recovered")))
        self._param_editor.set_field_visible("filter_candidates", enabled and (joint or not info.get("doublet_recovered")))
        self._param_editor.set_field_visible(
            "boundary_review", joint and not manual and bool(info.get("boundary_ready"))
            and data.uns.get("scatelier_qc", {}).get("method") == "adaptive"
            and info.get("batch_key") == data.uns["scatelier_qc"].get("batch_key")
            and not params.get("filter_candidates") and not (info.get("mix_recovered") and params.get("filter_mixture")))

    def get_params(self):
        params = super().get_params()
        return {k: v for k, v in params.items() if k not in self._param_editor._hidden_keys}


class QCPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s02_qc", parent)
        from scatelier.engine.modules.s02_ambient import S02AmbientRNA
        from scatelier.gui.widgets.param_editor import ParamEditor

        def refresh_limits():
            editor = self._param_editor
            enabled = editor._widgets["cap_high_rna"].isChecked()
            for key in ("max_ncount", "max_nfeature"):
                editor.set_field_visible(key, enabled)

        self._param_editor._widgets["cap_high_rna"].toggled.connect(refresh_limits)
        self._param_editor.values_restored.connect(refresh_limits)

        toggle = QToolButton()
        toggle.setText(t("Ambient RNA Correction (optional)"))
        toggle.setCheckable(True)
        toggle.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        toggle.setArrowType(Qt.RightArrow)
        area = QWidget()
        layout = QVBoxLayout(area)
        self._ambient_editor = ParamEditor("s02_ambient")
        self._ambient_editor.set_definitions(S02AmbientRNA().parameters())
        from scatelier.gui.help_text import module_help
        explanation = QLabel(render_help_html("", module_help("s02_ambient")))
        explanation.setWordWrap(True)
        layout.addWidget(explanation)
        layout.addWidget(self._ambient_editor)
        run = QPushButton(t("Correct Ambient RNA"))
        run.clicked.connect(lambda: self.window().run_module("s02_ambient", self._ambient_editor.get_values()))
        layout.addWidget(run)
        area.hide()
        toggle.toggled.connect(area.setVisible)
        toggle.toggled.connect(lambda checked: toggle.setArrowType(Qt.DownArrow if checked else Qt.RightArrow))
        self._workspace.actions.addWidget(toggle)
        self._ambient_toggle = toggle
        toggle.setObjectName("disclosure")
        self._workspace.insert_before_figure(area)
        toggle.toggled.connect(self._toggle_ambient)
        self._workspace.help_toggle.toggled.connect(lambda opened: opened and toggle.setChecked(False))

    def _toggle_ambient(self, opened):
        ws = self._workspace
        if opened:
            ws.help_toggle.setChecked(False)
        showing_results = not opened and not ws.help_toggle.isChecked()
        ws.intro.setVisible(showing_results and ws.result_summary.isHidden())
        ws.figure_viewer.setVisible(showing_results and ws._has_figure)

    def set_results(self, result):
        self._ambient_toggle.setChecked(False)
        super().set_results(result)

    def refresh_data(self):
        if self.context is not None and self.context.adata is not None:
            self._ambient_editor.set_choices("library_col", list(map(str, self.context.adata.obs.columns)), "sample")


class ClusterPage(AnalysisPage):
    embedding_reset = Signal()

    def __init__(self, parent=None):
        super().__init__("s08_clustering", parent)
        self.map_view = None
        self._mode = NoWheelTabBar()
        self._mode.setExpanding(False)
        self._mode.setUsesScrollButtons(False)
        self._mode.setElideMode(Qt.ElideNone)
        self._mode.setObjectName("map_modes")
        self._mode.setDrawBase(False)
        self._mode.addTab(icon("ChartScatter"), "UMAP")
        self._mode.addTab(icon("Table2"), t("Table"))
        self._mode.addTab(icon("Images"), t("Figures"))
        self._mode.setTabToolTip(2, t("Show saved figures"))
        self._mode.hide()
        self._workspace.layout().insertWidget(1, self._mode, 0, Qt.AlignLeft)
        self._mode.currentChanged.connect(self._update_display)
        self._workspace.help_toggle.toggled.connect(self._update_display)
        self.refresh_data()

    def reading_gene(self):
        return self.map_view is not None and self.map_view._gene_job is not None

    def reset_embedding(self):
        if self.map_view is not None:
            self.map_view.cancel_read()
            self.map_view._redraw.stop()
            self._param_editor._layout.removeRow(self.map_view.controls)
            self.map_view.hide()
            self.map_view.deleteLater()
            self.map_view = None
            self.embedding_reset.emit()
        self._mode.hide()
        self._mode.setCurrentIndex(0)

    def refresh_embedding(self):
        from scatelier.gui.widgets.embedding_view import EmbeddingView, embedding_key

        data = self.context.adata if self.context else None
        key = embedding_key(data)
        if self.map_view is not None and (not self.map_view.matches(data) or self.map_view.key != key):
            self.reset_embedding()
        if not key or not data.n_obs:
            return
        if self.map_view is None:
            self.context.configure_expression_cache()
            self.map_view = EmbeddingView(data, key)
            self._param_editor._layout.addRow(self.map_view.controls)
            self._workspace.layout().addWidget(self.map_view, 1)
            self._mode.setTabText(0, "tSNE" if key.lower().startswith("x_tsne") else "UMAP")
        self._mode.setTabVisible(2, self._workspace._has_figure)
        self._mode.setMinimumSize(self._mode.sizeHint())
        self._mode.updateGeometry()
        self._mode.show()
        self._update_display()

    def _update_display(self, *_):
        if self.map_view is None:
            return
        ws = self._workspace
        guide = ws.help_toggle.isChecked()
        saved = self._mode.currentIndex() == 2 and ws._has_figure
        ws.intro.hide()
        attention = self.context.step_status("s08_clustering") in {"warning", "failed"}
        ws.result_summary.setVisible(bool(ws.result_summary.toPlainText()) and (saved or attention))
        ws.figure_viewer.setVisible(saved and not guide)
        self.map_view.setVisible(not saved and not guide)
        self.map_view.set_table(self._mode.currentIndex() == 1)
        self.map_view.controls.setVisible(not guide and self._mode.currentIndex() == 0)

    def search_gene(self, text):
        self.refresh_embedding()
        if self.map_view is not None:
            self._workspace.help_toggle.setChecked(False)
            if self._mode.currentIndex() == 2:
                self._mode.setCurrentIndex(0)
            self.map_view.search(text)

    def clear_search(self):
        if self.map_view is not None:
            self.map_view.search("")

    def set_results(self, result):
        self.reset_embedding()
        super().set_results(result)
        if self.isVisible():
            self.refresh_embedding()

    def refresh_data(self):
        backed = bool(self.context and getattr(self.context.adata, "isbacked", False))
        for key in ("reference_cells", "reference_hvgs", "reference_min_genes", "reference_max_mt", "random_seed"):
            self._param_editor.set_field_visible(key, backed)

class AnnotationPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s10_annotation", parent)
        self._add_interactive_annotation_tools("Interactive Cell Type Annotation")
        self._param_editor.set_choices("cluster_key", [])
        self._param_editor._widgets["immune_tissue"].currentIndexChanged.connect(self.refresh_method)
        self._param_editor._widgets["method"].currentIndexChanged.connect(self.refresh_method)
        self._param_editor._widgets["marker_set"].currentIndexChanged.connect(self.refresh_method)
        self._param_editor._widgets["cluster_key"].currentIndexChanged.connect(self.refresh_method)
        self._reference_note = QLabel()
        self._reference_note.setWordWrap(True)
        self._reference_note.setObjectName("subtitle")
        self._param_editor._layout.addRow(self._reference_note)
        self._param_editor.values_restored.connect(self.refresh_method)
        self.refresh_method()

    def get_params(self):
        # Exclude irrelevant model choices or hidden marker JSON from the run record.
        return {name: value for name, value in super().get_params().items()
                if name not in self._param_editor._hidden_keys and (name not in {"graph_reference", "deep_reference"} or value)}

    def refresh_method(self, *_args):
        params = super().get_params()
        method = params.get("method", "score_cluster")
        self._param_editor.set_field_visible("celltypist_model", method == "celltypist")
        self._param_editor.set_field_visible("immune_tissue", method == "rare_immune")
        self._param_editor.set_field_visible("deep_reference", method == "immune_transfer")
        self._param_editor.set_field_visible("state_mapping", method == "rare_immune"
                                             and params.get("immune_tissue", "general") != "general")
        self._param_editor.set_field_visible("min_confidence", method in {"celltypist", "pbmc_reference"})
        scoring = method in {"score_cluster", "score_cell"}
        self._param_editor.set_field_visible("marker_set", scoring)
        self._param_editor.set_field_visible("custom_markers_json", scoring and params.get("marker_set") == "custom")
        self._param_editor.set_field_visible("cluster_mapping_json", method == "apply")
        broad = method == "score_cluster" and params.get("marker_set") == "multi_tissue"
        self._param_editor.set_field_visible("graph_reference", broad and params.get("cluster_key") == "leiden")
        self._reference_note.setVisible(broad or method in {"pbmc_reference", "celltypist", "rare_immune", "immune_transfer"})
        note = {
            "score_cluster": "Exploratory labels. For human blood, choose Human PBMC · CellTypist under Annotation Method, or Immune markers under Marker Set.",
            "pbmc_reference": "Human immune cells only. Main labels and subtypes are scored separately, without cluster voting.",
            "rare_immune": "Human immune cells only. Experimental: checks DC, mast and plasma cells. Review changes and conflicts.",
            "immune_transfer": "Experimental, human immune cells only. Lung atlas and cross-tissue review can revise labels or provisionally label some Unknown cells.",
        }.get(method, "Each cell keeps its own prediction.")
        if method == "rare_immune" and params.get("immune_tissue") == "cross_tissue":
            note = "Experimental. Human immune cells only. Prefer a matching tissue if available."
        elif method == "rare_immune" and params.get("immune_tissue") != "general":
            note = "Experimental. Select the matching human tissue only. General keeps the original review."
        self._reference_note.setText(t(note))

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        from scatelier.gui.pages.cell_explorer import CLUSTER_COLUMNS
        columns = [str(key) for key in self.context.adata.obs if str(key) in CLUSTER_COLUMNS or str(key).startswith("leiden_sub_")]
        saved = self.context.params.get(self._module_id, {})
        preferred = saved.get("cluster_key") or "leiden"
        self._param_editor.set_choices("cluster_key", columns, preferred)
        embedded = any(key in self.context.adata.obsm for key in ("X_umap", "X_tsne"))
        self._cell_explorer_btn.setEnabled(embedded and bool(columns))
        self._cell_explorer_status.setVisible(not embedded)
        self.refresh_method()


class SubclusterPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s12_subcluster", parent, scrollable=True)
        self._add_interactive_annotation_tools("Interactive Subcluster Annotation")
        self._param_editor.set_choices("annotation_col", [])
        self._param_editor._widgets["annotation_col"].currentIndexChanged.connect(self._refresh_population_choices)

    def set_results(self, result):
        super().set_results(result)
        self._workspace.result_summary.setMaximumHeight(60)
        self._fig_viewer.setMinimumHeight(180)

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        columns = [column for column in ("cell_type", "myeloid_label", "scatelier_cell_type", "lineage_final", "annotation", "cell_type_fine")
                   if column in self.context.adata.obs]
        saved = self.context.params.get(self._module_id, {})
        self._param_editor.set_choices("annotation_col", columns, saved.get("annotation_col", columns[0] if columns else ""))
        if saved.get("annotation_col") in columns:
            self._param_editor.set_values({"annotation_col": saved["annotation_col"]})
        self._refresh_population_choices()

    def _refresh_population_choices(self, *_args):
        if self.context is None or self.context.adata is None:
            return
        column = self._param_editor.get_values().get("annotation_col", "")
        if column not in self.context.adata.obs:
            self._param_editor.set_choices("lineages", [])
            return
        counts = self.context.adata.obs[column].dropna().astype(str).value_counts()
        populations = [name for name in counts.index if name and name not in {"Unknown", "Not_in_population", "Not_in_lineage"}]
        saved = self.context.params.get(self._module_id, {})
        selected = saved.get("lineages", "") if saved.get("annotation_col", "cell_type") == column else ""
        if isinstance(selected, list):
            selected = ",".join(map(str, selected))
        if selected and selected not in populations:
            populations.append(selected)
        first = next((name for name in populations if counts.get(name, 0) >= 30), populations[0] if populations else "")
        self._param_editor.set_choices("lineages", populations, selected or first)

    def _subcluster_browser_options(self):
        from scatelier.engine.shared.annotation_state import cluster_basis
        population = self.get_params().get("lineages", "")
        records = self.context.adata.uns.get("scatelier_subclusters", {})
        match = next((record for record in records.values() if record.get("population") == population
                      and record.get("annotation_col") == self.get_params().get("annotation_col")), None)
        if not self.context.is_complete(self._module_id) or match is None:
            raise ValueError(t("Run the selected population before opening subcluster annotation."))
        key = match["cluster_key"]
        if key not in self.context.adata.obs or match.get("basis") != cluster_basis(self.context.adata, key):
            raise ValueError(t("Subcluster results are not current. Run the selected population again."))
        return {"cluster_key": key, "embedding_key": match["embedding_key"]}


class BatchPage(BasePage):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._mode_tabs = NoWheelTabBar()
        self._mode_tabs.setExpanding(False)
        self._mode_tabs.addTab(t("Correct"))
        self._mode_tabs.addTab(t("Assess"))
        self._views = [AnalysisPage("s07_batch"), AnalysisPage("s07_assess")]
        self._mode_stack = QStackedWidget()
        for page in self._views:
            self._mode_stack.addWidget(page)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.addWidget(self._mode_tabs)
        self._layout.addWidget(self._mode_stack)
        self._mode_tabs.currentChanged.connect(self._change_mode)
        fields = self._views[0]._param_editor._widgets
        fields["batch_enabled"].toggled.connect(self._update_skip)

    def _update_skip(self):
        self._sync_batch_options()
        window = self.window()
        if hasattr(window, "_get_current_page_key") and window._get_current_page_key() == "s07_batch":
            window._restore_progress_state()
            window._update_workflow_tip()

    def set_context_getter(self, getter):
        super().set_context_getter(getter)
        for page in self._views:
            page.set_context_getter(getter)

    def current_module_id(self):
        return self._views[self._mode_tabs.currentIndex()]._module_id

    @property
    def _module_id(self):
        return self.current_module_id()

    @property
    def _workspace(self):
        return self._views[self._mode_tabs.currentIndex()]._workspace

    @property
    def _param_editor(self):
        return self._workspace.param_editor

    @property
    def _fig_viewer(self):
        return self._workspace.figure_viewer

    @property
    def _restored_result(self):
        return getattr(self._views[self._mode_tabs.currentIndex()], "_restored_result", None)

    @_restored_result.setter
    def _restored_result(self, value):
        self._views[self._mode_tabs.currentIndex()]._restored_result = value

    def _change_mode(self, index):
        self._mode_stack.setCurrentIndex(index)
        self._update_skip()
        restore = getattr(self.window(), "_restore_page_result", None)
        if restore:
            restore("s07_batch")
        restore_progress = getattr(self.window(), "_restore_progress_state", None)
        if restore_progress:
            restore_progress()

    def get_params(self):
        return self._workspace.get_params()

    def set_results(self, result):
        self._workspace.set_results(result)

    def set_module_results(self, module_id, result):
        for page in self._views:
            if page._module_id == module_id:
                if self.context is not None:
                    page._param_editor.set_values(self.context.params.get(module_id, {}))
                page.set_results(result)
                page._restored_result = None
        self.refresh_data()

    def restore_context(self, context):
        for page in self._views:
            page._workspace.clear_results()
            page._restored_result = None
            page._param_editor.set_values({key: definition.default for key, definition in page._param_editor._defs.items()})
        correction = context.params.get("s07_batch", {})
        assessment = context.params.get("s07_assess", {})
        self._views[0]._param_editor.set_values(correction)
        self._views[1]._param_editor.set_values({"batch_key": correction.get("batch_key", "sample")})
        batch = context.adata.uns.get("scatelier_batch", {}) if context.adata is not None else {}
        if batch.get("correction_performed") and batch.get("batch_method") == "BBKNN":
            self._views[1]._param_editor.set_values({"after_rep": "neighbors"})
        self.refresh_data()
        self._views[0]._param_editor.set_values(correction)
        self._views[1]._param_editor.set_values(assessment)
        self._refresh_quality_fields()
        self._mode_tabs.blockSignals(True)
        self._mode_tabs.setCurrentIndex(0)
        self._mode_tabs.blockSignals(False)
        self._mode_stack.setCurrentIndex(0)

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        from scatelier.engine.shared.integration_quality import representation_keys
        data = self.context.adata
        columns = list(map(str, data.obs.columns))
        correction, assessment = [page._param_editor for page in self._views]
        correction.set_choices("batch_key", columns, "sample")
        selector = correction._widgets["batch_key"]
        if not selector.property("skipConnected"):
            selector.currentIndexChanged.connect(self._update_skip)
            selector.setProperty("skipConnected", True)
        assessment.set_choices("batch_key", columns, correction.get_values().get("batch_key", "sample"))
        assessment.set_choices("label_key", columns)
        representations = representation_keys(data)
        assessment.set_choices("before_rep", representations, "X_pca_batch" if "X_pca_batch" in representations else "X_pca")
        choices = list(representations)
        has_graph = "connectivities" in data.obsp
        if getattr(data, "isbacked", False) and "obsp" in data.file:
            has_graph = has_graph or "connectivities" in data.file["obsp"]
        if has_graph:
            choices.append("neighbors")
        default = "neighbors" if data.uns.get("scatelier_batch", {}).get("batch_method") == "BBKNN" else "X_harmony"
        assessment.set_choices("after_rep", choices, default)
        selector = assessment._widgets["after_rep"]
        if not selector.property("qualityConnected"):
            selector.currentIndexChanged.connect(self._refresh_quality_fields)
            selector.setProperty("qualityConnected", True)
        self._refresh_quality_fields()

    def _sync_batch_options(self):
        from scatelier.engine.shared.samples import missing_labels
        editor = self._views[0]._param_editor
        values = editor.get_values()
        key = values.get("batch_key")
        data = getattr(self.context, "adata", None)
        single = (data is not None and not getattr(data, "isbacked", False) and key in data.obs
                  and data.obs[key].nunique() == 1 and not missing_labels(data.obs[key]).any())
        for field in editor._defs:
            if field != "batch_key":
                editor.set_field_visible(field, not single and (field == "batch_enabled" or values["batch_enabled"]))

    def _refresh_quality_fields(self, *_args):
        self._sync_batch_options()
        editor = self._views[1]._param_editor
        graph = editor.get_values().get("after_rep") == "neighbors"
        editor.set_field_visible("before_graph", graph)
        editor.set_field_visible("quality_neighbors", not graph)

class DEGPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s13_deg", parent)
        self._design_status = QLabel("")
        self._design_status.setWordWrap(True)
        self._design_status.setTextFormat(Qt.PlainText)
        self._workspace.insert_before_figure(self._design_status)
        self._param_editor._widgets["test_method"].currentIndexChanged.connect(self.refresh_method)
        self._param_editor._widgets["test_method"].currentIndexChanged.connect(self._refresh_design)
        self._param_editor._widgets["paired_design"].toggled.connect(self._refresh_design)
        self.refresh_method()

    def refresh_method(self, *_args):
        composition = self.get_params().get("test_method") == "cell_proportions"
        for key in ("celltype_1", "celltype_2", "comparison_mode", "min_pct", "logfc_threshold", "min_pseudobulk_counts"):
            self._param_editor.set_field_visible(key, not composition)
        for key in ("permutation_resamples", "random_seed"):
            self._param_editor.set_field_visible(key, composition)

    def refresh_data(self):
        ctx = self.context
        if ctx is None or ctx.adata is None:
            return
        obs = ctx.adata.obs
        columns = list(map(str, obs.columns))
        preferred = {
            "group_col": ("group", "condition", "tissue_region"),
            "celltype_col": ("cell_type", "lineage_final", "annotation"),
            "replicate_col": (),
        }
        for key, candidates in preferred.items():
            value = next((column for column in candidates if column in columns), "")
            self._param_editor.set_choices(key, columns, value)
            widget = self._param_editor._widgets[key]
            if not widget.property("studyConnected"):
                widget.currentIndexChanged.connect(self._refresh_comparisons)
                widget.setProperty("studyConnected", True)
        self._refresh_comparisons()

    def _refresh_comparisons(self):
        self.refresh_method()
        ctx = self.context
        if ctx is None or ctx.adata is None:
            return
        obs = ctx.adata.obs
        params = self.get_params()
        group_col, celltype_col = params.get("group_col"), params.get("celltype_col")
        for column, keys in ((group_col, ("group_1", "group_2")), (celltype_col, ("celltype_1", "celltype_2"))):
            if column in obs:
                values = sorted(obs[column].dropna().astype(str).unique())
                for key in keys:
                    self._param_editor.set_choices(key, values)
                    widget = self._param_editor._widgets[key]
                    if key.startswith("group_") and not widget.property("reviewConnected"):
                        widget.currentIndexChanged.connect(self._refresh_design)
                        widget.setProperty("reviewConnected", True)
        self._refresh_design()

    def _refresh_design(self, *_args):
        ctx = self.context
        if ctx is None or ctx.adata is None:
            return
        obs, params = ctx.adata.obs, self.get_params()
        group_col = params.get("group_col")
        replicate = params.get("replicate_col")
        if replicate in obs and group_col in obs:
            from scatelier.engine.shared.decision_review import plan_warnings
            counts = obs.groupby(group_col, observed=True)[replicate].nunique()
            info = t("Biological replicates per condition") + ": " + "; ".join(
                f"{key}: {value}" for key, value in counts.head(6).items())
            if len(counts) > 6:
                info += " ..."
            issues = plan_warnings(ctx.adata, "s13_deg", params)
            self._design_status.setText("\n".join([info, *issues[:1]]))
        else:
            self._design_status.setText(t("Biological replicate column not selected."))


class ModuleScorePage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s11_modules", parent)
        note = QLabel(t("Built-in sets span tissues. For PBMC, choose a relevant GMT and review gene matches."))
        note.setWordWrap(True)
        note.setObjectName("subtitle")
        self._param_editor._layout.addRow(note)
        self._param_editor._widgets["score_method"].currentIndexChanged.connect(self.refresh_method)
        self.refresh_method()

    def refresh_method(self, *_args):
        aucell = self.get_params().get("score_method", "scanpy") == "aucell"
        self._param_editor.set_field_visible("n_bins", not aucell)
        self._param_editor.set_field_visible("random_seed", not aucell)
        self._param_editor.set_field_visible("aucell_top_fraction", aucell)

class GSEAPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s14_gsea", parent, scrollable=True)

    def set_results(self, result):
        super().set_results(result)
        self._fig_viewer.setMinimumHeight(180)

class TrajectoryPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s16_trajectory", parent, scrollable=True)
        for key in ("annotation_col", "cell_type_subset", "root_celltype", "paga_groups", "representation", "root_group_col"):
            self._param_editor.set_choices(key, [])
        self._param_editor._widgets["method"].currentIndexChanged.connect(self.refresh_method)
        self._param_editor._widgets["annotation_col"].currentIndexChanged.connect(self._refresh_population_choices)
        self._param_editor._widgets["cell_type_subset"].currentIndexChanged.connect(self._refresh_root_choices)
        self._param_editor._widgets["root_group_col"].currentIndexChanged.connect(self._refresh_root_choices)
        self.refresh_method()

    def set_results(self, result):
        super().set_results(result)
        self._fig_viewer.setMinimumHeight(180)

    def refresh_method(self, *_args):
        dpt = self.get_params().get("method") == "DPT"
        for key in ("root_celltype", "root_cell_id", "root_group_col", "n_genes_trend"):
            self._param_editor.set_field_visible(key, dpt)
        self._param_editor.set_field_visible("paga_groups", not dpt)

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        data = self.context.adata
        columns = [str(key) for key in data.obs if (str(key) in {"cell_type", "lineage_final", "annotation", "scatelier_cell_type", "leiden", "cell_type_fine"}
                   or str(key).startswith(("leiden_sub_", "scatelier_cell_type__")))]
        columns.extend(str(key) for key in data.obs if str(key) not in columns
                       and data.obs[key].dtype.kind in "OUS" and data.obs[key].nunique() <= 500)
        saved = self.context.params.get(self._module_id, {})
        for key in ("annotation_col", "paga_groups"):
            value = saved.get(key) or ("leiden" if key == "paga_groups" and "leiden" in columns else columns[0] if columns else "")
            self._param_editor.set_choices(key, columns, value)
        self._param_editor.set_choices("representation", ["auto", *[key for key in ("X_harmony", "X_pca_batch", "X_pca") if key in data.obsm]], "auto")
        self._param_editor.set_choices("root_group_col", columns, saved.get("root_group_col", ""))
        self._refresh_population_choices()
        self.refresh_method()

    def _refresh_population_choices(self, *_args):
        if self.context is None or self.context.adata is None:
            return
        column = self.get_params().get("annotation_col")
        populations = sorted(self.context.adata.obs[column].dropna().astype(str).unique()) if column in self.context.adata.obs else []
        saved = self.context.params.get(self._module_id, {})
        selected = saved.get("cell_type_subset", "") if saved.get("annotation_col", "cell_type") == column else ""
        if isinstance(selected, (list, tuple)):
            selected = ",".join(selected)
        if selected and selected not in populations:
            populations.append(selected)
        self._param_editor.set_choices("cell_type_subset", populations, selected)
        self._param_editor._widgets["cell_type_subset"].setItemText(0, t("All cells"))
        self._refresh_root_choices()

    def _refresh_root_choices(self, *_args):
        if self.context is None or self.context.adata is None:
            return
        from scatelier.engine.modules.s16_trajectory import S18Trajectory
        params = self.get_params()
        column, subset = params.get("annotation_col"), params.get("cell_type_subset")
        if column not in self.context.adata.obs:
            self._param_editor.set_choices("root_celltype", [])
            return
        labels = self.context.adata.obs[column].dropna().astype(str)
        selected = [subset] if subset in set(labels) else S18Trajectory._parse_label_list(subset)
        if selected:
            labels = labels[labels.isin(selected)]
        root_column = params.get("root_group_col") or column
        if root_column in self.context.adata.obs:
            labels = self.context.adata.obs.loc[labels.index, root_column].dropna().astype(str)
        else:
            labels = labels.iloc[:0]
        saved = self.context.params.get(self._module_id, {})
        root = saved.get("root_celltype", "") if saved.get("annotation_col", "cell_type") == column else ""
        self._param_editor.set_choices("root_celltype", sorted(labels.unique()), root)

class CellChatPage(AnalysisPage):
    def __init__(self, parent=None):
        super().__init__("s17_cellchat", parent, scrollable=True)
        self._figure_selector = NoWheelComboBox()
        self._figure_selector.setMaximumWidth(220)
        self._figure_selector.setMinimumWidth(122)
        self._figure_selector.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._figure_selector.setToolTip(t("Result figure"))
        self._figure_selector.hide()
        self._fig_viewer._toolbar.addWidget(self._figure_selector)
        self._figure_selector.currentIndexChanged.connect(self._show_selected_figure)
        self._figure_context = None
        for key in ("celltype_col", "focus_celltype", "block_col"):
            self._param_editor.set_choices(key, [])
        self._param_editor._widgets["celltype_col"].currentIndexChanged.connect(self._refresh_focus)
        self._param_editor._widgets["min_cells_per_group"].valueChanged.connect(self._refresh_focus)

    def set_results(self, result):
        super().set_results(result)
        from pathlib import Path
        artifacts = getattr(result, "artifacts", {}) or {}
        paths = self._workspace._figure_paths(artifacts)
        self._figure_selector.blockSignals(True)
        self._figure_selector.clear()
        for path in paths:
            stem = Path(path).stem
            backend = "CellChat R" if stem.startswith("CellChat") else "LIANA consensus" if stem.startswith("LIANA") else "Python LR permutation" if stem.startswith("LR_") else stem
            suffix = stem.rsplit("_", 1)[-1]
            number = int(suffix) if suffix.isdigit() else 1
            self._figure_selector.addItem(t(backend) + " / " + str(number), path)
        index = next((i for prefix in ("CellChat", "LIANA") for i, path in enumerate(paths) if Path(path).stem.startswith(prefix)), 0)
        self._figure_selector.setCurrentIndex(index if paths else -1)
        self._figure_selector.blockSignals(False)
        self._figure_selector.setVisible(len(paths) > 1)
        if paths:
            self._show_selected_figure()
        self._fig_viewer.setMinimumHeight(304)

    def _show_selected_figure(self, *_args):
        path = self._figure_selector.currentData()
        if path and self._workspace._preview_first_figure([path]):
            self._workspace.status_label.hide()
            self._fig_viewer.show()
        elif path:
            self._fig_viewer.clear()
            self._workspace.status_label.setText(t("Selected figure is unavailable."))
            self._workspace.status_label.show()

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        if self._figure_context is not self.context:
            self._figure_context = self.context
            self._figure_selector.blockSignals(True)
            self._figure_selector.clear()
            self._figure_selector.hide()
            self._figure_selector.blockSignals(False)
        obs = self.context.adata.obs
        columns = [str(key) for key in obs if obs[key].dtype.kind in "OUS"]
        preferred = next((key for key in ("scatelier_cell_type", "cell_type", "lineage_final", "annotation") if key in columns), "")
        saved = self.context.params.get(self._module_id, {})
        self._param_editor.set_choices("celltype_col", columns, saved.get("celltype_col", preferred))
        self._param_editor.set_choices("block_col", columns, saved.get("block_col", ""))
        self._param_editor._widgets["block_col"].setItemText(0, t("Pooled labels"))
        self._refresh_focus()

    def _refresh_focus(self, *_args):
        if self.context is None or self.context.adata is None:
            return
        params, obs = self.get_params(), self.context.adata.obs
        column = params.get("celltype_col")
        choices = []
        if column in obs:
            values = obs[column].astype("string").fillna("").str.strip()
            counts = values.value_counts()
            excluded = {"", "unknown", "unassigned", "unresolved", "not_in_population", "not_in_lineage"}
            choices = sorted(label for label in counts.index if counts[label] >= params.get("min_cells_per_group", 10) and label.casefold() not in excluded)
        saved = self.context.params.get(self._module_id, {})
        selected = saved.get("focus_celltype", "") if saved.get("celltype_col", "cell_type") == column else ""
        self._param_editor.set_choices("focus_celltype", choices, selected)
        self._param_editor._widgets["focus_celltype"].setItemText(0, t("All retained groups"))


class KNKPage(AnalysisPage):
    """Reviewed population and targets first; network settings remain collapsed."""

    def __init__(self, parent=None):
        super().__init__("s18_knk", parent, scrollable=True)
        self._figure_context = None
        self._figure_selector = NoWheelComboBox()
        self._figure_selector.setMaximumWidth(220)
        self._figure_selector.setMinimumWidth(122)
        self._figure_selector.setSizeAdjustPolicy(NoWheelComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._figure_selector.setToolTip(t("Result figure"))
        self._figure_selector.hide()
        self._fig_viewer._toolbar.addWidget(self._figure_selector)
        self._figure_selector.currentIndexChanged.connect(self._show_selected_figure)
        for key in ("annotation_col", "population"):
            self._param_editor.set_choices(key, [])
        self._param_editor._widgets["annotation_col"].currentIndexChanged.connect(self._refresh_populations)

    def refresh_data(self):
        if self.context is None or self.context.adata is None:
            return
        if self._figure_context is not self.context:
            self._figure_context = self.context
            self._figure_selector.blockSignals(True)
            self._figure_selector.clear()
            self._figure_selector.hide()
            self._figure_selector.blockSignals(False)
        columns = [str(key) for key in self.context.adata.obs if self.context.adata.obs[key].dtype.kind in "OUS"]
        saved = self.context.params.get(self._module_id, {})
        preferred = next((key for key in ("scatelier_cell_type", "cell_type", "lineage_final", "annotation") if key in columns), "")
        self._param_editor.set_choices("annotation_col", columns, saved.get("annotation_col", preferred))
        self._param_editor._widgets["annotation_col"].setItemText(0, t("Input is already one population"))
        self._refresh_populations()

    def _refresh_populations(self, *_args):
        if self.context is None or self.context.adata is None:
            return
        column = self.get_params().get("annotation_col", "")
        obs = self.context.adata.obs
        counts = obs[column].astype("string").dropna().value_counts() if column in obs else {}
        excluded = {"", "unknown", "unassigned", "unresolved", "not_in_population", "not_in_lineage"}
        choices = sorted(value for value in counts.keys() if counts[value] >= 20 and value.casefold() not in excluded)
        saved = self.context.params.get(self._module_id, {})
        selected = saved.get("population", "") if saved.get("annotation_col", "") == column else ""
        self._param_editor.set_choices("population", choices, selected)
        self._param_editor._widgets["population"].setItemText(0, t("Choose a population") if column else t("All input cells"))
        self._param_editor._widgets["population"].setEnabled(bool(column))

    def set_results(self, result):
        super().set_results(result)
        from pathlib import Path
        paths = self._workspace._figure_paths(getattr(result, "artifacts", {}) or {})
        labels = (getattr(result, "artifacts", {}) or {}).get("figure_labels", {})
        self._figure_selector.blockSignals(True)
        self._figure_selector.clear()
        for path in paths:
            stem = Path(path).stem
            label = t("Independent KO overlap") if stem == "independent_ko_overlap" else stem.removeprefix("perturbation_")
            self._figure_selector.addItem(t(labels.get(path, label)), path)
        self._figure_selector.blockSignals(False)
        self._figure_selector.setVisible(len(paths) > 1)
        self._show_selected_figure()
        self._fig_viewer.setMinimumHeight(304)

    def _show_selected_figure(self, *_args):
        path = self._figure_selector.currentData()
        if path and self._workspace._preview_first_figure([path]):
            self._workspace.status_label.hide()
            self._fig_viewer.show()
        elif path:
            self._fig_viewer.clear()
            self._workspace.status_label.setText(t("Selected figure is unavailable."))
            self._workspace.status_label.show()


class ExportPage(AnalysisPage):
    """Export results with the shared parameter/help workspace."""

    def __init__(self, parent=None):
        super().__init__("s19_export", parent)
