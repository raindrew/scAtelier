"""scAtelier's project-centered desktop workspace."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from PySide6.QtCore import Qt, Signal, Slot, QTimer, QUrl, QStandardPaths
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QTreeWidget, QTreeWidgetItem, QStackedWidget,
    QStatusBar, QLabel, QSizePolicy, QMessageBox, QFileDialog,
    QLineEdit, QToolButton, QInputDialog,
)

from scatelier.engine.context import AnalysisContext
from scatelier.engine.preflight import check_module_ready, validate_module_params
from scatelier.engine.registry import list_modules, get_module, load_builtin_modules
from scatelier.engine.shared.i18n import t, get_language
from scatelier.gui.workers import AgentPlanWorker, DemoWorker, PipelineWorker, BranchWorker, SoupXSetupWorker
from scatelier.gui.guidance import continuation
from scatelier.gui.widgets.progress_panel import ProgressPanel
from scatelier.gui.widgets.log_viewer import LogViewer
from scatelier.gui.appearance import DisplayPreferences, GlassSurface, WorkspaceBackground, system_display_preferences
from scatelier.gui.widgets.chrome import NavigationDelegate, icon, tool


# Logical analysis order (not alphabetical)
CATEGORY_ORDER = [
    "io", "preprocessing", "integration", "clustering",
    "annotation", "subcluster", "deg",
    "trajectory", "communication", "regulatory", "export",
]

NAVIGATION_LABELS = {
    "s01_load": "Project Setup", "s02_qc": "Quality Control", "s03_doublets": "Doublets",
    "s04_filter": "Filter Cells", "s05_normalize": "Normalize", "s06_cell_cycle": "Cell Cycle",
    "s07_batch": "Batch Correction", "s08_clustering": "Cluster & Embed", "s09_markers": "Find Markers",
    "s10_annotation": "Cell Types", "s11_modules": "Gene Scores", "s12_subcluster": "Subclusters",
    "s13_deg": "Compare Groups", "s14_gsea": "Pathways", "s15_genepanel": "Gene Expression",
    "s16_trajectory": "Trajectory", "s17_cellchat": "Communication", "s18_knk": "Virtual Knockout",
    "s19_export": "Export Results",
}

def _build_pages_from_modules():
    """Dynamically generate page registry, ordered by analysis logic flow."""
    pages = [("home", t("Home"), None)]

    from scatelier.engine.registry import load_builtin_modules
    load_builtin_modules()
    added = set()

    # Process categories in logical order
    for cat in CATEGORY_ORDER:
        modules = list_modules(cat)
        # Sort modules within category by their module_id
        for m in sorted(modules, key=lambda x: x.module_id):
            if getattr(m, "gui_hidden", False):
                continue
            if m.module_id not in added:
                if cat == "io":
                    pages.append(("setup", t("Project Setup"), m.module_id))
                else:
                    pages.append((m.module_id, t(NAVIGATION_LABELS.get(m.module_id, m.name)), m.module_id))
                added.add(m.module_id)

    # Cell exploration belongs inside annotation/subclusters, not a separate step.

    # Remove LLM Analysis from sidebar (it's a tool, not a pipeline step)
    pages = [(k, d, m) for k, d, m in pages if k != "s20_llm"]

    return pages


# Build pages dynamically at import time
PAGES = _build_pages_from_modules()


class MainWindow(QMainWindow):
    """scAtelier main application window."""

    # Signals
    project_loaded = Signal(object)  # AnalysisContext
    step_requested = Signal(str)     # module_id

    def __init__(self):
        super().__init__()
        load_builtin_modules()
        self._page_specs = _build_pages_from_modules()
        self._context: Optional[AnalysisContext] = None
        self._worker: Optional[PipelineWorker] = None
        self._demo_worker = None
        self._agent_plan_worker: Optional[AgentPlanWorker] = None
        self._soupx_setup: Optional[SoupXSetupWorker] = None
        self._pages: dict[str, QWidget] = {}
        self._settings_origin = None
        self.setAcceptDrops(True)
        self._log_messages: list[str] = []
        self._llm_bridge = None
        self._llm_bridge_signature = None
        self._llm_thread = None
        from scatelier.engine.shared.i18n import load_config
        system = system_display_preferences()
        self._display_preferences = DisplayPreferences(
            reduce_transparency=system.reduce_transparency or bool(load_config().get("reduce_transparency", False)),
            increase_contrast=system.increase_contrast)

        self.setWindowTitle("scAtelier")
        available = self.screen().availableGeometry()
        width = min(1440, max(640, available.width() - 32))
        height = min(900, max(480, available.height() - 68))
        self.setMinimumSize(min(960, width), min(640, height))
        self.resize(width, height)

        self._show_params = True
        self._setup_statusbar()
        self._setup_ui()
        self._setup_menu()
        self._apply_style()
        self._refresh_project_home()
        self._update_workflow_tip()

    # ================================================================
    # UI Setup
    # ================================================================

    def _setup_ui(self):
        from scatelier.gui.widgets.llm_panel import LLMPanel

        central = WorkspaceBackground()
        self.setCentralWidget(central)
        layout = QHBoxLayout(central)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(12)
        self._sidebar = GlassSurface()
        self._sidebar.setObjectName("sidebar")
        sidebar = QVBoxLayout(self._sidebar)
        sidebar.setContentsMargins(9, 12, 9, 10)
        sidebar.setSpacing(6)
        brand = QHBoxLayout()
        brand.setContentsMargins(8, 0, 0, 0)
        mark = QLabel()
        mark.setPixmap(icon("ChartScatter", "#0469c9").pixmap(25, 25))
        title = QLabel("scAtelier")
        title.setObjectName("app_title")
        brand.addWidget(mark)
        brand.addWidget(title, 1)
        sidebar.addLayout(brand)
        self._nav_tree = QTreeWidget()
        self._nav_tree.setHeaderHidden(True)
        self._nav_tree.setRootIsDecorated(False)
        self._nav_tree.setIndentation(0)
        self._nav_tree.setMouseTracking(True)
        self._nav_tree.setVerticalScrollMode(QTreeWidget.ScrollPerPixel)
        self._nav_tree.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._nav_tree.setObjectName("nav_tree")
        self._nav_delegate = NavigationDelegate(self._nav_tree)
        self._nav_tree.setItemDelegate(self._nav_delegate)
        for key, caption, module in self._page_specs:
            item = QTreeWidgetItem([caption])
            item.setData(0, Qt.UserRole, key)
            item.setToolTip(0, t(get_module(module).name) if module else caption)
            self._nav_tree.addTopLevelItem(item)
        sidebar.addWidget(self._nav_tree, 1)
        layout.addWidget(self._sidebar)
        right = QVBoxLayout()
        right.setSpacing(11)
        layout.addLayout(right, 1)

        self._toolbar = GlassSurface()
        bar = QHBoxLayout(self._toolbar)
        bar.setContentsMargins(12, 8, 12, 8)
        bar.setSpacing(9)
        self._nav_btn = tool("PanelLeft", "Show navigation", True)
        self._nav_btn.toggled.connect(self._sidebar.setVisible)
        bar.addWidget(self._nav_btn)
        self._project_title = QLabel()
        self._project_title.setTextFormat(Qt.PlainText)
        self._project_title.setObjectName("project_title")
        self._project_title.setMaximumWidth(186)
        bar.addWidget(self._project_title)
        self._branch_name = QToolButton()
        self._branch_name.setAutoRaise(True)
        self._branch_name.setIcon(icon("GitBranch"))
        self._branch_name.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._branch_name.clicked.connect(self._show_branches)
        self._branch_name.setObjectName("subtitle")
        self._branch_name.setMaximumWidth(128)
        bar.addWidget(self._branch_name)
        bar.addStretch()
        self._gene_search = QLineEdit()
        self._gene_search.setObjectName("search")
        self._gene_search.setClearButtonEnabled(True)
        self._gene_search.setPlaceholderText(t("Search gene"))
        self._gene_search.setAccessibleName(t("Search gene"))
        self._gene_search.addAction(icon("Search"), QLineEdit.LeadingPosition)
        self._gene_search.setFixedHeight(34)
        self._gene_search.setMaximumWidth(320)
        self._gene_search.setMinimumWidth(152)
        self._gene_search.returnPressed.connect(self._search_gene)
        self._gene_delay = QTimer(self, interval=320, singleShot=True)
        self._gene_delay.timeout.connect(self._search_gene)
        self._gene_search.textChanged.connect(self._queue_gene)
        bar.addWidget(self._gene_search, 3)
        bar.addStretch()
        self._assistant_btn = tool("Sparkles", "AI Assistant (experimental)", False)
        self._settings_btn = tool("Settings2", "Settings")
        self._settings_btn.clicked.connect(self._open_settings)
        self._inspector_btn = tool("PanelRight", "Show parameters", True)
        for button in (self._settings_btn, self._assistant_btn, self._inspector_btn):
            bar.addWidget(button)
        right.addWidget(self._toolbar)

        body = QHBoxLayout()
        body.setSpacing(12)
        right.addLayout(body, 1)
        paper = QWidget()
        paper.setAttribute(Qt.WA_StyledBackground)
        paper.setObjectName("content")
        content = QVBoxLayout(paper)
        content.setContentsMargins(20, 17, 20, 14)
        content.setSpacing(6)
        self._page_title = QLabel(t("Home"))
        self._page_title.setObjectName("page_title")
        self._workflow_tip = QLabel()
        self._workflow_tip.setObjectName("workflow_tip")
        self._workflow_tip.setWordWrap(True)
        heading = QHBoxLayout()
        heading.addWidget(self._page_title, 1)
        self._continue_btn = QToolButton()
        self._continue_btn.setObjectName("disclosure")
        self._continue_btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self._continue_btn.clicked.connect(self._continue_project)
        self._continue_btn.hide()
        heading.addWidget(self._continue_btn)
        content.addLayout(heading)
        content.addWidget(self._workflow_tip)
        self._stack = QStackedWidget()
        self._stack.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        content.addWidget(self._stack, 1)
        self._log_viewer = LogViewer()
        self._log_viewer.setMaximumHeight(108)
        self._log_viewer.hide()
        content.addWidget(self._log_viewer)
        body.addWidget(paper, 1)

        self._inspector = GlassSurface()
        self._inspector.setObjectName("inspector")
        panel = QVBoxLayout(self._inspector)
        panel.setContentsMargins(14, 15, 14, 12)
        inspector_title = QHBoxLayout()
        sliders = QLabel()
        sliders.setPixmap(icon("SlidersHorizontal").pixmap(17, 17))
        inspector_title.addWidget(sliders)
        label = QLabel(t("Analysis parameters"))
        label.setObjectName("inspector_title")
        label.setMinimumHeight(max(26, label.fontMetrics().height() + 6))
        inspector_title.addWidget(label, 1)
        panel.addLayout(inspector_title)
        self._forms = QStackedWidget()
        self._forms.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        panel.addWidget(self._forms, 1)
        body.addWidget(self._inspector)
        self._llm_panel = LLMPanel()
        self._llm_panel.message_sent.connect(self._on_llm_message)
        self._llm_panel.explain_requested.connect(self._explain_current)
        self._llm_panel.visibility_changed.connect(self._sync_assistant)
        self._llm_panel.hide()
        body.addWidget(self._llm_panel)

        for key, display_name, _module_id in self._page_specs:
            self._add_page(key, display_name)
        self._pages["home"]._llm_provider.currentTextChanged.connect(self._reset_assistant)
        self._pages["home"]._model_name.textChanged.connect(self._reset_assistant)
        self._pages["home"]._api_key.textChanged.connect(self._reset_assistant)
        self._pages["home"]._test_model.clicked.connect(self._test_connection)
        self._progress_panel = ProgressPanel()
        self._progress_panel.run_clicked.connect(self._on_run_step)
        self._progress_panel.stop_clicked.connect(self._on_stop)
        right.addWidget(self._progress_panel)
        self._assistant_btn.toggled.connect(self._llm_panel.setVisible)
        self._inspector_btn.clicked.connect(self._toggle_inspector)
        self._nav_tree.currentItemChanged.connect(self._on_nav_changed)
        self._nav_tree.setCurrentItem(self._nav_tree.topLevelItem(0))

    def _sync_assistant(self, visible):
        self._assistant_btn.setChecked(visible)
        self._sync_inspector()
        if visible and not self.operation_in_progress():
            self._preview_insight()

    def _preview_insight(self):
        if self._context is not None and self._llm_panel.isVisible():
            from scatelier.engine.shared.project_insights import project_insights
            insights = project_insights(self._context)
            if insights:
                self._llm_panel.preview_insight(insights[0].render())

    def _toggle_inspector(self, visible):
        if visible:
            self._llm_panel.hide()
        self._show_params = visible
        self._sync_inspector()

    def _sync_inspector(self, *_):
        page = self._pages.get(self._get_current_page_key())
        form = getattr(page, "_param_editor", None)
        if form is not None and form is not self._forms.currentWidget():
            self._forms.setCurrentWidget(form)
            if hasattr(form, "verticalScrollBar"):
                form.verticalScrollBar().setValue(0)
        show = form is not None and self._show_params and self._llm_panel.isHidden()
        self._inspector_btn.setEnabled(form is not None)
        title = t("Hide parameters" if show else "Show parameters") if form is not None else t("Parameters are available on analysis pages")
        self._inspector_btn.setToolTip(title)
        self._inspector_btn.setAccessibleName(title)
        self._inspector_btn.setChecked(show)
        self._inspector.setVisible(show)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not hasattr(self, "_inspector"):
            return
        width = self.width()
        self._sidebar.setFixedWidth(204 if width < 1160 else 218)
        self._inspector.setFixedWidth(max(266, min(318, width // 4)))
        self._llm_panel.setFixedWidth(max(300, min(380, width // 3)))
        rows = self._nav_tree.topLevelItemCount()
        height = (self.height() - self.menuBar().height() - 122 - 23 * len(self._nav_delegate.GROUPS)) // max(1, rows)
        self._nav_delegate.row_height = max(24, min(36, height))
        self._nav_tree.doItemsLayout()

    def _queue_gene(self, query):
        self._gene_delay.stop()
        page = self._pages["s08_clustering"]
        if not query.strip():
            page.clear_search()
        elif self._get_current_page_key() == "s08_clustering" and not self._active_workers():
            if page.reading_gene():
                page.map_view.cancel_read()
            self._gene_delay.start()

    def _search_gene(self):
        self._gene_delay.stop()
        if self._active_workers() or not self._gene_search.text().strip():
            return
        text = self._gene_search.text()
        self._navigate_to_page("s08_clustering")
        self._pages["s08_clustering"].search_gene(text)
        self._gene_search.setText(text)
        self._gene_delay.stop()

    def _add_page(self, key, display_name):
        page = self._create_page(key, display_name)
        self._pages[key] = page
        self._stack.addWidget(page)
        for view in getattr(page, "_views", [page]):
            if hasattr(view, "_param_editor"):
                self._forms.addWidget(view._param_editor)
        if hasattr(page, "_mode_tabs"):
            page._mode_tabs.currentChanged.connect(self._sync_inspector)
        if key == "s08_clustering":
            page.embedding_reset.connect(self._gene_search.clear)
        if key == "s04_filter":
            page._param_editor._widgets["filter_doublets"].toggled.connect(
                lambda: self._update_workflow_tip() if self._get_current_page_key() == key else None)

    def _create_page(self, page_key: str, title: str) -> QWidget:
        """Create a placeholder page widget."""
        from scatelier.gui.pages import (
            HomePage, SetupPage, QCPage, FilterPage, ClusterPage, AnnotationPage,
            SubclusterPage, BatchPage, DEGPage, GSEAPage, TrajectoryPage,
            CellChatPage, KNKPage, ExportPage, AnalysisPage, ModuleScorePage,
        )

        page_map = {
            "home": HomePage,
            "setup": SetupPage,
            "s02_qc": QCPage,
            "s04_filter": FilterPage,
            "s08_clustering": ClusterPage,
            "s10_annotation": AnnotationPage,
            "s12_subcluster": SubclusterPage,
            "s07_batch": BatchPage,
            "s13_deg": DEGPage,
            "s11_modules": ModuleScorePage,
            "s14_gsea": GSEAPage,
            "s16_trajectory": TrajectoryPage,
            "s17_cellchat": CellChatPage,
            "s18_knk": KNKPage,
            "s19_export": ExportPage,
        }

        page_cls = page_map.get(page_key)
        if page_cls:
            page = page_cls()
        elif page_key.startswith("s"):
            # Generic analysis page for modules without a dedicated UI
            page = AnalysisPage(page_key)
        else:
            return QWidget()
        page.set_context_getter(lambda: self._context)
        return page

    # ================================================================
    # Menu & Toolbar
    # ================================================================

    def _open_settings(self):
        key = self._get_current_page_key()
        if key and key != "home":
            self._settings_origin = key
        self._navigate_to_page("home")
        home = self._pages["home"]
        home._back_btn.setVisible(bool(self._settings_origin))
        home._settings_toggle.setChecked(True)
        home.reveal_settings()

    def _return_from_settings(self):
        if self._settings_origin:
            self._pages["home"]._settings_toggle.setChecked(False)
            self._navigate_to_page(self._settings_origin)

    def _setup_menu(self):
        menubar = self.menuBar()

        # File menu
        file_menu = menubar.addMenu(t("&File"))
        file_menu.addAction(t("&New Project"), self._on_new_project, "Ctrl+N")
        file_menu.addAction(t("&Open Project..."), self._on_open_project, "Ctrl+O")
        file_menu.addAction(t("&Save Project"), self._on_save_project, "Ctrl+S")
        self._close_project_action = file_menu.addAction(t("&Close Project"), self._on_close_project, "Ctrl+W")
        file_menu.addSeparator()
        file_menu.addAction(t("E&xit"), self.close, "Ctrl+Q")

        # Analysis menu
        analysis_menu = menubar.addMenu(t("&Analysis"))
        analysis_menu.addAction(t("&Run Current Step"), self._on_run_step, "Ctrl+R")
        analysis_menu.addAction(t("&Stop"), self._on_stop, "Ctrl+.")

        view_menu = menubar.addMenu(t("&View"))
        view_menu.addAction(t("Settings"), self._open_settings)
        self._reduce_transparency_action = view_menu.addAction(t("Reduce Transparency"))
        self._reduce_transparency_action.setCheckable(True)
        self._reduce_transparency_action.setChecked(self._display_preferences.reduce_transparency)
        system = system_display_preferences()
        if system.reduce_transparency or system.increase_contrast:
            self._reduce_transparency_action.setChecked(True)
            self._reduce_transparency_action.setEnabled(False)
        self._reduce_transparency_action.toggled.connect(self._set_reduced_transparency)

        # Help menu
        help_menu = menubar.addMenu(t("&Help"))
        help_menu.addAction(t("&About"), self._on_about)
        help_menu.addAction(t("Open-Source Acknowledgements"), self._on_acknowledgements)

    def _setup_statusbar(self):
        self._status_bar = QStatusBar()
        self.setStatusBar(self._status_bar)
        self._status_label = QLabel(t("Ready"))
        self._status_bar.addWidget(self._status_label)
        self._status_bar.setSizeGripEnabled(False)
        self._status_bar.hide()
        self._status_bar.messageChanged.connect(self._show_notice)

    def _show_notice(self, text):
        # A transient status bar would move Run between a mouse press and release.
        panel = getattr(self, "_progress_panel", None)
        inline = panel is not None and not panel.isHidden()
        self._status_bar.setVisible(bool(text) and not inline)
        if panel is not None:
            panel.show_notice(text if inline else "")

    def _notify(self, text):
        self._status_label.setText(text)
        self._status_bar.showMessage(text, 3000)

    def _active_workers(self, include_llm=False):
        setup = self._pages.get("setup")
        workers = [self._worker, self._agent_plan_worker, self._soupx_setup, self._demo_worker,
                   getattr(setup, "_load_worker", None), getattr(self, "_branch_worker", None)]
        if include_llm:
            workers.append(self._llm_thread)
        return [worker for worker in workers if worker is not None and worker.isRunning()]

    def closeEvent(self, event):
        workers = self._active_workers(include_llm=True)
        browsers = [getattr(page, "_cell_explorer_widget", None) for page in self._pages.values()]
        cluster = self._pages["s08_clustering"]
        self._gene_delay.stop()
        reading = cluster.reading_gene() or any(browser is not None and browser._gene_job is not None for browser in browsers)
        if workers or reading:
            event.ignore()
            for worker in workers:
                if hasattr(worker, "request_stop"):
                    worker.request_stop()
            for browser in browsers:
                if browser is not None:
                    browser._pending_gene = None
                    browser._current_gene = ""
                    browser._gene_search_timer.stop()
            if cluster.reading_gene():
                cluster.map_view.cancel_read()
            self._notify(t("Finishing the current operation and saving before closing..."))
            if not hasattr(self, "_close_timer"):
                self._close_timer = QTimer(self)
                self._close_timer.setSingleShot(True)
                self._close_timer.timeout.connect(self.close)
            self._close_timer.start(100)
            return
        super().closeEvent(event)

    # ================================================================
    # Appearance
    # ================================================================

    def _apply_style(self):
        from scatelier.gui.appearance import apply_appearance
        apply_appearance(self, self._display_preferences)

    def _set_reduced_transparency(self, enabled):
        from scatelier.engine.shared.i18n import load_config, save_config
        system = system_display_preferences()
        self._display_preferences = DisplayPreferences(
            reduce_transparency=bool(enabled) or system.reduce_transparency,
            increase_contrast=system.increase_contrast)
        self._apply_style()
        settings = load_config()
        settings["reduce_transparency"] = bool(enabled)
        save_config(settings)

    # ================================================================
    # Navigation
    # ================================================================

    def _on_nav_changed(self, current, previous):
        if not current:
            return
        page_key = current.data(0, Qt.UserRole)
        if page_key in self._pages:
            self._gene_delay.stop()
            if page_key != "home":
                if self._settings_origin == "s08_clustering" and page_key != self._settings_origin:
                    self._gene_search.clear()
                self._settings_origin = None
                self._pages["home"]._back_btn.hide()
            if previous and previous.data(0, Qt.UserRole) == "s08_clustering" and not self._settings_origin:
                self._gene_search.clear()
            self._stack.setCurrentWidget(self._pages[page_key])
            self._restore_page_result(page_key)
            if page_key == "s08_clustering":
                self._pages[page_key].refresh_embedding()
            # Update page title
            for pg_key, display_name, _mid in self._page_specs:
                if pg_key == page_key:
                    self._page_title.setText(display_name)
                    break
            # Show progress controls only for pages whose key is an executable module id.
            # Project Setup is backed by s01_load but uses its own Load Data button.
            is_analysis = self._module_id_for_page_key(page_key) is not None
            self._progress_panel.setVisible(is_analysis)
            self._show_notice(self._status_bar.currentMessage())
            self._sync_inspector()
            worker_running = bool(self._worker and self._worker.isRunning())
            plan_running = bool(self._agent_plan_worker and self._agent_plan_worker.isRunning())
            self._log_viewer.setVisible(is_analysis and (worker_running or plan_running))
            if not (worker_running or plan_running):
                self._restore_progress_state()
            self._update_workflow_tip()

    def _restore_progress_state(self):
        if self._active_workers():
            return
        module_id = self._module_id_for_page_key(self._get_current_page_key())
        panel = self._progress_panel
        panel.setToolTip("")
        panel.reset()
        panel._run_btn.setText(t("Skip correction") if module_id == "s07_batch" and self._skip_batch()
                               else t("Run Analysis"))
        status = self._context.step_status(module_id) if self._context and module_id else None
        update, label = {
            "success": (panel.set_complete, t("Complete")),
            "warning": (panel.set_warning, t("Completed with warnings")),
            "failed": (panel.set_failed, t("Failed")),
            "skipped": (panel.set_cancelled, t("Skipped")),
        }.get(status, (None, t("Ready")))
        if update:
            update(label)
        self._status_label.setText(label)

    def _restore_page_result(self, page_key):
        if self._context is None:
            return
        page = self._pages.get(page_key)
        result_key = page.current_module_id() if hasattr(page, "current_module_id") else page_key
        summary = self._context.step_results.get(result_key)
        if page is None or not hasattr(page, "_workspace"):
            return
        if not summary:
            page._workspace.clear_results()
            page._restored_result = None
            return
        attempt = self._context.latest_attempt(result_key)
        token = (id(self._context), id(summary), attempt.get("run_id"), attempt.get("status"))
        if getattr(page, "_restored_result", None) == token:
            return
        from scatelier.engine.base import StepResult

        result = StepResult(success=summary.get("success", False), status=summary.get("status", "success"),
                            artifacts=summary.get("artifacts", {}), metrics=summary.get("metrics", {}),
                            messages=summary.get("messages", []), warnings=summary.get("warnings", []),
                            errors=summary.get("errors", []))
        if summary.get("success") and attempt.get("status") in {"failed", "interrupted"}:
            result.warnings = [*result.warnings, t("The latest attempt failed. Showing the previous saved result.")]
        page.set_results(result)
        page._restored_result = token

    # ================================================================
    # Actions
    # ================================================================

    def _project_dialog_directory(self) -> str:
        if self._context and self._context.project_dir:
            parent = Path(self._context.project_dir).expanduser().parent
            if parent.is_dir():
                return str(parent)
        documents = QStandardPaths.writableLocation(QStandardPaths.DocumentsLocation)
        if documents and Path(documents).is_dir():
            return documents
        return str(Path.home())

    def _on_demo(self):
        if self._context is not None or self._demo_worker is not None or self._branch_busy():
            return
        directory = QFileDialog.getExistingDirectory(
            self, t("Create a new scAtelier Demo folder inside"), self._project_dialog_directory())
        if not directory:
            return
        destination = Path(directory) / "scAtelier Demo"
        if destination.exists() or destination.is_symlink():
            QMessageBox.warning(self, t("Error"), t("The demo folder already exists. Open it or choose another location."))
            return
        home = self._pages["home"]
        for button in (home._demo_btn, home._new_project_btn, home._open_project_btn):
            button.setEnabled(False)
        self._demo_worker = DemoWorker(destination, self)
        self._demo_worker.stage.connect(self._demo_progress)
        self._demo_worker.finished.connect(self._demo_finished)
        self._demo_progress(t("Preparing simulated cells"))
        self._demo_worker.start()

    def _demo_progress(self, stage):
        self._pages["home"]._project_metrics.setText(t("Creating demo: {stage}").format(stage=t(stage)))

    def _demo_finished(self):
        worker, self._demo_worker = self._demo_worker, None
        worker.deleteLater()
        home = self._pages["home"]
        for button in (home._demo_btn, home._new_project_btn, home._open_project_btn):
            button.setEnabled(True)
        self._refresh_project_home()
        if getattr(self, "_close_timer", None) and self._close_timer.isActive():
            return
        if worker.result is None:
            QMessageBox.warning(self, t("Error"), worker.error)
            return
        if self._context is not None or self.operation_in_progress():
            self._notify(t("Demo saved in {path}").format(path=worker.destination))
            return
        self._set_context(worker.result, t("Loaded project"))
        self._gene_search.setText("MS4A1")
        self._search_gene()

    def _on_new_project(self):
        if self._branch_busy():
            return
        directory = QFileDialog.getExistingDirectory(
            self, t("Choose where to create the project folder"), self._project_dialog_directory())
        if not directory:
            return
        try:
            parent = Path(directory)
            while True:
                name, ok = QInputDialog.getText(
                    self, t("Create Project"),
                    t("New project folder name\nLeave blank to use the selected empty folder."))
                if not ok:
                    return
                if name and (not name.strip() or name.strip().startswith(".") or any(c in name for c in "/\\:\0")):
                    QMessageBox.warning(self, t("Create Project"), t("Enter a folder name, not a path."))
                    continue
                folder = parent / name.strip()
                if folder.is_symlink() or (folder.exists() and (not folder.is_dir() or any(folder.iterdir()))):
                    QMessageBox.warning(self, t("Create Project"), t("Folder is not empty. Choose a new name or open the existing project."))
                    continue
                break
            output_dir = folder / "outputs"
            output_dir.mkdir(parents=True)
            ctx = AnalysisContext(project_dir=str(folder), project_name=folder.name, output_dir=str(output_dir))
            ctx.save_project_file()
            self._set_context(ctx, t("Created project"))
        except Exception as exc:
            QMessageBox.warning(self, t("Error"), str(exc))

    def _dropped_project(self, mime):
        urls = mime.urls()
        if len(urls) != 1 or not urls[0].isLocalFile() or urls[0].host() or self.operation_in_progress():
            return None
        path = Path(urls[0].toLocalFile())
        if not path.is_absolute():
            return None
        if path.name == "project.scatelier" and path.is_file():
            path = path.parent
        return path if (path / "project.scatelier").is_file() else None

    def dragEnterEvent(self, event):
        if self._dropped_project(event.mimeData()) is not None:
            event.setDropAction(Qt.CopyAction)
            event.accept()

    def dropEvent(self, event):
        directory = self._dropped_project(event.mimeData())
        if directory is not None:
            event.setDropAction(Qt.CopyAction)
            event.accept()
            self.open_project_folder(str(directory))

    def _on_open_project(self):
        if self._branch_busy():
            return
        directory = QFileDialog.getExistingDirectory(
            self, t("Open Project Folder"), self._project_dialog_directory())
        if not directory:
            return
        self.open_project_folder(directory)

    def open_project_folder(self, directory):
        try:
            ctx = AnalysisContext.load_project_file(directory)
            self._set_context(ctx, t("Loaded project"))
        except FileNotFoundError as exc:
            if (Path(directory) / "project.scatelier").is_file():
                message = t("Project found, but a required file is missing. Restore the source or checkpoints folder.")
                QMessageBox.warning(self, t("Error"), f"{message}\n{exc.filename or exc}")
            else:
                QMessageBox.warning(self, t("Error"), f"{t('No project file found in')}: {directory}")
        except Exception as exc:
            QMessageBox.warning(self, t("Error"), str(exc))

    def _on_save_project(self):
        if self._active_workers():
            self._notify(t("Saving will finish with the current operation."))
            return
        if self._context:
            try:
                self._context.save_project_file()
            except Exception as exc:
                QMessageBox.warning(self, t("Error"), str(exc))
                return
            self._notify(t("Project saved"))
            self._log(t("Project saved"))
            self._refresh_project_home()

    def _on_close_project(self):
        if self._context is None:
            return
        if (self.operation_in_progress() or self._worker is not None
                or getattr(self, "_branch_worker", None) is not None):
            self._notify(t("Wait for the current operation before closing the project."))
            return
        self._gene_delay.stop()
        self._gene_search.clear()
        self._settings_origin = None
        self._pages["home"]._back_btn.hide()
        self._pages["home"]._settings_toggle.setChecked(False)
        self._navigate_to_page("home")
        self._pages["s08_clustering"].reset_embedding()
        if getattr(self._context.adata, "isbacked", False):
            self._context.adata.close()
        self._context = None
        self._status_bar.clearMessage()
        self._reset_assistant()
        self._llm_panel.hide()
        self._log_viewer.clear()
        self._log_messages.clear()
        # Drop project-specific choices, open table readers and explorer data.
        # Editors live in a separate stack, not under the page being discarded.
        for key, title, _ in self._page_specs:
            if key == "home":
                continue
            old = self._pages[key]
            for view in getattr(old, "_views", [old]):
                if hasattr(view, "_workspace"):
                    view._workspace.clear_results()
                if hasattr(view, "_param_editor"):
                    self._forms.removeWidget(view._param_editor)
                    view._param_editor.deleteLater()
            self._stack.removeWidget(old)
            old.deleteLater()
            self._add_page(key, title)
        self._refresh_project_home()
        self._refresh_nav_status()
        self._update_workflow_tip()
        self._restore_progress_state()

    def operation_in_progress(self):
        return bool(self._active_workers(include_llm=True)) or self._pages["s08_clustering"].reading_gene() or any(
            getattr(getattr(page, "_cell_explorer_widget", None), "_gene_job", None) is not None
            for page in self._pages.values()
        )

    def _branch_busy(self):
        if self.operation_in_progress():
            QMessageBox.information(self, t("Running"), t("Wait for the current operation before changing branches."))
            self._refresh_project_home()
            return True
        return False

    def _on_create_branch(self):
        from PySide6.QtWidgets import QInputDialog
        if self._context is None or self._branch_busy():
            return
        name, accepted = QInputDialog.getText(self, t("New Analysis Branch"), t("Branch Name"))
        if accepted:
            self._start_branch_worker(name=name)

    def _on_rename_branch(self):
        from PySide6.QtWidgets import QInputDialog
        if self._context is None or self._branch_busy():
            return
        current = self._context.to_dict()["branches"][self._context.active_branch]["name"]
        name, accepted = QInputDialog.getText(self, t("Rename Branch"), t("Branch Name"), text=current)
        if accepted and name.strip() != current:
            try:
                self._context.rename_branch(name)
            except Exception as exc:
                QMessageBox.warning(self, t("Error"), str(exc))
            self._refresh_project_home()

    def _on_switch_branch(self, branch_id):
        if self._context is None or branch_id == self._context.active_branch or self._branch_busy():
            return
        self._start_branch_worker(branch_id=branch_id)

    def _start_branch_worker(self, branch_id=None, name=None):
        self._pages["home"]._branch_selector.setEnabled(False)
        self._pages["home"]._branch_menu.setEnabled(False)
        self._branch_worker = BranchWorker(self._context, branch_id, name)
        self._branch_worker.finished.connect(self._on_branch_finished)
        self._notify(t("Opening analysis branch..."))
        self._branch_worker.start()

    def _on_branch_finished(self):
        self._status_bar.clearMessage()
        worker, self._branch_worker = self._branch_worker, None
        if worker.error:
            QMessageBox.warning(self, t("Error"), worker.error)
            self._refresh_project_home()
        elif worker.result is not None:
            previous = self._context
            self._set_context(worker.result, t("Analysis Branch"))
            if previous is not worker.result and getattr(previous.adata, "isbacked", False):
                previous.adata.close()
        worker.deleteLater()

    def _set_context(self, ctx: AnalysisContext, action: str):
        if self._active_workers(include_llm=True):
            raise ValueError(t("An analysis is already running."))
        self._reset_assistant()
        self._settings_origin = None
        self._pages["home"]._back_btn.hide()
        self._log_messages.clear()
        self._log_viewer.clear()
        self._gene_search.clear()
        self._pages["s08_clustering"].reset_embedding()
        self._context = ctx
        self._refresh_nav_status()
        for page in self._pages.values():
            if hasattr(page, "restore_context"):
                page.restore_context(ctx)
                continue
            editor = getattr(page, "_param_editor", None)
            module_id = getattr(page, "_module_id", "")
            if editor is None:
                continue
            if hasattr(page, "_workspace"):
                page._workspace.clear_results()
                page._restored_result = None
            editor.set_values({key: definition.default for key, definition in editor._defs.items()})
            if hasattr(page, "refresh_data"):
                page.refresh_data()
            saved = ctx.params.get(module_id, {})
            editor.set_values(saved)
            if hasattr(page, "_refresh_comparisons"):
                page._refresh_comparisons()
                editor.set_values(saved)
            if hasattr(page, "_ambient_editor"):
                page._ambient_toggle.setChecked(False)
                ambient = page._ambient_editor
                ambient.set_values({key: definition.default for key, definition in ambient._defs.items()})
                ambient.set_values(ctx.params.get("s02_ambient", {}))
            if hasattr(page, "refresh_method"):
                page.refresh_method()
            if hasattr(page, "_browser_dialog"):
                page._browser_dialog.close()
        if self._context.project_dir and not self._context.output_dir:
            self._context.output_dir = str(Path(self._context.project_dir) / "outputs")
        if self._context.output_dir:
            Path(self._context.output_dir).mkdir(parents=True, exist_ok=True)
        self._log(f"{action}: {self._context.project_name} ({self._context.project_dir})")
        self._refresh_project_home()
        self._refresh_nav_status()
        self._update_workflow_tip()
        self._restore_page_result(self._get_current_page_key())
        self._restore_progress_state()
        if not self._module_id_for_page_key(self._get_current_page_key()) and not self._active_workers():
            self._status_label.setText(f"{action}: {self._context.project_name}")
        self.project_loaded.emit(self._context)

    def _refresh_project_home(self):
        self._llm_panel._explain_btn.setVisible(self._context is not None)
        self._close_project_action.setEnabled(self._context is not None)
        home = self._pages.get("home")
        if home is not None and hasattr(home, "set_project_context"):
            home.set_project_context(self._context)
            project = self._context
            name = home._project_name.text() if project else "scAtelier"
            path = project.project_dir if project else ""
            if path and name != Path(path).name and project.project_name != "Synthetic demo":
                name = f"{name} · {Path(path).name}"
            self._project_title.setToolTip(path or name)
            self._project_title.setText(self._project_title.fontMetrics().elidedText(name, Qt.ElideMiddle, 180))
            branch = home._branch_selector.currentText()
            self._branch_name.setToolTip(f"{t('Analysis Branch')}: {branch}")
            self._branch_name.setText(self._branch_name.fontMetrics().elidedText(branch, Qt.ElideMiddle, 88).replace("&", "&&"))
            self._branch_name.setVisible(project is not None)

    def _show_branches(self):
        if self._context and not self._branch_busy():
            self._navigate_to_page("home")
            selector = self._pages["home"]._branch_selector
            selector.setFocus()
            if selector.count() > 1:
                selector.showPopup()

    def _skip_batch(self):
        from scatelier.engine.shared.samples import missing_labels
        data = self._context.adata if self._context else None
        params = self._pages["s07_batch"].get_params()
        key = params.get("batch_key")
        return not params.get("batch_enabled", True) or (
            data is not None and not getattr(data, "isbacked", False) and key in data.obs
            and data.obs[key].nunique() == 1 and not missing_labels(data.obs[key]).any())

    def _continue_project(self):
        if self.operation_in_progress():
            self._notify(t("An analysis is already running."))
            return
        action = continuation(self._context)
        if action:
            target = action[0]
            if target == "s07_batch":
                self._pages[target]._mode_tabs.setCurrentIndex(0)
            self._navigate_to_page(target)

    def _update_continuation(self):
        button = self._continue_btn
        action = continuation(self._context)
        current = self._get_current_page_key()
        if not action or current not in ("home", action[1]) or current == action[0]:
            button.hide()
            return
        target, _, label = action
        page = next(title for key, title, _ in self._page_specs if key == target)
        if target == "s08_clustering" and getattr(self._context.adata, "isbacked", False):
            page = t("Reference Analysis")
        button.setIcon(icon(NavigationDelegate.GLYPHS[target]))
        text = t(label).format(page=page)
        button.setText(text.replace("&", "&&"))
        button.setAccessibleName(text)
        button.show()

    def _update_workflow_tip(self):
        if not hasattr(self, "_workflow_tip"):
            return
        data = self._context.adata if self._context else None
        self._update_continuation()
        from scatelier.gui.widgets.embedding_view import embedding_key
        has_map = embedding_key(data) is not None
        self._gene_search.setVisible(has_map)
        cluster = self._pages["s08_clustering"]
        if cluster.map_view is not None and not cluster.map_view.matches(data):
            cluster.reset_embedding()
            self._gene_search.clear()
        if self._get_current_page_key() == "s08_clustering":
            cluster.refresh_embedding()
        self._workflow_tip.setVisible(self._get_current_page_key() != "home")
        if self._context and self._context.adata is not None:
            instruction = ""
            if self._context.project_name == "Synthetic demo" and str(data.uns.get("synthetic")) == "True":
                instruction = t("Simulated cells for practice, not research results.")
            page_key = self._get_current_page_key()
            if (page_key == "s04_filter" and self._context.is_complete("s02_qc")
                    and not self._context.is_complete("s03_doublets")
                    and self._pages[page_key].get_params().get("filter_doublets", True)):
                instruction = t("No doublet calls. Turn off Remove Doublets to filter by QC alone.")
            if page_key == "s07_batch" and self._pages[page_key].current_module_id() == "s07_batch" and self._skip_batch():
                self._workflow_tip.setText(t("Only one batch. No batch correction is needed.")
                                           if self._pages[page_key].get_params().get("batch_enabled")
                                           else t("Batch correction is turned off."))
                return
            if page_key == "s07_batch" and data.n_obs <= 100_000 and not getattr(data, "isbacked", False):
                from scatelier.engine.shared.decision_review import plan_warnings
                warnings = plan_warnings(data, page_key, self._pages[page_key].get_params())
                if warnings:
                    self._workflow_tip.setText(warnings[0])
                    return
            if getattr(self._context.adata, "isbacked", False):
                instruction = t("On-demand mode: explore saved embeddings, assess integration or compare biological replicates. Clustering uses a sampled reference; other preprocessing requires in-memory loading.")
            self._workflow_tip.setText(
                t("Data loaded: {cells} cells, {genes} genes.").format(
                    cells=f"{self._context.adata.n_obs:,}", genes=f"{self._context.adata.n_vars:,}")
                + " " + instruction
            )
        elif self._context:
            self._workflow_tip.setText(t("Project selected. Load data in Project Setup."))
        else:
            self._workflow_tip.setText(t("Create or open a project on Home before loading data."))

    def _on_run_step(self):
        """Run the analysis step corresponding to the current page."""
        if (self._worker and self._worker.isRunning()) or (
            self._agent_plan_worker and self._agent_plan_worker.isRunning()
        ):
            QMessageBox.information(self, t("Running"), t("An analysis is already running."))
            return
        current_page_key = self._get_current_page_key()
        module_id = self._module_id_for_page_key(current_page_key)
        if not module_id:
            return

        current_page = self._pages.get(current_page_key)
        params = current_page.get_params() if hasattr(current_page, "get_params") else {}
        self.run_module(module_id, params)

    def _confirm_reference_models(self, settings):
        from scatelier.engine.shared import scimilarity
        from scatelier.engine.shared.reference_labels import missing_models
        settings = list(settings)
        needed = sorted({model for params in settings for model in missing_models(params)})
        if any(p.get("method") == "immune_transfer" and p.get("deep_reference") is True
               for p in settings) and scimilarity.missing():
            return QMessageBox.question(
                self, t("Download reference models?"),
                t("Download SCimilarity from SAIL on Hugging Face (up to 125 MB) and any listed CellTypist models? Your data stays on this device.")
                + ("\n\n" + "\n".join(needed) if needed else ""), QMessageBox.Yes | QMessageBox.No, QMessageBox.No,
            ) == QMessageBox.Yes
        if not needed:
            return True
        return QMessageBox.question(
            self, t("Download CellTypist models?"),
            t("Download the following models from CellTypist? Your data stays on this device.")
            + "\n\n" + "\n".join(needed), QMessageBox.Yes | QMessageBox.No, QMessageBox.No,
        ) == QMessageBox.Yes

    def _offer_soupx_setup(self, message):
        question = t("Install the missing packages and their dependencies from CRAN for this user? No project data will be sent.")
        if QMessageBox.question(self, t("Set up SoupX"), message + "\n\n" + question,
                                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return
        self._soupx_setup = SoupXSetupWorker(self)
        self._soupx_setup.finished.connect(self._on_soupx_setup_finished)
        self._notify(t("Installing SoupX dependencies..."))
        self._soupx_setup.start()

    def _on_soupx_setup_finished(self):
        worker, self._soupx_setup = self._soupx_setup, None
        self._restore_progress_state()
        if worker.error:
            self._log(f"SoupX: {worker.error}")
            QMessageBox.warning(self, t("Set up SoupX"), t("Setup failed. Check your network and R version, then retry."))
        else:
            QMessageBox.information(self, t("Set up SoupX"), t("SoupX is ready. Run ambient RNA correction again."))
        worker.deleteLater()

    def run_module(self, module_id, params):
        if self._active_workers() or self._pages["s08_clustering"].reading_gene():
            QMessageBox.information(self, t("Running"), t("An analysis is already running."))
            return

        module = get_module(module_id)
        if not module:
            load_builtin_modules()
            module = get_module(module_id)
        if not module:
            QMessageBox.warning(self, t("Error"), f"{t('Module not found')}: {module_id}")
            return

        # Collect params before preflight so method-specific packages can be checked.
        preflight = check_module_ready(module, self._context, params=params)
        if not preflight.ready:
            if module_id == "s02_ambient" and preflight.missing_r_packages and len(preflight.errors) == 1:
                self._offer_soupx_setup(preflight.errors[0])
                return
            QMessageBox.warning(self, t("Step Not Ready"), "\n".join(preflight.errors))
            for err in preflight.errors:
                self._log(f"[{module_id}] Not ready: {err}")
            missing = list(getattr(preflight, "missing_dependencies", []) or [])
            if missing:
                self._navigate_to_page(missing[0])
            return
        for warn in preflight.warnings:
            self._log(f"[{module_id}] Warning: {warn}")

        param_errors = validate_module_params(module, params)
        if param_errors:
            QMessageBox.warning(self, t("Invalid Parameters"), "\n".join(param_errors))
            return

        if module_id == "s08_clustering" and getattr(self._context.adata, "isbacked", False):
            confirmed = QMessageBox.question(self, t("Reference Analysis"),
                t("Large-data mode fits a reference subset and projects all cells. It does not run all-cell Leiden/UMAP, doublet or batch correction."),
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No)
            if confirmed != QMessageBox.Yes:
                return

        if module_id == "s10_annotation" and not self._confirm_reference_models([params]):
            return
        self._log_viewer.clear()
        self._log(f"{t('Running')} {module_id}: {t(module.name)}")

        # Start worker
        self._worker = PipelineWorker(module, self._context, params)
        self._worker.preflight_warnings = tuple(preflight.warnings)
        self._worker.progress_updated.connect(self._on_progress)
        self._worker.step_finished.connect(self._on_step_finished)
        self._worker.step_error.connect(self._on_step_error)
        self._worker.step_diagnostics.connect(self._on_step_diagnostics)
        self._worker.step_cancelled.connect(self._on_step_cancelled)
        self._worker.log_message.connect(self._log)
        self._worker.finished.connect(self._on_worker_thread_finished)
        self._worker.start()

        self._status_bar.clearMessage()
        self._progress_panel.set_running(True, f"{t('Running')}: {t(module.name)}...")
        self._log_viewer.show()
        self._status_label.setText(f"{t('Running')}: {t(module.name)}")

    def _on_stop(self):
        for worker in (self._worker, self._agent_plan_worker):
            if worker and worker.isRunning():
                worker.request_stop()
                message = t("Saving project..." if getattr(worker, "saving", False)
                            else "Stopping at the next checkpoint...")
                self._progress_panel.set_stopping(message)
                self._status_label.setText(message)

    def _on_about(self):
        from scatelier import __version__
        QMessageBox.about(
            self, t("About scAtelier"),
            f"scAtelier {__version__}\n\n" + t("Research software. AI assistance is experimental.") + "\n\n" +
            t("Scientific backends retain their original authorship and licenses. See Open-Source Acknowledgements.")
        )

    def _on_acknowledgements(self):
        import sys
        source = Path(__file__).resolve()
        paths = [source.parents[3] / "THIRD_PARTY_NOTICES.md", source.parents[1] / "THIRD_PARTY_NOTICES.md"]
        if getattr(sys, "_MEIPASS", None):
            paths.append(Path(sys._MEIPASS) / "THIRD_PARTY_NOTICES.md")
        path = next((candidate for candidate in paths if candidate.is_file()), None)
        if path is not None:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))
        else:
            QMessageBox.information(self, t("Open-Source Acknowledgements"), t("Scientific backends retain their original authorship and licenses. See Open-Source Acknowledgements."))

    # ================================================================
    # Worker callbacks
    # ================================================================

    @Slot(int, str)
    def _on_progress(self, percent: int, message: str):
        if getattr(self._worker, "saving", False):
            self._progress_panel._stop_btn.setEnabled(False)
        if get_language() == "zh" and message and self._worker and message.isascii():
            self._progress_panel.setToolTip(message)
            message = f"{t('Running')}: {t(self._worker.module.name)} · {percent}%"
        else:
            self._progress_panel.setToolTip("")
        self._progress_panel.set_progress(percent, message)

    @Slot(object)
    def _on_step_finished(self, result):
        module_id = self._worker.module.module_id if self._worker else "step"
        has_warnings = bool(getattr(result, "warnings", []))
        status = getattr(result, "status", "") or ("warning" if has_warnings else "success")
        if status == "skipped":
            self._progress_panel.set_cancelled(t("Skipped"))
            self._status_label.setText(t("Skipped"))
        elif status == "warning":
            self._progress_panel.set_warning(t("Completed with warnings"))
            self._status_label.setText(t("Ready - warnings"))
        else:
            self._progress_panel.set_complete(t("Complete"))
            self._status_label.setText(t("Ready"))

        # Log messages
        from scatelier.gui.widgets.analysis_workspace import _summary_message
        for msg in result.messages:
            self._log(f"[{module_id}] " + _summary_message(module_id, msg, {**result.artifacts, **result.metrics}))
        for warn in result.warnings:
            self._log(f"[{module_id}] Warning: {warn}")

        # Display figures in current page
        page_key = {"s02_ambient": "s02_qc", "s07_assess": "s07_batch"}.get(module_id, module_id)
        current_page = self._pages.get(page_key)
        if current_page and hasattr(current_page, '_fig_viewer'):
            figs = result.artifacts.get("figures", [])
            if figs:
                self._log(f"[{module_id}] {len(figs)} figure(s) generated")
            # Update the page with result metadata
            if hasattr(current_page, "set_module_results"):
                current_page.set_module_results(module_id, result)
            elif hasattr(current_page, 'set_results'):
                current_page.set_results(result)

        if hasattr(self, '_llm_panel') and self._llm_panel.isVisible():
            module = get_module(module_id)
            if module:
                self._llm_panel.update_context_display(t(module.name), status)
                self._preview_insight()

        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        self._log_viewer.hide()

    @Slot(str, object)
    def _on_step_diagnostics(self, module_id: str, result):
        page_key = {"s02_ambient": "s02_qc", "s07_assess": "s07_batch"}.get(module_id, module_id)
        if (self._context and self._context.is_complete(module_id)
                and self._context.latest_attempt(module_id).get("status") in {"failed", "interrupted"}):
            self._restore_page_result(page_key)
            return
        page = self._pages.get(page_key)
        if page and hasattr(page, "set_module_results"):
            page.set_module_results(module_id, result)
        elif page and hasattr(page, "set_results"):
            page.set_results(result)

    @Slot(str)
    def _on_step_error(self, error: str):
        self._log_viewer.show()
        self._progress_panel.set_failed(t("Failed"))
        self._status_label.setText(t("Error"))
        self._log(f"Error: {error}")
        self._restore_page_result(self._get_current_page_key())
        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        QMessageBox.critical(self, t("Step Failed"), error)

    @Slot(str)
    def _on_step_cancelled(self, message: str):
        self._log_viewer.hide()
        self._progress_panel.set_cancelled(t("Cancelled"))
        self._status_label.setText(message)
        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        if self._llm_bridge and self._context:
            self._llm_bridge.load_context(self._context)
        self._log(message)

    @Slot()
    def _on_worker_thread_finished(self):
        if self._worker is not None and self.sender() is self._worker:
            worker = self._worker
            self._worker = None
            current = self._module_id_for_page_key(self._get_current_page_key())
            if getattr(worker, "cancelled", False) and current == worker.module.module_id:
                return
            if (worker.project_conflict or getattr(worker, "failed_attempt", False)) and current == worker.module.module_id:
                self._progress_panel.set_failed(t("Failed"))
            else:
                self._restore_progress_state()

    def _refresh_nav_status(self):
        """Redraw sidebar status markers from AnalysisContext."""
        for i in range(self._nav_tree.topLevelItemCount()):
            item = self._nav_tree.topLevelItem(i)
            page_key = item.data(0, Qt.UserRole)
            key = "s01_load" if page_key == "setup" else page_key
            status = self._context.step_status(key) if self._context else None
            item.setData(0, Qt.UserRole + 1, status)
            label = {"success": "Complete", "failed": "Failed", "warning": "Completed with warnings",
                     "skipped": "Skipped", "pending": "Not run"}.get(status) if page_key != "home" else None
            if self._context and status == "pending" and self._context.latest_attempt(key).get("status") == "invalidated":
                label = "Out of date"
                item.setData(0, Qt.UserRole + 1, "invalidated")
            title = item.text(0) + (": " + t(label) if label else "")
            item.setData(0, Qt.AccessibleTextRole, title)
            item.setToolTip(0, title)

    # ================================================================
    # Helpers
    # ================================================================

    def _get_current_page_key(self) -> str:
        current_item = self._nav_tree.currentItem()
        if current_item:
            return current_item.data(0, Qt.UserRole)
        return ""

    def _module_id_for_page_key(self, page_key: str) -> Optional[str]:
        """Return executable module id for analysis pages, excluding setup/home."""
        page = self._pages.get(page_key)
        if hasattr(page, "current_module_id"):
            return page.current_module_id()
        for pg_key, _display_name, module_id in self._page_specs:
            if pg_key == page_key and module_id == page_key:
                return module_id
        return None

    def _navigate_to_page(self, page_key: str) -> bool:
        for i in range(self._nav_tree.topLevelItemCount()):
            item = self._nav_tree.topLevelItem(i)
            if item.data(0, Qt.UserRole) == page_key:
                self._nav_tree.setCurrentItem(item)
                return True
        return False

    def _log(self, message: str):
        self._log_messages.append(message)
        self._log_viewer.append(message)

    def _selected_llm_provider(self) -> str:
        return self._llm_settings().get("provider", "offline")

    def _llm_settings(self) -> dict[str, str]:
        home = self._pages.get("home")
        if home is not None and hasattr(home, "llm_settings"):
            return home.llm_settings()
        return {
            "provider": "offline",
            "api_key": "",
            "language": "zh-Hans" if get_language() == "zh" else "en",
        }

    # ================================================================
    # LLM Bridge
    # ================================================================

    def _reset_assistant(self):
        self._llm_bridge = None
        self._llm_bridge_signature = None
        self._llm_panel.clear_conversation()

    def _gene_overlap(self, text):
        """Use the map's exact lookup and denominator without changing the user's view."""
        import re
        from scatelier.engine.research_evidence import gene_overlap_question, unrelated
        from scatelier.engine.shared.result_insights import explain_step, result_available
        from scatelier.gui.pages.cell_explorer import gene_index, read_expression

        data = self._context.adata if self._context else None
        if (data is None or len(text) > 500 or text.lstrip().startswith("/") or not gene_overlap_question(text)
                or unrelated(text) or not result_available(self._context, "s08_clustering")
                or not result_available(self._context, "s10_annotation")):
            return ""
        tokens = {s.rstrip(".").casefold() for s in re.findall(r"[a-zA-Z][a-zA-Z0-9_.-]*", text)}
        view = self._pages["s08_clustering"].map_view
        if data.n_obs >= 50000 or getattr(data, "isbacked", False):
            if not (view and view.data is data and view.expression is not None and tokens == {view.gene.casefold()}):
                return ""
            highlight = (view.gene, view.expression)
        else:
            lookup, ambiguous = gene_index(data)
            genes = {lookup[token] for token in tokens if token in lookup}
            if len(genes) != 1 or tokens & ambiguous:
                return ""
            gene, = genes
            try:
                highlight = (gene, read_expression(data, gene))
            except (ValueError, KeyError, IndexError, OSError):
                return ""
        return explain_step(self._context, "s08_clustering", highlight=highlight)

    def _on_llm_message(self, text: str):
        """User sent a message via the LLM panel."""
        self._llm_panel.show()
        if self.operation_in_progress() or self._llm_thread is not None:
            self._llm_panel.show_error(t("An analysis is already running."))
            return

        from scatelier.engine.agent import local_assist, model_question, permits_plan, standalone_hypothesis
        from scatelier.engine.claim_review import claim_intent
        claim = claim_intent(text)
        if (not claim and model_question(text) is None and not permits_plan(text) and not standalone_hypothesis(text)
                and (detail := self._gene_overlap(text))):
            self._llm_panel.show_response(detail, local=True)
            return
        local = local_assist(text)
        if not claim and local and local.action and local.action.skill in {"explain_results", "project_insights"}:
            self._handle_agent_action(local.action)
            return

        settings = self._llm_settings()
        provider = settings.get("provider", "offline")
        api_key = settings.get("api_key", "")
        llm_language = settings.get("language", "zh-Hans" if get_language() == "zh" else "en")

        model = settings.get("model", "")
        signature = (provider, model, llm_language)
        if self._llm_bridge is None or self._llm_bridge_signature != signature:
            from scatelier.engine.llm_bridge import LLMBridge
            self._llm_bridge = LLMBridge(
                provider=provider,
                model=model,
                api_key=api_key,
                llm_language=llm_language,
            )
            self._llm_bridge_signature = signature
        if self._context:
            self._llm_bridge.load_context(self._context)

        page = self._get_current_page_key()
        self._llm_bridge.ctx.focused_step = self._module_id_for_page_key(page) or ""
        local = self._llm_bridge.local_response(text)
        if local is not None:
            self._handle_agent_response(local, local=True)
            return

        self._send_to_model(self._llm_bridge, text)

    def _project_revision(self):
        ctx = self._context
        return (id(ctx), ctx.active_branch, ctx.revision) if ctx else None

    def _test_connection(self):
        from scatelier.engine.llm_bridge import LLMBridge

        settings = self._llm_settings()
        bridge = LLMBridge(provider=settings["provider"], model=settings["model"], api_key=settings["api_key"])
        self._send_to_model(bridge)

    def _send_to_model(self, bridge, message=None):
        from scatelier.engine.preflight import check_llm_readiness
        from scatelier.gui.workers import AssistantWorker

        home = self._pages["home"]
        ready, detail = check_llm_readiness(bridge.provider, bridge.api_key)
        if self.operation_in_progress() or self._llm_thread is not None:
            ready, detail = False, t("An analysis is already running.")
        if not ready:
            if message is None:
                home.connection_notice(detail)
            else:
                self._llm_panel.show_error(detail)
            return
        if message is None:
            home.connection_notice(t("Checking model response..."), busy=True)
        self._llm_thread = AssistantWorker(bridge, message, self._project_revision())
        self._llm_thread.finished.connect(self._on_llm_reply)
        self._llm_thread.start()

    def _explain_current(self, step=""):
        from scatelier.engine.shared.result_insights import explain_step

        if self.operation_in_progress() or self._gene_delay.isActive():
            self._llm_panel.show_response(t("An analysis is already running."), local=True)
            return
        page = self._get_current_page_key()
        if not isinstance(step, str):
            step = "unknown"
        if not step:
            step = "s01_load" if page == "setup" else self._module_id_for_page_key(page) or ""
            if page == "s02_qc" and self._pages[page]._ambient_toggle.isChecked():
                step = "s02_ambient"
        highlight = None
        if step == page == "s08_clustering" and self._context is not None:
            view = self._pages[page].map_view
            if (view is not None and view.isVisible() and view.data is self._context.adata
                    and view.gene and view.expression is not None):
                highlight = (view.gene, view.expression)
        if step == "overview" or (not step and page == "home"):
            from scatelier.engine.shared.project_insights import interpret_project, project_insights
            if step == "overview" or project_insights(self._context):
                self._llm_panel.show_response(interpret_project(self._context), local=True)
                return
        text = explain_step(self._context, step, highlight=highlight)
        self._llm_panel.show_response(text, local=True)

    @Slot()
    def _on_llm_reply(self):
        worker = self.sender()
        if worker is not self._llm_thread:
            return
        self._llm_thread = None
        worker.deleteLater()
        if worker.message is None:
            self._pages["home"].connection_notice(worker.error or t("Connected. Structured reply verified."))
            return
        if worker.bridge is not self._llm_bridge:
            return
        if self._project_revision() != worker.revision or self._active_workers():
            self._llm_bridge.reset()
            self._llm_panel.show_error(t("Project changed. Ask again using the current results."))
            return
        if worker.error:
            self._llm_panel.show_error(worker.error)
            return
        self._handle_agent_response(worker.response, provider=worker.bridge.provider)

    def _handle_agent_response(self, response, *, local=False, provider=""):
        from scatelier.engine.agent import AgentResponse

        if isinstance(response, str):
            self._llm_panel.show_response(response)
            return
        if not isinstance(response, AgentResponse):
            self._llm_panel.show_error("Empty assistant response")
            return
        if response.local_evidence:
            self._llm_panel.show_response(response.local_evidence, local=True)
        if response.reply and not (response.action and response.action.skill in {"explain_results", "project_insights"}):
            self._llm_panel.show_response(response.reply, local=local, provider=provider)
        if response.local_caution:
            self._llm_panel.show_response(response.local_caution, local=True)
        if response.action:
            self._handle_agent_action(response.action)

    def _handle_agent_action(self, action):
        from scatelier.engine.agent import (
            format_plan_for_confirmation, run_agent_skill, validate_agent_plan,
        )

        if action.action == "skill":
            if action.skill == "project_insights":
                self._explain_current("overview")
                return
            if action.skill == "explain_results":
                self._explain_current(action.arguments.get("step", ""))
                return
            if action.skill == "single_cell_basics" and get_language() == "zh":
                from scatelier.gui.help_text import module_help, page_help
                from scatelier.engine.agent import infer_basics_topic
                topic = str(action.arguments.get("topic", "")).lower()
                steps = {"qc": "s02_qc", "doublet": "s03_doublets", "normalization": "s05_normalize",
                         "batch": "s07_batch", "clustering": "s08_clustering", "markers": "s09_markers",
                         "annotation": "s10_annotation", "programs": "s11_modules", "deg": "s13_deg",
                         "composition": "s13_deg", "ambient_rna": "s02_ambient", "large_data": "s01_load",
                         "gsea": "s14_gsea", "trajectory": "s16_trajectory", "communication": "s17_cellchat"}
                topic = topic if topic in steps else infer_basics_topic(topic)
                help_text = module_help(steps[topic]) if topic in steps else page_help("home")
                self._llm_panel.show_response("\n\n".join((help_text.overview, help_text.principle, help_text.tips)), local=True)
                return
            if action.skill == "search_literature":
                query = action.arguments.get("query")
                zh = get_language() == "zh"
                if not isinstance(query, str) or not query.strip() or len(query) > 500:
                    self._llm_panel.show_error("请输入 1 至 500 个字符的检索词。" if zh else
                                              "Enter a search query of 1 to 500 characters.")
                    return
                dialog = QMessageBox(self)
                dialog.setWindowTitle("PubMed")
                dialog.setTextFormat(Qt.PlainText)
                dialog.setText(("将以下检索词发送给 PubMed？" if zh else
                                "Send this search query to PubMed?") + "\n\n" + query)
                dialog.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
                dialog.setDefaultButton(QMessageBox.No)
                if dialog.exec() != QMessageBox.Yes:
                    self._llm_panel.show_response("已取消检索。" if zh else "Search cancelled.")
                    return
                action.arguments = {"query": query}
            if self._llm_bridge and self._context:
                self._llm_bridge.load_context(self._context)
            result = run_agent_skill(action, self._llm_bridge.ctx if self._llm_bridge else None)
            self._llm_panel.show_response(result, local=True)
            return

        if action.action != "execute_plan":
            self._llm_panel.show_error(f"Unsupported assistant action: {action.action}")
            return

        validation = validate_agent_plan(action, self._context)
        if not validation.ok:
            self._llm_panel.show_error("\n".join(validation.errors))
            return

        preview = format_plan_for_confirmation(validation)
        if not validation.action.plan:
            self._llm_panel.show_error("No executable steps in the assistant plan.")
            return

        reply = QMessageBox.question(
            self,
            t("Confirm AI Plan"),
            preview + "\n\n" + t("Run this plan now?"),
            QMessageBox.Yes | QMessageBox.No,
            QMessageBox.No,
        )
        if reply != QMessageBox.Yes:
            self._llm_panel.show_response(t("AI plan was not run."))
            return
        self._run_agent_plan(validation.action.plan)

    def _run_agent_plan(self, steps):
        if not self._context:
            self._llm_panel.show_error(t("Create or open a project on Home before loading data."))
            return
        if self._active_workers() or self._pages["s08_clustering"].reading_gene():
            self._llm_panel.show_error(t("An analysis is already running."))
            return
        if not self._confirm_reference_models([step.params for step in steps if step.module_id == "s10_annotation"]):
            return
        self._progress_panel.setVisible(True)
        self._status_bar.clearMessage()
        self._log_viewer.setVisible(True)
        self._progress_panel.set_running(True, t("Running AI plan..."))
        self._status_label.setText(t("Running AI plan..."))
        self._agent_plan_worker = AgentPlanWorker(steps, self._context)
        self._agent_plan_worker.progress_updated.connect(self._on_agent_plan_progress)
        self._agent_plan_worker.step_started.connect(self._on_agent_plan_step_started)
        self._agent_plan_worker.step_finished.connect(self._on_agent_plan_step_finished)
        self._agent_plan_worker.step_error.connect(self._on_agent_plan_error)
        self._agent_plan_worker.step_diagnostics.connect(self._on_step_diagnostics)
        self._agent_plan_worker.plan_finished.connect(self._on_agent_plan_finished)
        self._agent_plan_worker.log_message.connect(self._log)
        self._agent_plan_worker.start()

    @Slot(int, str)
    def _on_agent_plan_progress(self, percent: int, message: str):
        self._progress_panel.set_progress(percent, message)

    @Slot(str, str)
    def _on_agent_plan_step_started(self, module_id: str, name: str):
        self._status_label.setText(f"{t('Running')}: {name}")
        self._llm_panel.show_response(f"{t('Running')}: {t(name)}")

    @Slot(str, object)
    def _on_agent_plan_step_finished(self, module_id: str, result):
        module = get_module(module_id)
        name = getattr(module, "name", module_id) if module else module_id
        for msg in getattr(result, "messages", []) or []:
            self._log(f"[{module_id}] {msg}")
        for warn in getattr(result, "warnings", []) or []:
            self._log(f"[{module_id}] Warning: {warn}")
        page_key = {"s02_ambient": "s02_qc", "s07_assess": "s07_batch"}.get(module_id, module_id)
        current_page = self._pages.get(page_key)
        if current_page and hasattr(current_page, "set_module_results"):
            current_page.set_module_results(module_id, result)
        elif current_page and hasattr(current_page, 'set_results'):
            if hasattr(current_page, "refresh_data"):
                current_page.refresh_data()
            editor = (getattr(current_page, "_ambient_editor", None) if module_id == "s02_ambient"
                      else getattr(current_page, "_param_editor", None))
            if editor is not None and self._context:
                editor.set_values(self._context.params.get(module_id, {}))
            current_page.set_results(result)
        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        status = getattr(result, "status", "success")
        label = t("Skipped") if status == "skipped" else t("Completed with warnings") if status == "warning" else t("Complete")
        summary = "; ".join((getattr(result, "messages", []) or [])[:2]) or label
        self._llm_panel.show_response(f"{label}: {t(name)}. {summary}")
        if self._llm_bridge:
            self._llm_bridge.load_context(self._context)
            if status != "skipped":
                self._llm_bridge.update_context(module_id, summary)

    @Slot(str, str)
    def _on_agent_plan_error(self, module_id: str, error: str):
        self._progress_panel.set_failed(t("Failed"))
        self._status_label.setText(t("Error"))
        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        self._log(f"[agent:{module_id}] Error: {error}")
        self._llm_panel.show_error(f"{module_id}: {error}")
        QMessageBox.critical(self, t("Step Failed"), f"{module_id}: {error}")

    @Slot(str)
    def _on_agent_plan_finished(self, summary: str):
        self._log_viewer.hide()
        stopped = bool(getattr(self._agent_plan_worker, "plan_stopped", False))
        if stopped:
            self._progress_panel.set_cancelled(t("Stopped"))
        elif getattr(self._agent_plan_worker, "plan_warnings", False):
            self._progress_panel.set_warning(t("Completed with warnings"))
        else:
            self._progress_panel.set_complete(t("Complete"))
        self._status_label.setText(t("Ready"))
        self._refresh_nav_status()
        self._refresh_project_home()
        self._update_workflow_tip()
        if self._llm_bridge and self._context:
            self._llm_bridge.load_context(self._context)
        self._llm_panel.show_response((t("AI plan stopped.") if stopped else t("AI plan completed.")) + " " + summary)
        self._preview_insight()

    @property
    def context(self) -> Optional[AnalysisContext]:
        return self._context
