"""Background QThread workers for analysis and assistant plans."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import QThread, Signal

from scatelier.engine.base import BaseModule
from scatelier.engine.context import AnalysisContext
from scatelier.engine.progress import AnalysisCancelled, ProgressTracker
from scatelier.engine.project_io import ProjectConflictError
from scatelier.engine.shared.i18n import t


class AssistantWorker(QThread):
    """One provider request. Consume the result after finished, never during an active run."""

    def __init__(self, bridge, message=None, revision=None):
        super().__init__()
        self.bridge = bridge
        self.message = message
        self.revision = revision
        self.response = None
        self.error = ""

    def run(self):
        from scatelier.engine.assistant_harness import connection_test, provider_error

        try:
            if self.message is None:
                connection_test(self.bridge.provider, self.bridge.model, self.bridge.api_key)
            else:
                self.response = self.bridge.respond(self.message)
        except Exception as exc:
            self.error = str(provider_error(exc))


class DemoWorker(QThread):
    """Build the same synthetic project as the CLI, without blocking the window."""

    stage = Signal(str)

    def __init__(self, destination, parent=None):
        super().__init__(parent)
        self.destination = destination
        self.result = None
        self.error = ""

    def run(self):
        try:
            import matplotlib
            from scatelier.cli.demo import make_demo

            matplotlib.use("Agg", force=True)
            project = make_demo(self.destination, self.stage.emit)
            self.result = AnalysisContext.load_project_file(str(project))
        except FileExistsError:
            self.error = t("The demo folder already exists. Open it or choose another location.")
        except Exception as exc:
            self.error = str(exc)


class SoupXSetupWorker(QThread):
    """Install only the optional R backend after the user confirms."""

    def run(self):
        from scatelier.engine.rbridge.environment import prepare_soupx
        from scatelier.engine.rbridge.manager import RManager

        self.error = ""
        try:
            prepare_soupx(RManager().r_path)
        except Exception as exc:
            self.error = str(exc)


class BranchWorker(QThread):
    """Branch copying and checkpoint restoration stay outside the GUI thread."""

    def __init__(self, context, branch_id=None, name=None, parent=None):
        super().__init__(parent)
        self.context, self.branch_id, self.name = context, branch_id, name
        self.result = None
        self.error = ""

    def run(self):
        try:
            if self.name is not None:
                self.context.create_branch(self.name)
                self.result = self.context
            else:
                self.result = AnalysisContext.load_project_file(self.context.project_dir, self.branch_id)
                self.result.save_project_file()
        except Exception as exc:
            if self.result is not None and self.result is not self.context and getattr(self.result.adata, "isbacked", False):
                self.result.adata.close()
            self.result = None
            self.error = str(exc)


class PipelineWorker(QThread):
    """Run a single analysis module in a background thread.

    Signals:
        progress_updated(int, str): Percent complete + status message
        step_finished(StepResult): Emitted on success
        step_error(str): Emitted on failure
        log_message(str): Real-time log output
    """

    progress_updated = Signal(int, str)
    step_finished = Signal(object)
    step_error = Signal(str)
    step_diagnostics = Signal(str, object)
    step_cancelled = Signal(str)
    log_message = Signal(str)

    def __init__(
        self,
        module: BaseModule,
        context: AnalysisContext,
        params: dict[str, Any],
        parent=None,
    ):
        super().__init__(parent)
        self.module = module
        self.context = context
        self.params = params
        self._stop_requested = False
        self.saving = False
        self.cancelled = False
        self.project_conflict = False
        self.preflight_warnings = ()
        self.failed_attempt = False

    def run(self):
        """Execute the module in the background thread."""
        if self._stop_requested:
            self.cancelled = True
            self.step_cancelled.emit(t("Stopped before starting the operation"))
            return
        # Analysis modules create figures from worker threads; force a non-GUI
        # backend so matplotlib never tries to use Qt outside the main thread.
        import matplotlib
        matplotlib.use("Agg", force=True)

        # Create a thread-safe progress tracker that emits Qt signals
        def progress_callback(event):
            if event.phase == "start":
                self.progress_updated.emit(0, event.message)
                self.log_message.emit(f"[{event.module_id}] {t('Running')}")
            elif event.phase == "progress":
                self.progress_updated.emit(event.percent, event.message)
            elif event.phase == "complete":
                self.progress_updated.emit(100, event.message)
                self.log_message.emit(f"[{event.module_id}] {event.message}")
            elif event.phase == "error":
                self.log_message.emit(f"[{event.module_id}] Error: {event.message}")

        tracker = ProgressTracker(
            module_id=self.module.module_id,
            callback=progress_callback,
            cancelled=lambda: self._stop_requested,
        )

        def start_save():
            self.saving = True
            tracker.check_cancelled()
            self.progress_updated.emit(100, t("Saving project..."))

        try:
            result = self.context.execute_module(
                self.module, self.params, tracker,
                preflight_warnings=self.preflight_warnings,
                before_commit=start_save,
                log_message=self.log_message.emit)

            if result.success:
                self.step_finished.emit(result)
            else:
                self.failed_attempt = True
                self.step_diagnostics.emit(self.module.module_id, result)
                self.step_error.emit("; ".join(result.errors))

        except AnalysisCancelled:
            self.cancelled = True
            self.step_cancelled.emit(t("Stopped. Previous results retained."))
        except Exception as e:
            self.failed_attempt = True
            self.project_conflict = isinstance(e, ProjectConflictError)
            self.step_error.emit(str(e))

    def request_stop(self):
        if not self.saving:
            self._stop_requested = True


class AgentPlanWorker(QThread):
    """Run an assistant-approved multi-step plan in the background."""

    progress_updated = Signal(int, str)
    step_started = Signal(str, str)
    step_finished = Signal(str, object)
    plan_finished = Signal(str)
    step_error = Signal(str, str)
    step_diagnostics = Signal(str, object)
    log_message = Signal(str)

    def __init__(
        self,
        steps: list[Any],
        context: AnalysisContext,
        parent=None,
    ):
        super().__init__(parent)
        self.steps = steps
        self.plan_stopped = False
        self.plan_warnings = False
        self.context = context
        self._stop_requested = False

    def run(self):
        import matplotlib
        matplotlib.use("Agg", force=True)

        from pathlib import Path
        from scatelier.engine.registry import get_module, load_builtin_modules
        from scatelier.engine.preflight import check_module_ready, check_module_packages, validate_module_params

        load_builtin_modules()
        total = max(len(self.steps), 1)
        completed = 0
        try:
            if not self.steps or not self.context.project_dir or not self.context.output_dir:
                raise ValueError("Select a project output folder and a nonempty analysis plan before running the assistant.")
            Path(self.context.output_dir).mkdir(parents=True, exist_ok=True)
        except (OSError, ValueError) as exc:
            self.step_error.emit("plan", str(exc))
            return

        for idx, step in enumerate(self.steps):
            if self._stop_requested:
                self.plan_stopped = True
                self.plan_finished.emit(t("Stopped before starting the operation"))
                return

            module_id = getattr(step, "module_id", "")
            params = getattr(step, "params", {}) or {}
            module = get_module(module_id)
            if module is None:
                self.step_error.emit(module_id, f"Unknown module: {module_id}")
                return

            try:
                errors = validate_module_params(module, params)
                unknown = sorted(set(params) - set(module.parameters()))
                if unknown:
                    errors.append("Unsupported parameters: " + ", ".join(unknown))
                if module_id == "s01_load":
                    package_errors, warnings = check_module_packages(module, params)
                    errors.extend(package_errors)
                else:
                    ready = check_module_ready(module, self.context, params)
                    errors.extend(ready.errors)
                    warnings = ready.warnings
                if errors:
                    self.step_error.emit(module_id, "; ".join(errors))
                    return
                for warning in warnings:
                    self.log_message.emit(f"[{module_id}] Warning: {warning}")
            except Exception as exc:
                self.step_error.emit(module_id, str(exc))
                return

            self.step_started.emit(module_id, module.name)
            self.log_message.emit(f"[agent] Starting {module_id}: {module.name}")

            def progress_callback(event, idx=idx, total=total):
                if event.phase == "progress":
                    overall = int(((idx * 100) + event.percent) / total)
                    self.progress_updated.emit(overall, event.message)
                elif event.phase == "start":
                    overall = int((idx * 100) / total)
                    self.progress_updated.emit(overall, event.message)
                elif event.phase == "complete":
                    overall = int(((idx + 1) * 100) / total)
                    self.progress_updated.emit(overall, event.message)
                elif event.phase == "error":
                    self.log_message.emit(f"[{event.module_id}] Error: {event.message}")

            tracker = ProgressTracker(module_id=module_id, callback=progress_callback,
                                      cancelled=lambda: self._stop_requested)
            try:
                result = self.context.execute_module(module, params, tracker, log_message=self.log_message.emit,
                                                     preflight_warnings=warnings)
            except AnalysisCancelled:
                self.plan_stopped = True
                self.plan_finished.emit(t("Stopped. Previous results retained."))
                return
            except Exception as exc:
                self.step_error.emit(module_id, str(exc))
                return

            if not result.success:
                error = "; ".join(result.errors) or "Step failed"
                self.step_diagnostics.emit(module_id, result)
                self.step_error.emit(module_id, error)
                return

            completed += 1
            self.plan_warnings |= bool(warnings or result.warnings or result.status in {"warning", "skipped"})
            self.step_finished.emit(module_id, result)
            if self._stop_requested:
                self.plan_stopped = True
                self.plan_finished.emit(t("Stopped after saving the completed operation"))
                return

        self.progress_updated.emit(100, "Plan complete")
        self.plan_finished.emit(f"Completed {completed}/{total} step(s)")

    def request_stop(self):
        self._stop_requested = True
