"""Progress tracking — bridges engine execution to GUI/CLI updates."""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable, Optional


@dataclass
class ProgressEvent:
    """Emitted by modules during execution to report progress."""

    module_id: str
    phase: str = ""  # "start" | "progress" | "complete" | "error"
    percent: int = 0
    message: str = ""
    timestamp: float = field(default_factory=time.time)


class AnalysisCancelled(Exception):
    """Cooperative stop before committing an analysis result."""


class ProgressTracker:
    """Receives progress events and forwards them to a callback.

    Modules call step_start / step_progress / step_complete during run().
    The callback is set by the execution environment:
        - CLI: prints to stdout
        - GUI: updates dcc.Store for interval polling
    """

    def __init__(
        self,
        module_id: str,
        callback: Optional[Callable[[ProgressEvent], None]] = None,
        cancelled: Optional[Callable[[], bool]] = None,
    ):
        self.module_id = module_id
        self.callback = callback
        self.cancelled = cancelled
        self._start_time: float = 0.0

    def check_cancelled(self):
        if self.cancelled and self.cancelled():
            raise AnalysisCancelled()

    def _emit(self, phase: str, percent: int = 0, message: str = "") -> None:
        self.check_cancelled()
        if self.callback:
            try:
                self.callback(ProgressEvent(
                    module_id=self.module_id,
                    phase=phase,
                    percent=percent,
                    message=message,
                ))
            except Exception:
                pass  # Never let progress callbacks crash the pipeline

    def step_start(self, total_work: int = 100, message: str = "") -> None:
        """Call at the beginning of a step."""
        self._start_time = time.time()
        self._emit("start", 0, message or f"Starting {self.module_id}...")

    def step_progress(self, percent: int, message: str = "") -> None:
        """Call periodically to report progress (0-100)."""
        self._emit("progress", min(max(percent, 0), 100), message)

    def step_complete(self, message: str = "") -> None:
        """Call when the step finishes successfully."""
        elapsed = time.time() - self._start_time
        msg = message or f"Completed {self.module_id} ({elapsed:.1f}s)"
        self._emit("complete", 100, msg)

    def step_error(self, error: str) -> None:
        """Call when the step fails."""
        elapsed = time.time() - self._start_time
        self._emit("error", 0, f"Error in {self.module_id} ({elapsed:.1f}s): {error}")


# Default no-op callback for headless execution
def _null_callback(event: ProgressEvent) -> None:
    pass


def create_progress(
    module_id: str,
    callback: Optional[Callable[[ProgressEvent], None]] = None,
) -> ProgressTracker:
    """Factory for ProgressTracker with optional callback."""
    return ProgressTracker(module_id, callback=callback or _null_callback)
