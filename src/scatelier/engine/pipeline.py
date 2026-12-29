"""Pipeline DAG execution engine.

Builds a dependency graph from module declarations and executes steps
in topological order. Supports:
    - Incremental execution (skips completed steps)
    - Force re-run of individual steps
    - Background thread execution with progress callbacks
    - Error recovery (retry failed steps without re-running predecessors)
"""

from __future__ import annotations

import threading
from collections import defaultdict, deque
from typing import Any, Callable, Optional


from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.errors import DependencyError, StepFailedError
from scatelier.engine.progress import ProgressEvent, ProgressTracker


class Pipeline:
    """Orchestrates multi-step analysis via DAG execution.

    Usage:
        pipeline = Pipeline(modules=[s01, s02, s03], context=ctx)
        pipeline.execute(target="s03_clustering", params={...})
    """

    def __init__(
        self,
        modules: list[BaseModule | type[BaseModule]],
        context: AnalysisContext,
        progress_callback: Optional[Callable[[ProgressEvent], None]] = None,
    ):
        modules = [m() if isinstance(m, type) else m for m in modules]
        self.context = context
        self._modules: dict[str, BaseModule] = {m.module_id: m for m in modules}
        self._progress_callback = progress_callback
        self._dag: dict[str, list[str]] = self._build_dag(modules)
        self._reverse_dag: dict[str, list[str]] = self._build_reverse_dag()
        self._running = False
        self._aborted = False

    # ========================================================================
    # DAG construction
    # ========================================================================

    def _build_dag(self, modules: list[BaseModule]) -> dict[str, list[str]]:
        """Build adjacency list: module_id -> [successor_ids].

        Also validates: no unknown dependencies, no cycles.
        """
        module_ids = {m.module_id for m in modules}
        successors: dict[str, list[str]] = defaultdict(list)
        in_degree: dict[str, int] = defaultdict(int)

        for m in modules:
            for dep in m.required_steps(self.context.adata):
                if dep not in module_ids:
                    raise DependencyError(
                        m.module_id,
                        [f"dependency '{dep}' is not in the pipeline module list"],
                    )
                successors[dep].append(m.module_id)
                in_degree[m.module_id] += 1

        # Cycle detection via Kahn's algorithm
        queue = deque([mid for mid in module_ids if in_degree[mid] == 0])
        visited = 0
        temp_in_degree = dict(in_degree)
        temp_successors = {k: list(v) for k, v in successors.items()}

        while queue:
            node = queue.popleft()
            visited += 1
            for succ in temp_successors.get(node, []):
                temp_in_degree[succ] -= 1
                if temp_in_degree[succ] == 0:
                    queue.append(succ)

        if visited < len(module_ids):
            remaining = module_ids - set(
                mid for mid in module_ids if temp_in_degree.get(mid, 0) == 0
            )
            raise DependencyError(
                "pipeline",
                [f"Cycle detected involving: {', '.join(sorted(remaining))}"],
            )

        return dict(successors)

    def _build_reverse_dag(self) -> dict[str, list[str]]:
        """Build reverse adjacency: module_id -> [predecessor_ids]."""
        reverse: dict[str, list[str]] = defaultdict(list)
        for src, targets in self._dag.items():
            for tgt in targets:
                reverse[tgt].append(src)
        return dict(reverse)

    # ========================================================================
    # Execution
    # ========================================================================

    def execute(
        self,
        target: Optional[str] = None,
        params: Optional[dict[str, dict[str, Any]]] = None,
        force: bool = False,
    ) -> dict[str, StepResult]:
        """Execute all steps needed to reach target.

        Args:
            target: Module ID to stop at (None = run all).
            params: Per-module parameter overrides {module_id: {key: value}}.
            force: If True, re-run even already-completed steps.

        Returns:
            Dict mapping module_id -> StepResult for all executed steps.
        """
        params = params or {}
        execution_order = self._topological_sort(target)
        # Only schedule the optional detector when filtering needs its calls.
        # Never retroactively insert it before an already completed filter.
        filter_id, detector = "s04_filter", "s03_doublets"
        settings = params.get(filter_id, self.context.params.get(filter_id, {}))
        if (filter_id in execution_order and detector in self._modules
                and settings.get("filter_doublets", True)
                and (force or not self.context.is_complete(filter_id))):
            required = self._topological_sort(detector)
            execution_order = required + [mid for mid in execution_order if mid not in required]
        results: dict[str, StepResult] = {}

        self._running = True
        self._aborted = False

        for module_id in execution_order:
            if self._aborted:
                break

            module = self._modules[module_id]

            # Skip if already completed (unless forced)
            if not force and self.context.is_complete(module_id):
                continue

            # Validate dependencies
            dependencies = module.required_steps(self.context.adata)
            if not self.context.is_ready(dependencies):
                missing = [
                    d for d in dependencies
                    if not self.context.is_complete(d)
                ]
                self._running = False
                raise DependencyError(module_id, missing)

            # Execute
            tracker = ProgressTracker(module_id, callback=self._progress_callback)
            tracker.step_start(message=module.name)

            try:
                step_params = params.get(module_id, self.context.params.get(module_id, {}))
                result = self.context.execute_module(module, step_params, tracker, persist=bool(self.context.project_dir))

                if not result.success:
                    tracker.step_error("; ".join(result.errors))
                    raise StepFailedError(module_id, result.errors)

                tracker.step_complete()
                results[module_id] = result

            except StepFailedError:
                self._running = False
                raise
            except Exception as e:
                tracker.step_error(str(e))
                self._running = False
                raise StepFailedError(module_id, [str(e)]) from e

        self._running = False
        return results

    def execute_async(
        self,
        target: Optional[str] = None,
        params: Optional[dict[str, dict[str, Any]]] = None,
        force: bool = False,
        on_complete: Optional[Callable[[dict[str, StepResult]], None]] = None,
        on_error: Optional[Callable[[Exception], None]] = None,
    ) -> threading.Thread:
        """Execute a pipeline in a plain background thread.

        Returns the Thread object. The thread updates self._progress_callback
        during execution and calls on_complete/on_error when done.
        """
        def _run():
            try:
                results = self.execute(target=target, params=params, force=force)
                if on_complete:
                    on_complete(results)
            except Exception as e:
                if on_error:
                    on_error(e)

        thread = threading.Thread(target=_run, daemon=True)
        thread.start()
        return thread

    def abort(self) -> None:
        """Signal the pipeline to stop after the current step."""
        self._aborted = True

    @property
    def is_running(self) -> bool:
        return self._running

    # ========================================================================
    # Topological sort
    # ========================================================================

    def _topological_sort(self, target: Optional[str] = None) -> list[str]:
        """Return only target ancestors, not unrelated steps preceding it in a DAG."""
        needed = set(self._modules)
        if target:
            if target not in self._modules:
                raise ValueError(f"Unknown target module: {target}")
            needed = {target}
            frontier = [target]
            while frontier:
                for dependency in self._reverse_dag.get(frontier.pop(), []):
                    if dependency not in needed:
                        needed.add(dependency)
                        frontier.append(dependency)
        # Kahn's algorithm
        in_degree: dict[str, int] = {}
        for mid in self._modules:
            if mid in needed:
                in_degree[mid] = len(self._reverse_dag.get(mid, []))

        queue = deque([mid for mid, deg in in_degree.items() if deg == 0])
        order: list[str] = []

        while queue:
            node = queue.popleft()
            order.append(node)

            if target and node == target:
                return order

            for succ in self._dag.get(node, []):
                if succ not in needed:
                    continue
                in_degree[succ] -= 1
                if in_degree[succ] == 0:
                    queue.append(succ)

        return order

    # ========================================================================
    # Introspection
    # ========================================================================

    def status(self) -> dict[str, str]:
        """Return {module_id: status} for all modules."""
        result = {}
        for mid, module in self._modules.items():
            if self.context.is_complete(mid):
                result[mid] = "completed"
            elif self.context.is_ready(module.required_steps(self.context.adata)):
                result[mid] = "ready"
            else:
                result[mid] = "blocked"
        return result

    def next_ready(self) -> list[str]:
        """Return module_ids that are ready to run but not yet completed."""
        ready = []
        for mid, module in self._modules.items():
            if not self.context.is_complete(mid) and self.context.is_ready(
                module.required_steps(self.context.adata)
            ):
                ready.append(mid)
        return ready

    def all_completed(self) -> bool:
        return all(
            self.context.is_complete(mid) for mid in self._modules
        )
