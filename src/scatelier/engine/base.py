"""Base module interface — every analysis step inherits from BaseModule."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Optional

import anndata

if TYPE_CHECKING:
    from scatelier.engine.params import ParamDefinition
    from scatelier.engine.progress import ProgressTracker


@dataclass
class Artifact:
    """Serializable description of an output created by a step."""

    kind: str
    path: str = ""
    label: str = ""
    key: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)


@dataclass
class StepResult:
    """Returned by each module's run() method.

    Attributes:
        success: Whether the step completed without errors.
        status: success, warning, failed, or skipped.
        adata: Modified AnnData (or None if no changes).
        artifacts: Named outputs — figures, tables, metrics.
        metrics: Numeric or scalar summary values.
        messages: Informational messages for the user.
        warnings: Non-fatal warnings.
        errors: Fatal error messages (only populated when success=False).
        data_changed: Whether adata needs a new checkpoint. Read-only analyses
            should set False; defaults to True for existing module safety.
    """

    success: bool = True
    status: str = "success"
    adata: Optional[anndata.AnnData] = None
    artifacts: dict[str, Any] = field(default_factory=dict)
    metrics: dict[str, Any] = field(default_factory=dict)
    messages: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    data_changed: bool = True

    @classmethod
    def ok(
        cls,
        adata: Optional[anndata.AnnData] = None,
        artifacts: Optional[dict[str, Any]] = None,
        metrics: Optional[dict[str, Any]] = None,
        messages: Optional[list[str]] = None,
        warnings: Optional[list[str]] = None,
        data_changed: bool = True,
    ) -> "StepResult":
        warning_list = warnings or []
        return cls(
            success=True,
            status="warning" if warning_list else "success",
            adata=adata,
            artifacts=artifacts or {},
            metrics=metrics or {},
            messages=messages or [],
            warnings=warning_list,
            data_changed=data_changed,
        )

    @classmethod
    def fail(cls, errors: list[str], warnings: Optional[list[str]] = None) -> "StepResult":
        return cls(success=False, status="failed", errors=errors, warnings=warnings or [])

    @classmethod
    def skipped(cls, message: str) -> "StepResult":
        return cls(success=True, status="skipped", messages=[message])


class BaseModule(ABC):
    """Every analysis step inherits from this abstract base class.

    Subclasses must define:
        module_id: Unique identifier (e.g. "s02_qc").
        name: Human-readable display name.
        dependencies: module_ids that must complete before this one.
        parameters(): Return parameter definitions for UI and validation.
        run(): Execute the analysis.

    To register a module, decorate the class with @register:

        @register
        class S02QC(BaseModule):
            module_id = "s02_qc"
            ...
    """

    module_id: str
    name: str = ""
    description: str = ""
    dependencies: list[str] = []
    optional_dependencies: list[str] = []
    opt_in: bool = False  # Explicitly targeted tools need not run in the default CLI pipeline.
    category: str = ""  # "io" | "preprocessing" | "integration" | "clustering" |
                        # "annotation" | "deg" | "subcluster" | "trajectory" |
                        # "communication" | "regulatory" | "cross_dataset" | "export"

    @abstractmethod
    def parameters(self) -> dict[str, "ParamDefinition"]:
        """Return parameter definitions for UI auto-generation and validation.

        Returns:
            Dict mapping parameter key -> ParamDefinition.
        """
        ...

    @abstractmethod
    def run(
        self,
        adata: anndata.AnnData,
        params: dict[str, Any],
        output_dir: str,
        progress: Optional["ProgressTracker"] = None,
    ) -> StepResult:
        """Execute the analysis step.

        Args:
            adata: Input AnnData object.
            params: Runtime parameter values {key: value}.
            output_dir: Directory for saving figures/tables/checkpoints.
            progress: Optional progress tracker for UI updates.

        Returns:
            StepResult with modified adata and/or artifacts.
        """
        ...

    def __repr__(self) -> str:
        return f"<{self.__class__.__name__}({self.module_id})>"

    def required_steps(self, adata=None):
        return list(self.dependencies)
