"""Computation engine — independent of GUI/CLI layers."""

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.pipeline import Pipeline
from scatelier.engine.registry import (
    ModuleRegistry,
    get_module,
    list_modules,
    load_builtin_modules,
    register,
)
from scatelier.engine.params import ParamDefinition, ParamSet
from scatelier.engine.progress import ProgressEvent, ProgressTracker

__all__ = [
    "AnalysisContext",
    "BaseModule",
    "ModuleRegistry",
    "ParamDefinition",
    "ParamSet",
    "Pipeline",
    "ProgressEvent",
    "ProgressTracker",
    "StepResult",
    "get_module",
    "list_modules",
    "load_builtin_modules",
    "register",
]
