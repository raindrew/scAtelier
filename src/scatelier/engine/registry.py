"""Module registry — discover and register analysis modules."""

from __future__ import annotations

from typing import Optional

import importlib
import logging

from scatelier.engine.base import BaseModule

_log = logging.getLogger(__name__)

BUILTIN_MODULES = [
    "s01_load", "s02_qc", "s02_ambient", "s03_doublets", "s04_filter",
    "s05_normalize", "s06_cell_cycle", "s07_batch", "s07_assess",
    "s08_clustering", "s09_markers", "s10_annotation",
    "s11_module_scores", "s12_subcluster",
    "s13_deg", "s14_gsea", "s15_gene_panel",
    "s16_trajectory", "s17_cellchat", "s18_knk",
    "s19_export", "s20_llm",
]

# Global registry (populated by @register decorator and plugin loading)
_registry: dict[str, BaseModule] = {}
_modules_by_category: dict[str, list[BaseModule]] = {}


def register(module_cls: type) -> type:
    """Decorator: register a BaseModule subclass.

    Usage:
        @register
        class S02QC(BaseModule):
            module_id = "s02_qc"
            ...
    """
    module_id = getattr(module_cls, "module_id", None)
    if not module_id:
        raise ValueError(
            f"{module_cls.__name__} must define a 'module_id' class attribute"
        )
    instance = module_cls()
    _registry[instance.module_id] = instance
    category = instance.category or "uncategorized"
    _modules_by_category.setdefault(category, []).append(instance)
    return module_cls


def get_module(module_id: str) -> Optional[BaseModule]:
    """Retrieve a registered module by ID."""
    return _registry.get(module_id)


def list_modules(category: Optional[str] = None) -> list[BaseModule]:
    """List all registered modules, optionally filtered by category.

    Categories:
        io, preprocessing, integration, clustering, annotation,
        deg, subcluster, trajectory, communication, regulatory,
        cross_dataset, export
    """
    if category:
        return list(_modules_by_category.get(category, []))
    return list(_registry.values())


def get_categories() -> list[str]:
    """Return sorted list of module categories."""
    return sorted(_modules_by_category.keys())


def clear_registry() -> None:
    """Clear all registered modules (mainly for testing)."""
    _registry.clear()
    _modules_by_category.clear()


class ModuleRegistry:
    """Class-based interface for the module registry (used by plugins)."""

    @staticmethod
    def register(module_cls: type) -> type:
        return register(module_cls)

    @staticmethod
    def get(module_id: str) -> Optional[BaseModule]:
        return get_module(module_id)

    @staticmethod
    def list(category: Optional[str] = None) -> list[BaseModule]:
        return list_modules(category)

    @staticmethod
    def categories() -> list[str]:
        return get_categories()

    @staticmethod
    def count() -> int:
        return len(_registry)


def load_builtin_modules() -> None:
    """Import built-in analysis modules so their @register decorators run.

    Tests and plugins may clear the registry after modules are already imported.
    In that case decorators do not run again, so we also re-register discovered
    BaseModule subclasses that are missing from the live registry.
    """
    for module_name in BUILTIN_MODULES:
        try:
            module = importlib.import_module(f"scatelier.engine.modules.{module_name}")
            _restore_registered_classes(module)
        except Exception as exc:
            _log.warning("Module %s not loaded: %s", module_name, exc)


def _restore_registered_classes(module) -> None:
    for value in vars(module).values():
        if not isinstance(value, type):
            continue
        if not issubclass(value, BaseModule) or value is BaseModule:
            continue
        module_id = getattr(value, "module_id", "")
        if not module_id or module_id in _registry:
            continue
        instance = value()
        _registry[instance.module_id] = instance
        category = instance.category or "uncategorized"
        if all(existing.module_id != instance.module_id for existing in _modules_by_category.get(category, [])):
            _modules_by_category.setdefault(category, []).append(instance)
