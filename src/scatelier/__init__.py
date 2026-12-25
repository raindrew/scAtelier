"""scAtelier — Open-source single-cell RNA-seq analysis platform."""

__version__ = "0.1.0"
__author__ = "scAtelier Contributors"

from scatelier.engine.registry import get_module, list_modules, register

__all__ = ["get_module", "list_modules", "register"]
