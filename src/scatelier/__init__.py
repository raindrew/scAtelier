"""scAtelier — Open-source single-cell RNA-seq analysis platform."""

__version__ = "0.2.0b1"
__author__ = "scAtelier Contributors"

from scatelier.engine.registry import get_module, list_modules, register

__all__ = ["get_module", "list_modules", "register"]
