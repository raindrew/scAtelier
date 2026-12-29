"""Runtime environment setup for CLI and GUI entry points."""

from __future__ import annotations

import os
from pathlib import Path
import platform
from importlib.metadata import PackageNotFoundError, version


def analysis_environment() -> dict:
    """Record the local runtime, without machine names, install paths or service settings."""
    from scatelier import __version__

    packages = {}
    for name in ("anndata", "numpy", "scipy", "pandas", "scanpy", "scrublet", "scikit-learn",
                 "igraph", "leidenalg", "umap-learn", "numba", "celltypist", "pyside6", "h5py"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            continue
    return {"scatelier": __version__, "python": platform.python_version(),
            "os": platform.system(), "os_release": platform.mac_ver()[0] or platform.release(),
            "architecture": platform.machine(), "packages": packages}


def configure_runtime_environment() -> None:
    """Set writable cache directories before importing scientific libraries.

    Some desktop launches start with HOME-level cache directories that are not
    writable by the current process. Scanpy imports Matplotlib and Numba-backed
    helpers early, and both can fail or silently prevent module registration if
    their cache directories are unusable.
    """

    cache_root = Path.home() / ".scatelier" / "cache"
    paths = {
        "MPLCONFIGDIR": cache_root / "matplotlib",
        "NUMBA_CACHE_DIR": cache_root / "numba",
        "XDG_CACHE_HOME": cache_root / "xdg",
    }

    for env_key, path in paths.items():
        if not os.environ.get(env_key):
            path.mkdir(parents=True, exist_ok=True)
            os.environ[env_key] = str(path)
