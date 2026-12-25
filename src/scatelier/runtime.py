"""Runtime environment setup for CLI and GUI entry points."""

from __future__ import annotations

import os
from pathlib import Path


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
