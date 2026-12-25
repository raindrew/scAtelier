"""R subprocess manager — find R, run scripts, handle errors.

Supports three tiers of R runtime:
    1. System R (user provides via PATH or SCATELIER_R_PATH env var)
    2. Bundled R (PyInstaller .app bundle, Resources/R/)
    3. Conda R (common in bioinformatics environments)

R scripts live in r_scripts/ at the project root (or alongside the
installed package). The manager resolves their location at runtime.
"""

from __future__ import annotations

import logging
import os
import subprocess
import sys
from pathlib import Path
from typing import Optional

from scatelier.engine.errors import RSubprocessError
from scatelier.engine.rbridge.environment import r_environment

logger = logging.getLogger(__name__)


class RManager:
    """Manages R subprocess execution with cross-platform R path resolution."""

    def __init__(self, r_path: Optional[str] = None):
        self.r_path = r_path or self._find_r()
        self.scripts_dir = self._find_scripts_dir()
        self._package_cache: dict[str, bool] = {}

    # ====================================================================
    # R path resolution
    # ====================================================================

    def _find_r(self) -> str:
        """Search for Rscript executable.

        Priority order:
            1. SCATELIER_R_PATH environment variable
            2. Bundled R in PyInstaller .app bundle
            3. System Rscript on PATH
            4. Common install locations
        """
        # 1) Environment variable
        env_r = os.environ.get("SCATELIER_R_PATH", "")
        if env_r and Path(env_r).exists():
            return env_r

        # 2) Bundled R (PyInstaller _MEIPASS)
        if getattr(sys, "_MEIPASS", None):
            meipass = Path(sys._MEIPASS)
            candidates = [
                meipass / "R" / "bin" / "Rscript",
                meipass / ".." / "Resources" / "R" / "bin" / "Rscript",
            ]
            for c in candidates:
                resolved = c.resolve()
                if resolved.exists():
                    return str(resolved)

        # 3) System PATH
        import shutil
        system_r = shutil.which("Rscript")
        if system_r:
            return system_r

        # 4) Common install locations
        if sys.platform == "darwin":
            common = [
                "/usr/local/bin/Rscript",
                "/opt/homebrew/bin/Rscript",
                "/Library/Frameworks/R.framework/Resources/bin/Rscript",
            ]
        elif sys.platform == "win32":
            common = [
                r"C:\Program Files\R\R-4.4\bin\Rscript.exe",
                r"C:\Program Files\R\R-4.3\bin\Rscript.exe",
            ]
        else:
            common = [
                "/usr/bin/Rscript",
                "/usr/local/bin/Rscript",
            ]

        for c in common:
            if Path(c).exists():
                return c

        # Fallback — will fail with a clear error when used
        return "Rscript"

    # ====================================================================
    # Script directory resolution
    # ====================================================================

    def _find_scripts_dir(self) -> Path:
        """Locate the r_scripts/ directory."""
        # 1) Environment variable
        env_d = os.environ.get("SCATELIER_R_SCRIPTS_DIR", "")
        if env_d and Path(env_d).is_dir():
            return Path(env_d)

        # 2) Installed wheel resources, then the development checkout.
        installed = Path(__file__).resolve().parents[2] / "r_scripts"
        if installed.is_dir():
            return installed
        pkg_dir = Path(__file__).resolve().parents[4]
        scripts = pkg_dir / "r_scripts"
        if scripts.is_dir():
            return scripts

        # 3) PyInstaller bundle
        if getattr(sys, "_MEIPASS", None):
            bundle_scripts = Path(sys._MEIPASS) / "r_scripts"
            if bundle_scripts.is_dir():
                return bundle_scripts

        # 4) Relative to cwd (development mode)
        cwd_scripts = Path.cwd() / "r_scripts"
        if cwd_scripts.is_dir():
            return cwd_scripts

        return scripts  # Will fail with clear error when scripts are missing

    # ====================================================================
    # Execution
    # ====================================================================

    def run(
        self,
        script_name: str,
        args: Optional[list[str]] = None,
        timeout: int = 1800,
        cwd: Optional[str] = None,
    ) -> subprocess.CompletedProcess:
        """Execute an R script.

        Args:
            script_name: Name of the .R file (without extension or with).
            args: Command-line arguments passed to the R script.
            timeout: Max seconds to wait.
            cwd: Working directory for the subprocess.

        Returns:
            subprocess.CompletedProcess with .stdout and .stderr.

        Raises:
            RSubprocessError: If the R process fails.
        """
        if not script_name.endswith(".R"):
            script_name = f"{script_name}.R"

        script_path = self.scripts_dir / script_name
        if not script_path.exists():
            raise RSubprocessError(
                script_name, -1,
                f"R script not found: {script_path}\n"
                f"Searched in: {self.scripts_dir}"
            )

        cmd = [self.r_path, "--vanilla", str(script_path)] + (args or [])
        logger.info(f"Running R: {' '.join(cmd[:5])}...")

        try:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=timeout,
                cwd=cwd,
                env=r_environment(),
            )
        except subprocess.TimeoutExpired:
            raise RSubprocessError(
                script_name, -1, f"R script timed out after {timeout}s"
            )
        except FileNotFoundError:
            raise RSubprocessError(
                script_name, -1,
                f"Rscript not found at '{self.r_path}'. "
                f"Install R or set SCATELIER_R_PATH."
            )

        if result.returncode != 0:
            raise RSubprocessError(script_name, result.returncode, result.stderr)

        return result

    # ====================================================================
    # Convenience methods for common R scripts
    # ====================================================================

    def run_cellchat(
        self,
        expr_csv: str,
        meta_csv: str,
        out_dir: str,
        n_permutations: int = 100,
        random_seed: int = 123,
        min_cells: int = 10,
    ) -> subprocess.CompletedProcess:
        """Run CellChat v2 communication inference."""
        return self.run("cellchat_v2", [expr_csv, meta_csv, out_dir, str(random_seed),
                                        str(min_cells), str(n_permutations)])

    # ====================================================================
    # R availability
    # ====================================================================

    @property
    def available(self) -> bool:
        """Check if R is usable."""
        try:
            result = subprocess.run(
                [self.r_path, "--version"],
                capture_output=True, text=True, timeout=10,
            )
            return result.returncode == 0
        except Exception:
            return False

    @property
    def version(self) -> Optional[str]:
        """Get R version string."""
        try:
            result = subprocess.run(
                [self.r_path, "--version"],
                capture_output=True, text=True, timeout=10,
            )
            if result.returncode == 0:
                return result.stdout.split("\n")[0].strip()
        except Exception:
            pass
        return None
