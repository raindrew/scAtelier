"""R environment checker — verify required R packages are installed."""

from __future__ import annotations

import subprocess
import os
from pathlib import Path

# Required R packages for each analysis module
REQUIRED_R_PACKAGES: dict[str, list[str]] = {
    "soupx": ["SoupX", "Matrix", "jsonlite"],
    "cellchat": ["CellChat", "Seurat", "dplyr", "jsonlite"],
    "monocle3": ["monocle3", "dplyr", "Seurat"],
    "sctenifoldknk": ["scTenifoldKnk"],
    "seurat": ["Seurat", "dplyr", "jsonlite", "ggplot2", "patchwork", "Matrix"],
}

# Optional but recommended
OPTIONAL_R_PACKAGES = [
    "DoubletFinder", "CellChat", "ComplexHeatmap", "MAST",
    "pheatmap", "SeuratDisk", "zellkonverter",
]


def user_library() -> Path:
    return Path.home() / ".scatelier" / "R" / "library"


def r_environment() -> dict[str, str]:
    """Add private libraries without replacing R's version-specific user library."""
    env = os.environ.copy()
    paths = [env.get("SCATELIER_R_LIBS"), str(user_library()), env.get("R_LIBS")]
    env["R_LIBS"] = os.pathsep.join(path for path in paths if path)
    return env


def prepare_soupx(r_path: str) -> None:
    """Called only after explicit consent; no project values enter the R command."""
    library = user_library()
    library.mkdir(parents=True, exist_ok=True)
    script = """
packages <- commandArgs(trailingOnly=TRUE)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) {
    install.packages(missing, lib=Sys.getenv("SCATELIER_INSTALL_DIR"),
                     repos="https://cloud.r-project.org", dependencies=NA,
                     type=if (Sys.info()[["sysname"]] == "Darwin") "binary" else getOption("pkgType"))
}
"""
    packages = REQUIRED_R_PACKAGES["soupx"]
    env = r_environment()
    env["SCATELIER_INSTALL_DIR"] = str(library)
    subprocess.run([r_path, "--vanilla", "-e", script, *packages], env=env, cwd=library,
                   capture_output=True, text=True, timeout=900, check=True)
    # install.packages may exit successfully despite a download or dependency failure.
    missing = missing_packages(check_r_environment(r_path, packages), "soupx")
    if missing:
        raise RuntimeError(", ".join(missing))


def check_r_environment(
    r_path: str = "Rscript",
    packages: list[str] | None = None,
) -> dict[str, bool]:
    """Check which R packages are installed.

    Args:
        r_path: Path to Rscript executable.

    Returns:
        {package_name: installed_bool} for all required and optional packages.
    """
    r_script = """
check_pkg <- function(pkg) {
  cat(sprintf("%s:%s\\n", pkg, requireNamespace(pkg, quietly = TRUE)))
}
packages <- strsplit(commandArgs(trailingOnly = TRUE)[1], ",")[[1]]
invisible(lapply(packages, check_pkg))
"""
    all_packages = []
    for pkgs in REQUIRED_R_PACKAGES.values():
        all_packages.extend(pkgs)
    all_packages.extend(OPTIONAL_R_PACKAGES)
    all_packages = sorted(set(all_packages if packages is None else packages))

    try:
        result = subprocess.run(
            [r_path, "--vanilla", "-e", r_script, ",".join(all_packages)],
            capture_output=True, text=True, timeout=30,
            env=r_environment(),
        )
        if result.returncode != 0:
            return {pkg: False for pkg in all_packages}

        status: dict[str, bool] = {}
        for line in result.stdout.strip().split("\n"):
            line = line.strip()
            if ":" in line and not line.startswith(">"):
                parts = line.split(":", 1)
                if len(parts) == 2:
                    status[parts[0].strip()] = parts[1].strip() == "TRUE"

        # Fill in missing
        for pkg in all_packages:
            status.setdefault(pkg, False)

        return status
    except Exception:
        return {pkg: False for pkg in all_packages}


def missing_packages(status: dict[str, bool], module: str) -> list[str]:
    """Return list of missing required packages for a given module."""
    required = REQUIRED_R_PACKAGES.get(module, [])
    return [pkg for pkg in required if not status.get(pkg, False)]


def format_install_instructions(missing: list[str]) -> str:
    """Generate R install instructions for missing packages."""
    if not missing:
        return ""
    quoted = ", ".join(f'"{p}"' for p in missing)
    return f'install.packages(c({quoted}), repos = "https://cloud.r-project.org")'
