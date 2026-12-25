"""Check likely build blockers before installing the full test environment."""

import os
from pathlib import Path
import shlex
import shutil
import sys
import sysconfig


def main():
    if sys.platform != "linux":
        print("This preflight is for Linux only. For macOS, follow the Mac quick start.")
        return 2
    compiler = shlex.split(os.environ.get("CXX") or sysconfig.get_config_var("CXX") or "g++")
    includes = {Path(sysconfig.get_path(key)) for key in ("include", "platinclude")}
    missing = []
    if not compiler or not shutil.which(compiler[0]):
        missing.append("C++ compiler: " + " ".join(compiler))
    if not any((folder / "Python.h").is_file() for folder in includes):
        missing.append("Python.h for " + sys.executable)
    if missing:
        version = f"{sys.version_info.major}.{sys.version_info.minor}"
        print("Missing build prerequisites: " + ", ".join(missing))
        print("Debian/Ubuntu with system Python: sudo apt-get install "
              f"build-essential python{version}-dev python{version}-venv")
        print("For other Python distributions use their matching development headers.")
        return 1
    print("C++ compiler and Python.h found. This does not verify the desktop or Python packages.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
