"""Native scAtelier desktop launcher used by PyInstaller and local runs."""

import multiprocessing
import sys


def main():
    """Launch the PySide6 desktop application."""
    multiprocessing.freeze_support()
    if "--self-check" in sys.argv:
        import argparse
        from pathlib import Path
        from scatelier.runtime import configure_runtime_environment

        parser = argparse.ArgumentParser(description="Offline scAtelier build diagnostics")
        parser.add_argument("--self-check", action="store_true")
        parser.add_argument("--output", type=Path, required=True)
        parser.add_argument("--with-gui", action="store_true")
        args = parser.parse_args()
        configure_runtime_environment()
        from scatelier.selfcheck import run_self_check
        report = run_self_check(args.output, with_gui=args.with_gui)
        raise SystemExit(0 if report["success"] else 2)
    from scatelier.gui.app import main as launch_gui

    launch_gui()


if __name__ == "__main__":
    main()
