"""CLI entry point for scAtelier.

Usage:
    scatelier studio [project]    Launch the desktop GUI
    scatelier run <project>       Execute pipeline from project file
    scatelier demo <folder>       Create a synthetic practice project
    scatelier modules             List available analysis modules
    scatelier check-r             Check R environment
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

import click

from scatelier import __version__
from scatelier.runtime import configure_runtime_environment

configure_runtime_environment()


@click.group()
@click.version_option(__version__, prog_name="scatelier")
def cli():
    """scAtelier — Open-source single-cell RNA-seq analysis platform."""
    pass


@cli.command()
@click.argument("project", required=False, type=click.Path(exists=True, path_type=Path))
def studio(project=None):
    """Launch the desktop, optionally opening a trusted folder or project.scatelier."""
    if project is not None:
        if project.is_file() and project.name == "project.scatelier":
            project = project.parent
        if not (project / "project.scatelier").is_file():
            raise click.BadParameter("Select a project folder or its project.scatelier file.")
        project = str(project.absolute())
    try:
        from scatelier.gui.app import main as gui_main
        print("Launching scAtelier desktop...")
        gui_main(project)
    except ImportError as e:
        click.echo(f"Error: GUI dependencies not installed. {e}", err=True)
        click.echo('From the source folder: python -m pip install ".[full]"', err=True)
        sys.exit(1)


@cli.command()
def register_desktop():
    """Offer scAtelier for project files on this Linux desktop. Does not set a default."""
    if sys.platform != "linux":
        raise click.ClickException("Desktop registration is only available on Linux.")
    import shutil
    import subprocess
    import tempfile

    for tool in ("xdg-mime", "xdg-desktop-menu"):
        if not shutil.which(tool):
            raise click.ClickException("Install xdg-utils first.")
    python = sys.executable
    if not Path(python).is_absolute() or any(c in python for c in '\n\r\t"\\$\u0060%='):
        raise click.ClickException("Use a Python installation path without shell or desktop entry metacharacters.")
    mime = "application/x-scatelier-project"
    with tempfile.TemporaryDirectory() as folder:
        xml = Path(folder) / "scatelier-project.xml"
        xml.write_text(
            '<mime-info xmlns="http://www.freedesktop.org/standards/shared-mime-info">\n'
            f'  <mime-type type="{mime}"><comment>scAtelier project</comment>'
            '<glob pattern="project.scatelier"/></mime-type>\n</mime-info>\n', encoding="utf-8")
        desktop = Path(folder) / "scatelier-studio.desktop"
        desktop.write_text(
            "[Desktop Entry]\nType=Application\nName=scAtelier\nTerminal=false\n"
            f'Exec="{python}" -I -m scatelier.cli.main studio -- %f\n'
            f"MimeType={mime};\nCategories=Science;Education;\n", encoding="utf-8")
        try:
            for command, path in (("xdg-mime", xml), ("xdg-desktop-menu", desktop)):
                subprocess.run([command, "install", "--mode", "user", str(path)], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise click.ClickException(f"Could not finish desktop registration: {exc}") from exc
    click.echo("Choose scAtelier in Open With for a trusted project.scatelier file.")


@cli.command()
@click.argument("destination", type=click.Path(path_type=Path, file_okay=False))
def demo(destination):
    """Create a local practice project in a new directory (synthetic data only)."""
    from scatelier.cli.demo import make_demo

    try:
        project = make_demo(destination, click.echo)
    except FileExistsError as exc:
        raise click.ClickException("Choose a new directory. Existing folders are never replaced.") from exc
    except (OSError, RuntimeError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"Synthetic data only. Open this folder on Home: {project}")
    click.echo("Search MS4A1, CD3D or LYZ to explore the simulated patterns.")


@cli.command()
@click.argument("project_dir", type=click.Path(exists=True))
@click.option("--target", "-t", default=None, help="Target module ID to run up to")
@click.option("--force", "-f", is_flag=True, help="Re-run all steps even if completed")
def run(project_dir: str, target: str, force: bool):
    """Execute analysis pipeline from a project directory.

    PROJECT_DIR must contain a project.scatelier file.
    """
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.pipeline import Pipeline
    from scatelier.engine.registry import list_modules, load_builtin_modules

    load_builtin_modules()

    try:
        ctx = AnalysisContext.load_project_file(project_dir)
    except FileNotFoundError:
        click.echo(f"Error: project.scatelier not found in {project_dir}", err=True)
        sys.exit(1)
    except RuntimeError as exc:
        raise click.ClickException(str(exc)) from exc

    modules = [module for module in list_modules() if not module.opt_in or module.module_id == target]
    if not modules:
        click.echo("Error: No analysis modules registered.", err=True)
        sys.exit(1)

    if ctx.adata is None and ctx.samples:
        from scatelier.engine.modules.s01_load import S01LoadData
        params = {**ctx.params.get("s01_load", {}), "samples": ctx.samples}
        loaded = ctx.execute_module(S01LoadData(), params)
        if not loaded.success:
            raise click.ClickException("; ".join(loaded.errors))

    if getattr(ctx.adata, "isbacked", False) and target not in {"s08_clustering", "s07_assess"}:
        raise click.ClickException("On-demand projects support --target s08_clustering for reference projection or --target s07_assess for read-only integration diagnostics. Use the desktop for exploration/export.")

    def _progress_print(event):
        bar = "█" * (event.percent // 5) + "░" * (20 - event.percent // 5)
        if event.phase == "start":
            click.echo(f"  [{event.module_id}] Starting...")
        elif event.phase == "progress":
            click.echo(f"\r  [{event.module_id}] [{bar}] {event.percent}% {event.message}", nl=False)
        elif event.phase == "complete":
            click.echo(f"\r  [{event.module_id}] OK: {event.message}")
        elif event.phase == "error":
            click.echo(f"\r  [{event.module_id}] Error: {event.message}")

    pipeline = Pipeline(
        modules=modules,
        context=ctx,
        progress_callback=_progress_print,
    )

    status = pipeline.status()
    ready = [mid for mid, s in status.items() if s == "ready"]
    completed = [mid for mid, s in status.items() if s == "completed"]

    click.echo(f"Pipeline status: {len(completed)} completed, {len(ready)} ready")
    click.echo(f"Ready: {', '.join(ready[:10])}")

    try:
        results = pipeline.execute(target=target, force=force)
        ctx.save_project_file()
        for step_id, result in results.items():
            for warning in result.warnings:
                click.echo(f"  [{step_id}] Warning: {warning}", err=True)
        click.echo(f"\nOK: Pipeline complete: {len(results)} steps executed")
    except Exception as e:
        click.echo(f"\nError: Pipeline failed: {e}", err=True)
        ctx.save_project_file()
        sys.exit(1)


@cli.command()
def modules():
    """List all available analysis modules."""
    from scatelier.engine.registry import list_modules, get_categories, load_builtin_modules

    load_builtin_modules()

    for cat in get_categories():
        mods = list_modules(cat)
        click.echo(f"\n[{cat}]")
        for m in mods:
            deps = " → ".join(m.dependencies) if m.dependencies else "(no deps)"
            click.echo(f"  {m.module_id}: {m.name}")
            click.echo(f"    deps: {deps}")


@cli.command()
@click.option("--r-path", default=None, help="Path to Rscript executable")
def check_r(r_path: str):
    """Check R environment and package availability."""
    from scatelier.engine.rbridge.manager import RManager
    from scatelier.engine.rbridge.environment import check_r_environment, missing_packages, REQUIRED_R_PACKAGES

    rm = RManager(r_path=r_path)
    click.echo(f"R path: {rm.r_path}")
    click.echo(f"Available: {rm.available}")
    if rm.version:
        click.echo(f"Version: {rm.version}")

    if rm.available:
        status = check_r_environment(rm.r_path)
        for module, required in REQUIRED_R_PACKAGES.items():
            missing = missing_packages(status, module)
            if missing:
                click.echo(f"  [{module}] Error: Missing: {', '.join(missing)}")
            else:
                click.echo(f"  [{module}] OK: All required packages installed")


@cli.command()
@click.argument("project_dir", type=click.Path())
@click.option("--name", default="My Project", help="Project name")
@click.option("--samples", default="[]", help="JSON sample definitions")
def init(project_dir: str, name: str, samples: str):
    """Initialize a new project directory."""
    from scatelier.engine.context import AnalysisContext

    if (Path(project_dir) / "project.scatelier").exists():
        raise click.ClickException("This project already exists. Open it instead of initializing over it.")

    ctx = AnalysisContext(
        project_dir=project_dir,
        project_name=name,
        output_dir=f"{project_dir}/outputs",
        samples=json.loads(samples),
    )
    ctx.save_project_file()
    click.echo(f"OK: Project created: {project_dir}/project.scatelier")


def main():
    cli()


if __name__ == "__main__":
    main()
