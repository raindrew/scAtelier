"""Offline checks for local and frozen builds; no user project is opened."""

from importlib import import_module, metadata
from importlib.resources import files
import json
from pathlib import Path
import sys
import time


def _inventory():
    if getattr(sys, "frozen", False):
        return json.loads((Path(sys._MEIPASS) / "docs/THIRD_PARTY_INVENTORY.json").read_text())
    root = Path(__file__).resolve().parents[2]
    path = root / "docs/THIRD_PARTY_INVENTORY.json"
    text = path.read_text() if path.exists() else files("scatelier").joinpath("THIRD_PARTY_INVENTORY.json").read_text()
    return json.loads(text)


def _foreground_pixels(image):
    """Inspect the plot area, excluding the color bar and window decorations."""
    import numpy as np
    from PySide6.QtGui import QImage

    rgba = image.convertToFormat(QImage.Format_RGBA8888)
    width, height = rgba.width(), rgba.height()
    rows = np.frombuffer(rgba.constBits(), dtype=np.uint8).reshape(height, rgba.bytesPerLine())
    pixels = rows[:, :width * 4].reshape(height, width, 4)
    plot = pixels[height // 8:height * 7 // 8, width // 8:width * 3 // 4, :3].astype(np.int16)
    return int(((plot[:, :, 0] > 120) & (plot[:, :, 0] > plot[:, :, 1] + 30)
                & (plot[:, :, 0] > plot[:, :, 2] + 30)).sum())


def run_self_check(directory, *, with_gui=False):
    """Write only diagnostic output, using synthetic counts rather than user data."""
    from scatelier import __version__

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    results = []
    report = {"format_version": 1, "success": False, "complete": False,
        "version": __version__, "frozen": bool(getattr(sys, "frozen", False)), "checks": results,
        "scope": "Offline local build diagnostics; no user project, remote model, or external R analysis is used."}

    def save_report():
        temporary = directory / ".self_check.json.tmp"
        temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        temporary.replace(directory / "self_check.json")

    save_report()

    def perform(name, action):
        started = time.monotonic()
        report["running_check"] = name
        save_report()
        try:
            details = action()
            results.append({"name": name, "success": True, "details": details,
                            "seconds": round(time.monotonic() - started, 3)})
        except Exception as exc:
            results.append({"name": name, "success": False, "error": str(exc),
                            "seconds": round(time.monotonic() - started, 3)})
        save_report()

    def modules():
        from scatelier.engine.registry import BUILTIN_MODULES, list_modules, load_builtin_modules
        for name in BUILTIN_MODULES:
            import_module("scatelier.engine.modules." + name)
        load_builtin_modules()
        registered = [item.module_id for item in list_modules()]
        if len(registered) < len(BUILTIN_MODULES):
            raise RuntimeError("Some built-in analysis modules were not registered.")
        return registered

    def resources():
        from scatelier.engine.citations import generate_bibtex, registry
        from scatelier.engine.rbridge.manager import RManager
        citations = registry()
        if citations["anndata"]["DOI"] != "10.21105/joss.04371" or "2024" not in generate_bibtex({"anndata": "test"}):
            raise RuntimeError("The citation resource does not match the maintained bibliography.")
        scripts = RManager().scripts_dir
        if not all((scripts / name).is_file() for name in ("soupx.R", "cellchat_v2.R")):
            raise RuntimeError("Optional R adapter scripts are missing.")
        return {"citation_records": len(citations), "r_adapter_files": 2, "r_packages_executed": False}

    def versions():
        records = _inventory()["dependencies"]
        observed = {item["name"]: metadata.version(item["name"]) for item in records}
        if getattr(sys, "frozen", False):
            wrong = [item["name"] for item in records if observed[item["name"]] != item["version"]]
            if wrong:
                raise RuntimeError("Packaged distribution versions do not match the build inventory: " + ", ".join(wrong))
        return observed

    def analysis():
        import anndata
        import numpy as np
        import pandas as pd
        from scatelier.engine.registry import get_module

        rng = np.random.default_rng(42)
        data = anndata.AnnData(rng.negative_binomial(5, .3, (100, 100)).astype("float32"),
            obs=pd.DataFrame({"sample": ["synthetic"] * 100}, index=[f"cell{i}" for i in range(100)]),
            var=pd.DataFrame(index=["MT-CO1", *[f"gene{i}" for i in range(99)]]))
        output = directory / "synthetic_analysis"
        output.mkdir()
        for module_id, params in (
            ("s02_qc", {}),
            ("s05_normalize", {"n_hvg": 40, "hvg_flavor": "seurat"}),
            ("s07_batch", {"batch_enabled": False, "n_pcs": 10, "hvg_number": 40, "dims": "1:10"}),
            ("s08_clustering", {"n_neighbors": 5, "n_pcs": 10, "leiden_resolution": .3}),
        ):
            module = get_module(module_id)
            if module is None:
                raise RuntimeError("Analysis module missing: " + module_id)
            result = module.run(data, params, str(output))
            if not result.success:
                raise RuntimeError(module_id + ": " + "; ".join(result.errors))
            data = result.adata if result.adata is not None else data
        if data.obsm["X_umap"].shape != (100, 2) or not np.isfinite(data.obsm["X_umap"]).all():
            raise RuntimeError("The packaged analysis did not produce finite UMAP coordinates.")
        return {"cells": data.n_obs, "features": data.n_vars, "clusters": data.obs["leiden"].nunique(),
                "scope": "Synthetic functional check, not a biological validation."}

    perform("analysis_modules", modules)
    perform("bundled_resources", resources)
    perform("distribution_metadata", versions)
    if getattr(sys, "frozen", False):
        def locations():
            root = Path(sys.executable).resolve().parents[2]
            observed = {name: str(Path(import_module(name).__file__).resolve())
                        for name in ("scanpy", "anndata", "numpy", "scipy", "PySide6")}
            if any(not Path(path).is_relative_to(root) for path in observed.values()):
                raise RuntimeError("The application imported a scientific/GUI module from outside its bundle.")
            return {"executable": sys.executable, "application_root": str(root), "modules": observed,
                    "scope": "Module origin check on this host, not a clean operating-system validation."}
        perform("runtime_locations", locations)
    perform("synthetic_workflow", analysis)
    if with_gui:
        def gui():
            import numpy as np
            from PySide6.QtCore import QCoreApplication, QEvent
            from PySide6.QtWidgets import QApplication
            from scatelier.gui.app import create_app
            from scatelier.gui.widgets.webgl_scatter import WebGLScatter

            app = QApplication.instance() or create_app()
            view = WebGLScatter()
            view.resize(640, 480)
            failures = []
            view.render_error.connect(failures.append)
            view.show()
            try:
                view.render_cells(np.array([[0, 0], [1, 1], [2, 0], [1, -1]], dtype="float32"),
                                  np.array(["A", "A", "B", "B"]), expression=np.array([1, 0, 2, 0]))
                deadline = time.monotonic() + 30
                while not failures and not view.last_rendered_generation and time.monotonic() < deadline:
                    app.processEvents()
                    time.sleep(.01)
                if failures or not view.last_rendered_generation:
                    raise RuntimeError("WebGL view failed to render: " + "; ".join(failures))
                foreground = 0
                deadline = time.monotonic() + 10
                while foreground < 6 and time.monotonic() < deadline:
                    app.processEvents()
                    time.sleep(.05)
                    frame = view.grab()
                    foreground = _foreground_pixels(frame.toImage())
                if not frame.save(str(directory / "webgl.png")):
                    raise RuntimeError("Could not save the render check.")
                if foreground < 6:
                    raise RuntimeError("The renderer acknowledged the update, but no highlighted-cell pixels were visible.")
                return {"points": view.last_point_count, "rendered_generation": view.last_rendered_generation,
                        "highlight_pixels": foreground}
            finally:
                view.close()
                view.deleteLater()
                QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
                app.processEvents()
        perform("qt_webgl", gui)
        def desktop():
            from PySide6.QtCore import QCoreApplication, QEvent
            from PySide6.QtWidgets import QApplication
            from scatelier.engine.shared import i18n
            from scatelier.gui.app import MainWindow
            from scatelier.gui.appearance import GlassSurface

            app = QApplication.instance()
            previous = i18n._current_language
            snapshots = []
            try:
                for language in ("en", "zh"):
                    i18n._current_language = language
                    window = MainWindow()
                    try:
                        window.resize(1200, 820)
                        window.show()
                        app.processEvents()
                        surfaces = len(window.findChildren(GlassSurface))
                        if surfaces < 1 or window._nav_tree.topLevelItemCount() < 10:
                            raise RuntimeError("The desktop navigation/material controls are missing.")
                        name = f"desktop_{language}.png"
                        if not window.grab().save(str(directory / name)):
                            raise RuntimeError("Could not save the desktop first-launch view.")
                        snapshots.append({"language": language, "image": name, "glass_surfaces": surfaces})
                    finally:
                        window.close()
                        window.deleteLater()
                        QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
                        app.processEvents()
            finally:
                i18n._current_language = previous
            return {"views": snapshots, "scope": "Native first-launch views, not a physical-mouse analysis workflow."}
        perform("desktop_first_launch", desktop)
    report.update(success=all(item["success"] for item in results), complete=True)
    report.pop("running_check", None)
    save_report()
    return report
