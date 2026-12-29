"""Builds must carry working modules/resources and current license evidence."""

from email.message import Message
import ast
import json
from pathlib import Path
import runpy
from types import SimpleNamespace
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def license_build(tmp_path):
    tool = SimpleNamespace(**runpy.run_path(str(ROOT / "scripts/third_party_inventory.py")))
    project = tmp_path / "project"
    (project / "docs").mkdir(parents=True)
    config = project / "pyproject.toml"
    config.write_text('[project]\ndependencies=["example>=1"]\n[project.optional-dependencies]\nfull=[]\n')
    installed = tmp_path / "installed"
    installed.mkdir()
    (installed / "LICENSE").write_text("Original third-party license and copyright\n")
    info = Message()
    info["License-Expression"] = "MIT"
    distribution = SimpleNamespace(version="1.0", metadata=info, requires=[], files=[Path("LICENSE")],
                                   locate_file=lambda name: installed / name)
    def lookup(name):
        return distribution
    report = tool.collect(config, lookup=lookup)
    (project / "docs/THIRD_PARTY_INVENTORY.json").write_text(json.dumps(report))
    bundle = tmp_path / "bundle"
    tool.write_bundle(report, bundle, lookup=lookup)
    return tool, config, bundle, distribution, lookup, installed


def test_license_build_accepts_matching_current_environment(license_build):
    tool, config, bundle, _, lookup, _ = license_build
    assert tool.verify_build_bundle(config, bundle, lookup=lookup)["dependencies"][0]["name"] == "example"


def test_license_build_rejects_upgraded_installed_package_even_when_jsons_agree(license_build):
    tool, config, bundle, distribution, lookup, _ = license_build
    distribution.version = "1.1"
    with pytest.raises(ValueError, match="Installed packages"):
        tool.verify_build_bundle(config, bundle, lookup=lookup)


def test_license_build_rejects_changed_original_license(license_build):
    tool, config, bundle, _, lookup, installed = license_build
    (installed / "LICENSE").write_text("Changed upstream license")
    with pytest.raises(ValueError, match="Installed packages"):
        tool.verify_build_bundle(config, bundle, lookup=lookup)


def test_license_build_rejects_changed_or_missing_bundle_text(license_build):
    tool, config, bundle, _, lookup, _ = license_build
    (bundle / "example/LICENSE").write_text("Altered copy")
    with pytest.raises(ValueError, match="Missing or altered"):
        tool.verify_build_bundle(config, bundle, lookup=lookup)
    (bundle / "example/LICENSE").unlink()
    with pytest.raises(ValueError, match="Missing or altered"):
        tool.verify_build_bundle(config, bundle, lookup=lookup)


def test_license_build_rejects_symlinked_text(license_build):
    tool, config, bundle, _, lookup, installed = license_build
    (bundle / "example/LICENSE").unlink()
    (bundle / "example/LICENSE").symlink_to(installed / "LICENSE")
    with pytest.raises(ValueError, match="Missing or altered"):
        tool.verify_build_bundle(config, bundle, lookup=lookup)


def test_desktop_spec_collects_dynamic_modules_and_bibliography_without_obsolete_interfaces():
    spec = (ROOT / "packaging/macos/scatelier.spec").read_text()
    compile(spec, "scatelier.spec", "exec")
    assert "collect_submodules('scatelier')" in spec
    assert "scatelier/resources" in spec and "copy_metadata" in spec
    references = ROOT / "src/scatelier/engine/shared"
    for profile in references.glob("*_v*.json"):
        assert f"'scatelier/engine/shared/{profile.name}'), 'scatelier/engine/shared'" in spec
    assert "verify_build_bundle" in spec
    assert "PYZ(a.pure)" in spec and "COLLECT(" in spec
    assert "a.zipped_data" not in spec and "a.zipfiles" not in spec and "cipher=" not in spec


def test_desktop_does_not_filter_native_webengine_internal_objects_globally():
    source = (ROOT / "src/scatelier/gui/app.py").read_text()
    assert "installEventFilter" not in source
    assert "WheelBlocker" not in source
    controls = (ROOT / "src/scatelier/gui/widgets/controls.py").read_text()
    assert all(name in controls for name in ("NoWheelComboBox", "NoWheelSpinBox", "NoWheelDoubleSpinBox"))


def test_numba_packages_load_source_instead_of_relative_filename_pyz_code():
    tree = ast.parse((ROOT / "packaging/macos/scatelier.spec").read_text())
    analysis = next(node for node in ast.walk(tree) if isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Name) and node.func.id == "Analysis")
    modes = ast.literal_eval(next(item.value for item in analysis.keywords if item.arg == "module_collection_mode"))
    for name in ("scanpy", "fast_array_utils", "pynndescent", "umap", "decoupler", "scTenifold"):
        assert modes[name] == "py", "Numba must see a real source filename in a moved, cache-restricted app"


@pytest.mark.parametrize("success, code", [(True, 0), (False, 2)])
def test_selfcheck_launcher_returns_diagnostic_status_without_launching_normal_gui(monkeypatch, tmp_path, success, code):
    import scatelier_app
    import scatelier.runtime
    import scatelier.selfcheck

    observed = []
    monkeypatch.setattr(sys, "argv", ["scatelier", "--self-check", "--output", str(tmp_path / "diagnostics")])
    monkeypatch.setattr(scatelier_app.multiprocessing, "freeze_support", lambda: None)
    monkeypatch.setattr(scatelier.runtime, "configure_runtime_environment", lambda: None)
    monkeypatch.setattr(scatelier.selfcheck, "run_self_check", lambda path, **options: observed.append((path, options)) or {"success": success})
    with pytest.raises(SystemExit) as exc:
        scatelier_app.main()
    assert exc.value.code == code
    assert observed == [(tmp_path / "diagnostics", {"with_gui": False})]


def test_selfcheck_never_overwrites_an_existing_directory(tmp_path):
    from scatelier.selfcheck import run_self_check
    (tmp_path / "keep.txt").write_text("original")
    with pytest.raises(FileExistsError):
        run_self_check(tmp_path)
    assert (tmp_path / "keep.txt").read_text() == "original"


def test_render_check_rejects_blank_images_and_ignores_colorbar_pixels():
    from PySide6.QtGui import QColor, QImage
    from scatelier.selfcheck import _foreground_pixels

    image = QImage(640, 480, QImage.Format_RGBA8888)
    image.fill(QColor("white"))
    assert _foreground_pixels(image) == 0
    for x in range(580, 600):
        for y in range(100, 200):
            image.setPixelColor(x, y, QColor("red"))
    assert _foreground_pixels(image) == 0
    for x in range(250, 260):
        for y in range(200, 210):
            image.setPixelColor(x, y, QColor("red"))
    assert _foreground_pixels(image) == 100


def test_aborted_selfcheck_leaves_an_explicit_incomplete_report(monkeypatch, tmp_path):
    import scatelier.selfcheck

    def abort():
        raise SystemExit(17)
    monkeypatch.setattr(scatelier.selfcheck, "_inventory", abort)
    with pytest.raises(SystemExit):
        scatelier.selfcheck.run_self_check(tmp_path / "diagnostics")
    report = json.loads((tmp_path / "diagnostics/self_check.json").read_text())
    assert not report["success"] and not report["complete"]
    assert report["running_check"] == "distribution_metadata"
