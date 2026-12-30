"""Installation metadata must not promise an unsupported standard-library API."""

import ast
from pathlib import Path
import tomllib

from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet


def test_declared_python_floor_matches_runtime_file_digest_usage():
    root = Path(__file__).resolve().parents[2]
    project = tomllib.loads((root / "pyproject.toml").read_text())["project"]
    supported = SpecifierSet(project["requires-python"])
    assert "3.10" not in supported
    assert "3.11" in supported and "3.13" in supported
    assert "Programming Language :: Python :: 3.10" not in project["classifiers"]


def test_provider_adapters_declare_the_http_client_and_match_desktop_constraints():
    root = Path(__file__).resolve().parents[2]
    extras = tomllib.loads((root / "pyproject.toml").read_text())["project"]["optional-dependencies"]
    pins = dict(line.split("==", 1) for line in (root / "packaging/macos/requirements.txt").read_text().splitlines()
                if "==" in line and not line.startswith("#"))
    assert set(extras["llm"]) <= set(extras["full"])
    requirements = {req.name: req.specifier for req in map(Requirement, extras["llm"])}
    for name in ("openai", "anthropic", "httpx", "requests"):
        assert pins[name] in requirements[name]


def test_source_package_uses_an_explicit_allowlist_not_a_workspace_dump():
    root = Path(__file__).resolve().parents[2]
    settings = tomllib.loads((root / "pyproject.toml").read_text())["tool"]["hatch"]["build"]
    included = set(settings["targets"]["sdist"]["include"])
    assert {"/src", "/scripts", "/docs", "/LICENSE", "/pyproject.toml"} <= included
    assert not {"/", "/*", "/validation_runs", "/dist", "/outputs", "/clean_install"} & included


def test_mac_app_does_not_promise_older_macos_than_its_current_qt_build():
    root = Path(__file__).resolve().parents[2]
    spec = ast.parse((root / "packaging/macos/scatelier.spec").read_text())
    bundle = next(node for node in ast.walk(spec) if isinstance(node, ast.Call)
                  and isinstance(node.func, ast.Name) and node.func.id == "BUNDLE")
    info = next(item.value for item in bundle.keywords if item.arg == "info_plist")
    minimum = next(value for key, value in zip(info.keys, info.values)
                   if ast.literal_eval(key) == "LSMinimumSystemVersion")
    assert ast.literal_eval(minimum) == "15.0"
