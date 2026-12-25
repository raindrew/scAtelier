"""Installation checks isolate user settings and do not claim a fresh OS."""

import json
from pathlib import Path
import runpy
import sys
from types import SimpleNamespace

import pytest


def driver():
    return runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/validate_clean_install.py"))


@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("code", [0, 3, None])
def test_clean_install_drops_developer_environment_and_keeps_gatekeeper_outcome_visible(tmp_path, monkeypatch, code, strict):
    namespace = driver()
    source = tmp_path / "source.app"
    binary = source / "Contents/MacOS/scAtelier"
    binary.parent.mkdir(parents=True)
    binary.write_bytes(b"fixture, not a runnable application")
    output = tmp_path / "isolated"
    calls = []

    def execute(command, **kwargs):
        calls.append((command, kwargs))
        if command[0] == "/usr/sbin/spctl":
            if code is None:
                raise namespace["subprocess"].TimeoutExpired(command, 30)
            return SimpleNamespace(returncode=code, stderr="rejected" if code else "accepted")
        assert "PYTHONPATH" not in kwargs["env"] and "SECRET_CONTEXT" not in kwargs["env"]
        assert kwargs["env"]["PATH"] == "/usr/bin:/bin:/usr/sbin:/sbin"
        directory = Path(command[command.index("--output") + 1])
        directory.mkdir()
        (directory / "self_check.json").write_text(json.dumps({"frozen": True, "success": True, "complete": True}))
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setenv("SECRET_CONTEXT", "do not inherit")
    monkeypatch.setattr(namespace["subprocess"], "run", execute)
    monkeypatch.setattr(sys, "argv",
                        ["validate_clean_install.py", "--app", str(source), "--output", str(output), "--with-gui"])
    if strict:
        sys.argv.append("--require-gatekeeper")
    if strict and code != 0:
        with pytest.raises(SystemExit) as exc:
            namespace["main"]()
        assert exc.value.code == 2
    else:
        namespace["main"]()
    report = json.loads((output / "validation.json").read_text())
    assert report["complete"] and not report["fresh_os_or_other_mac_tested"]
    assert report["functional_checks_passed"] is True
    assert report["local_checks_passed"] is (code == 0)
    assert report["gatekeeper"]["accepted"] is (code == 0)
    assert report["gatekeeper"]["exit_code"] == code
    assert report["gatekeeper"]["status"] == ("not_completed" if code is None else "completed")
    assert "--with-gui" in calls[0][0]


def test_clean_install_rejects_external_application_symlinks(tmp_path):
    namespace = driver()
    app = tmp_path / "app"
    app.mkdir()
    external = tmp_path / "external"
    external.write_text("outside")
    (app / "borrowed").symlink_to(external)
    with pytest.raises(ValueError, match="External application symlink"):
        namespace["inventory"](app)
