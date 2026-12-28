"""Exercise first-run recovery without downloading or modifying a user's installation."""

import fcntl
from pathlib import Path
import subprocess
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def setup(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import mac_setup

    def venv(command, *, check):
        assert check and command[1:4] == ["-I", "-m", "venv"]
        python = Path(command[-1]) / "bin/python"
        python.parent.mkdir()
        python.touch(mode=0o700)

    monkeypatch.setattr(mac_setup.subprocess, "run", venv)
    monkeypatch.setattr(mac_setup.shutil, "disk_usage", lambda path: SimpleNamespace(free=8 * 1024**3))
    monkeypatch.setattr(mac_setup, "install", lambda path: None)
    return mac_setup


def test_mac_launcher_is_executable():
    launcher = ROOT / "scatelier.command"
    assert launcher.stat().st_mode & 0o111
    subprocess.run(["/bin/bash", "-n", str(launcher)], check=True)


def test_failed_upgrade_keeps_working_install_and_retry_succeeds(setup, tmp_path, monkeypatch):
    support = tmp_path / "Application Support"
    python, new = setup.prepare(support, unattended=True)
    assert new and python.exists()
    assert setup.prepare(support) == (python, False)
    monkeypatch.setattr(setup, "fingerprint", lambda: "changed")

    def interrupted(path):
        raise subprocess.CalledProcessError(1, "installer")

    with monkeypatch.context() as patch:
        patch.setattr(setup, "install", interrupted)
        with pytest.raises(subprocess.CalledProcessError):
            setup.prepare(support, unattended=True)
    assert list(support.glob("env-*")) == [python.parents[1]]
    assert (support / "current").read_text() == python.parents[1].name
    updated, new = setup.prepare(support, unattended=True)
    assert new and updated != python and python.exists()
    assert setup.prepare(support) == (updated, False)


def test_prompt_cancel_lock_and_insufficient_space(setup, tmp_path, monkeypatch):
    monkeypatch.setattr(setup, "confirm", lambda q: False)
    assert setup.prepare(tmp_path) == (None, False)
    with (tmp_path / "setup.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with pytest.raises(RuntimeError, match="already running"):
            setup.prepare(tmp_path, unattended=True)
    monkeypatch.setattr(setup.shutil, "disk_usage", lambda path: SimpleNamespace(free=0))
    with pytest.raises(RuntimeError, match="4 GB"):
        setup.prepare(tmp_path, unattended=True)
    assert not list(tmp_path.glob("env-*"))


def test_shortcut_does_not_overwrite_desktop_files(setup, tmp_path):
    link = tmp_path / "scAtelier.command"
    link.write_text("mine")
    setup.shortcut(tmp_path)
    assert link.read_text() == "mine"
    link.unlink()
    setup.shortcut(tmp_path)
    assert link.resolve() == ROOT / "scatelier.command"
