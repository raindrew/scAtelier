"""Exercise the pre-install check even on a Mac without a Linux compiler."""

from pathlib import Path
import runpy
import shutil
import sys
import sysconfig
import subprocess
from xml.etree import ElementTree

from click.testing import CliRunner

from scatelier.cli.main import cli


def test_desktop_launcher_only_registers_for_current_user(monkeypatch):
    calls = {}

    def capture(argv, check):
        assert check and argv[1:4] == ["install", "--mode", "user"]
        calls[argv[0]] = Path(argv[4]).read_text()

    monkeypatch.setattr(subprocess, "run", capture)
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(sys, "executable", "/opt/test env/bin/python")
    monkeypatch.setattr(shutil, "which", lambda name: name)
    result = CliRunner().invoke(cli, ["register-desktop"])
    assert result.exit_code == 0, result.output
    assert set(calls) == {"xdg-mime", "xdg-desktop-menu"}
    assert ElementTree.fromstring(calls["xdg-mime"])[0][1].attrib == {"pattern": "project.scatelier"}
    assert 'Exec="/opt/test env/bin/python" -I -m scatelier.cli.main studio -- %f' in calls["xdg-desktop-menu"]
    monkeypatch.setattr(sys, "executable", "/opt/bad%f/bin/python")
    assert CliRunner().invoke(cli, ["register-desktop"]).exit_code != 0


def test_studio_launch_accepts_project_file_or_directory(tmp_path, monkeypatch):
    from scatelier.gui import app
    calls = []
    monkeypatch.setattr(app, "main", calls.append)
    runner = CliRunner()
    assert runner.invoke(cli, ["studio", str(tmp_path)]).exit_code != 0
    project = tmp_path / "project.scatelier"
    project.touch()
    for path in (project, tmp_path):
        assert runner.invoke(cli, ["studio", "--", str(path)]).exit_code == 0
    assert calls == [str(tmp_path), str(tmp_path)]


def test_linux_preflight_reports_all_missing_tools(tmp_path, monkeypatch, capsys):
    check = runpy.run_path(str(Path(__file__).parents[1] / "scripts" / "check_linux_install.py"))["main"]
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(sysconfig, "get_path", lambda key: str(tmp_path))
    monkeypatch.setenv("CXX", "custom-g++ -pthread")
    monkeypatch.setattr(shutil, "which", lambda command: None)
    assert check() == 1
    error = capsys.readouterr().out
    assert "Python.h" in error and "custom-g++" in error and "build-essential" in error
    monkeypatch.setattr(shutil, "which", lambda command: command == "custom-g++")
    assert check() == 1
    assert "C++ compiler" not in capsys.readouterr().out
    (tmp_path / "Python.h").touch()
    assert check() == 0
    monkeypatch.setattr(sys, "platform", "darwin")
    assert check() == 2
