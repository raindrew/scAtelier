"""Exercise the pre-install check even on a Mac without a Linux compiler."""

from pathlib import Path
import runpy
import shutil
import sys
import sysconfig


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
