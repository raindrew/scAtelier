"""Local source packaging and practice-project checks; no remote service."""
import hashlib
import io
import json
from pathlib import Path
import runpy
import tarfile
import tomllib
from urllib.error import HTTPError
from unittest.mock import Mock

from click.testing import CliRunner
import numpy as np
import pytest

from scatelier import __version__
from scatelier.cli.main import cli
from scatelier.engine.context import AnalysisContext


ROOT = Path(__file__).resolve().parents[2]


def test_dependency_gate_is_strict_outside_reviewed_source_beta():
    checker = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))
    assess = checker["assess"]
    pins = {"pillow==13.0.0"}
    issue = {"id": "CVE-2026-137940", "aliases": [checker["ADVISORY"]], "fix_versions": []}
    item = {"name": "pillow", "version": "13.0.0", "vulns": [issue]}
    report = {"dependencies": [item]}
    assert assess(report, pins)
    assert not assess(report, pins, source_beta=True)
    for record in ([], [item, item], [{"name": "pillow", "skip_reason": "not found"}],
                   [dict(item, vulns=[dict(issue, fix_versions=["13.1.0"])])],
                   [dict(item, vulns=[issue, dict(issue, aliases=[], id="OTHER")])]):
        assert assess({"dependencies": record}, pins, source_beta=True)
    assert assess({"dependencies": [dict(item, vulns=[])]}, pins, source_beta=True)
    assert not assess({"dependencies": [dict(item, version="13.1.0", vulns=[])]}, {"pillow==13.1.0"})
    other = dict(item, name="another")
    assert assess({"dependencies": [other]}, {"another==13.0.0"}, source_beta=True)


def test_beta_decision_expires_and_rechecks_upstream():
    from datetime import date

    checker = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))
    check = checker["beta_checks"]
    affected = {"package": {"ecosystem": "pip", "name": "pillow"},
                "first_patched_version": None, "vulnerable_version_range": "<= 13.0.0"}
    advisory = {"ghsa_id": checker["ADVISORY"], "cve_id": checker["CVE"], "severity": "medium",
                "withdrawn_at": None, "vulnerabilities": [affected]}
    releases = {"13.0.0": [{"yanked": False}], "13.1.0rc1": [{"yanked": False}],
                "13.1.0": [{"yanked": True}]}
    today = date(2026, 12, 28)
    assert not check(advisory, releases, "0.1.0", today)
    assert check(advisory, releases, "0.1.1", today)
    assert check(advisory, releases, "0.1.0", checker["REVIEW_BY"])
    assert check(dict(advisory, severity="high"), releases, "0.1.0", today)
    assert check(dict(advisory, vulnerabilities=[]), releases, "0.1.0", today)
    assert check(advisory, {}, "0.1.0", today)
    assert check(advisory, {**releases, "13.1.1": [{"yanked": False}]}, "0.1.0", today)
    affected["first_patched_version"] = "13.1.0"
    assert check(advisory, releases, "0.1.0", today)


@pytest.mark.parametrize(("status", "headers", "body", "wait"), [
    (403, {"X-RateLimit-Remaining": "0", "X-RateLimit-Reset": "1012"}, b"", 13),
    (403, {"Retry-After": "3"}, b"", 3),
    (403, {"X-RateLimit-Remaining": "0", "X-RateLimit-Reset": "1002", "Retry-After": "7"}, b"", 7),
    (403, {}, b"secondary rate limit", 60),
    (429, {}, b"", 60),
    (429, {"Retry-After": "90"}, b"", 90),
    (429, {"Retry-After": "invalid"}, b"", None),
    (403, {"X-RateLimit-Remaining": "0", "X-RateLimit-Reset": "4000"}, b"", None),
    (403, {"X-RateLimit-Remaining": "0"}, b"", None),
    (403, {}, b"Forbidden", None),
    (401, {"Retry-After": "2"}, b"", None),
])
def test_advisory_retry_respects_server_limits(monkeypatch, status, headers, body, wait):
    url = "https://api.github.com/advisories/GHSA-rr9w-vmjp-9cg9"
    response = io.BytesIO(b'{"ok":true}')
    response.geturl = lambda: url
    error = HTTPError(url, status, "denied", headers, io.BytesIO(body))
    request = Mock(side_effect=[error, response])
    sleep = Mock()
    monkeypatch.setattr("urllib.request.urlopen", request)
    monkeypatch.setattr("time.time", lambda: 1000)
    monkeypatch.setattr("time.sleep", sleep)
    fetch = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["fetch_advisory"]
    if wait is None:
        with pytest.raises(SystemExit, match="audit incomplete"):
            fetch(None)
        sleep.assert_not_called()
        assert request.call_count == 1
    else:
        assert fetch(None) == {"ok": True}
        sleep.assert_called_once_with(wait)
        assert request.call_count == 2
    assert not request.call_args.args[0].has_header("Authorization")


def test_advisory_retry_stops_after_second_failure(monkeypatch, capsys):
    errors = [HTTPError("unused", 429, "limit", {"Retry-After": "1"}, io.BytesIO()) for _ in range(2)]
    request = Mock(side_effect=errors)
    sleep = Mock()
    monkeypatch.setattr("urllib.request.urlopen", request)
    monkeypatch.setattr("time.sleep", sleep)
    fetch = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["fetch_advisory"]
    with pytest.raises(SystemExit, match="audit incomplete") as exc:
        fetch("dummy-value")
    sleep.assert_called_once_with(1)
    assert request.call_count == 2
    assert "dummy-value" not in str(exc.value) + capsys.readouterr().out


def test_advisory_credential_is_scoped_to_github(monkeypatch):
    import os
    import subprocess

    key = "SCATELIER_ADVISORY_TOKEN"
    monkeypatch.setenv(key, "dummy-value")
    monkeypatch.setattr("sys.argv", ["check_dependencies.py", "--source-beta"])

    def audit(cmd, **kwargs):
        assert key not in os.environ and "dummy-value" not in cmd
        return subprocess.CompletedProcess(cmd, 1, b'{"dependencies":[{"vulns":[{}]}]}')

    def lookup(request, timeout):
        assert key not in os.environ
        if isinstance(request, str):
            assert request == "https://pypi.org/pypi/pillow/json"
            return io.BytesIO(b'{"releases":{}}')
        assert request.full_url == "https://api.github.com/advisories/GHSA-rr9w-vmjp-9cg9"
        assert request.unredirected_hdrs["Authorization"] == "Bearer dummy-value"
        assert "Authorization" not in request.headers
        response = io.BytesIO(b"{}")
        response.geturl = lambda: request.full_url
        return response

    monkeypatch.setattr(subprocess, "run", audit)
    opener = Mock(side_effect=lookup)
    monkeypatch.setattr("urllib.request.urlopen", opener)
    main = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["main"]
    monkeypatch.setitem(main.__globals__, "assess", lambda *args, **kwargs: [])
    monkeypatch.setitem(main.__globals__, "beta_checks", lambda *args: [])
    main()
    assert opener.call_count == 2


def test_advisory_redirect_cannot_supply_release_evidence(monkeypatch):
    response = io.BytesIO(b"{}")
    response.geturl = lambda: "https://example.org/"
    monkeypatch.setattr("urllib.request.urlopen", Mock(return_value=response))
    fetch = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["fetch_advisory"]
    with pytest.raises(SystemExit, match="redirect"):
        fetch("dummy-value")


def test_benchmark_checks_identity_even_when_totals_match():
    checker = runpy.run_path(str(ROOT / "scripts/check_benchmark.py"))
    compare = checker["compare"]
    values = checker["BASELINES"]["nextgem"]
    report = {key: True for key in ("complete", "portable_export", "project_reopened",
                                   "step_statuses_restored", "checkpoint_unchanged_on_reopen",
                                   "import_form_restored")}
    report.update(values, gene="MS4A1", input_sha256_before="same", input_sha256_after="same",
                  steps=[{"module": "s19_export", "status": "success", "cells": values["retained"]}],
                  reference_check={"direct_predictions_match": True},
                  clustering=values.copy(), cross_platform={"sha256": values.copy()})
    assert not compare("nextgem", report)
    report["cross_platform"]["sha256"]["cell_type"] = "changed"
    report["clustering"].pop("partition_sha256")
    assert set(compare("nextgem", report)) == {"cell_type", "partition_sha256"}
    assert compare("pbmc3k", {})


def test_demo_reopens_and_will_not_replace_a_folder(tmp_path):
    runner = CliRunner()
    directory = tmp_path / "demo with spaces"
    result = runner.invoke(cli, ["demo", str(directory)])
    assert result.exit_code == 0, result.output
    saved = (directory / "project.scatelier").read_bytes()
    context = AnalysisContext.load_project_file(str(directory))
    assert context.is_complete("s10_annotation")
    assert context.adata.uns["synthetic"]
    assert np.isfinite(context.adata.obsm["X_umap"]).all()
    assert not context.is_complete("s03_doublets")
    for gene in ["MS4A1", "CD3D", "LYZ"]:
        values = context.adata.layers["counts"][:, context.adata.var_names.get_loc(gene)]
        assert 0 < values.count_nonzero() < context.adata.n_obs
    assert runner.invoke(cli, ["demo", str(directory)]).exit_code != 0
    assert saved == (directory / "project.scatelier").read_bytes()


def test_release_versions_and_constraints_match_inventory():
    import yaml
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text())
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    assert project["version"] == __version__ == citation["version"]
    constraints = (ROOT / "packaging/macos/requirements.txt").read_text().splitlines()
    expected = json.loads((ROOT / "docs/THIRD_PARTY_INVENTORY.json").read_text())
    assert sorted(line for line in constraints if line and not line.startswith("#")) == sorted(
        item["name"] + "==" + item["version"] for item in expected["dependencies"]
    )


@pytest.mark.parametrize("extra", ["../secret", "model.pkl", "README.md"])
def test_sdist_does_not_accept_unreviewed_or_duplicate_files(tmp_path, monkeypatch, extra):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    inspect = runpy.run_path(str(ROOT / "scripts/check_source_release.py"))["inspect_sdist"]
    (tmp_path / "docs").mkdir()
    seed = {"pyproject.toml": b'[project]\nname="demo"\nversion="1"\n', "README.md": b"sample\n"}
    payload = {**seed, "docs/PROVENANCE_CHECK.json": b"{}",
               "docs/SOURCE_BASELINE.json": json.dumps({"files": {
                   name: hashlib.sha256(body).hexdigest() for name, body in seed.items()
               }}).encode()}
    for name, body in payload.items():
        (tmp_path / name).write_bytes(body)
    payload["PKG-INFO"] = b"Name: demo\nVersion: 1\n\nsample\n"
    path = tmp_path / "fixture.tar.gz"
    for include_extra in [False, True]:
        with tarfile.open(path, "w:gz") as bundle:
            entries = list(payload.items())
            if include_extra:
                entries.append((extra, b"unreviewed"))
            for name, body in entries:
                item = tarfile.TarInfo("demo-1/" + name)
                item.size = len(body)
                bundle.addfile(item, io.BytesIO(body))
        assert bool(inspect(tmp_path, path)) == include_extra
