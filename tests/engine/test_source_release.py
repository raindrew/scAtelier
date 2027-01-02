"""Local source packaging and practice-project checks; no remote service."""
import hashlib
import io
import json
from pathlib import Path
import runpy
import tarfile
import tomllib
from unittest.mock import Mock

from click.testing import CliRunner
import numpy as np
import pytest

from scatelier import __version__
from scatelier.cli.main import cli
from scatelier.engine.context import AnalysisContext


ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("version", ["13.0.0", "13.1.0rc1", "12.2.0"])
def test_reject_vulnerable_pillow_even_if_feed_is_empty(version):
    assess = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["assess"]
    item = {"name": "pillow", "version": version, "vulns": []}
    assert assess({"dependencies": [item]}, {f"pillow=={version}"})


def test_audit_requires_exact_coverage_and_no_findings():
    assess = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["assess"]
    item = {"name": "pillow", "version": "13.1.0", "vulns": []}
    pins = {"pillow==13.1.0"}
    assert not assess({"dependencies": [item]}, pins)
    for record in ([], [item, item], [{"name": "pillow", "skip_reason": "not found"}],
                   [dict(item, version="13.1.1")], [dict(item, name="other")]):
        assert assess({"dependencies": record}, pins)
    for fixes in ([], ["13.1.1"]):
        finding = {"id": "CVE-2026-137940", "fix_versions": fixes}
        assert assess({"dependencies": [dict(item, vulns=[finding])]}, pins)


def test_dependency_gate_rejects_failure_or_old_override(tmp_path, monkeypatch):
    main = runpy.run_path(str(ROOT / "scripts/check_dependencies.py"))["main"]
    pins = tmp_path / "requirements.txt"
    pins.write_text("pillow==13.1.0\n")
    monkeypatch.setitem(main.__globals__, "PINS", pins)
    item = {"name": "pillow", "version": "13.1.0", "vulns": []}
    audit = Mock(return_value=Mock(stdout=json.dumps({"dependencies": [item]}), returncode=2))
    monkeypatch.setattr("subprocess.run", audit)
    monkeypatch.setattr("sys.argv", ["check_dependencies.py", "--source-beta"])
    with pytest.raises(SystemExit) as rejected:
        main()
    assert rejected.value.code == 2
    audit.assert_not_called()
    monkeypatch.setattr("sys.argv", ["check_dependencies.py"])
    with pytest.raises(SystemExit, match="status 2"):
        main()
    audit.return_value.returncode = 0
    main()


@pytest.mark.parametrize("case", ["pbmc3k", "nextgem"])
@pytest.mark.parametrize("profile", ["default", "legacy"])
def test_benchmark_checks_identity_even_when_totals_match(case, profile):
    checker = runpy.run_path(str(ROOT / "scripts/check_benchmark.py"))
    compare = checker["compare"]
    dataset = checker["BASELINES"][case]
    values = dataset[profile]
    modules = list(checker["CORE_STEPS"])
    if case == "nextgem":
        modules.extend(["s11_modules", "s15_genepanel"])
    modules.append("s19_export")
    params = {"s02_qc": {"qc_method": values["qc_method"]}, "s08_clustering": {"random_seed": 0}}
    encoded = json.dumps(params, sort_keys=True, separators=(",", ":")).encode()
    values["parameters_sha256"] = hashlib.sha256(encoded).hexdigest()
    report = {key: True for key in ("complete", "portable_export", "project_reopened", "step_statuses_restored",
                                   "checkpoint_unchanged_on_reopen", "import_form_restored", "ready_after_skipped_batch")}
    report.update(values, input_sha256_before="same", input_sha256_after="same", gene="MS4A1",
                  loaded_shape=dataset["loaded_shape"], rna_sha256=dataset["rna_sha256"],
                  environment={"python": "3.13", "os": "Darwin", "architecture": "arm64", "scatelier": "0.1.0",
                               "packages": {"scanpy": "1.12.1"}, "commit": None},
                  steps=[{"module": m, "status": "skipped" if m == "s07_batch" else "success",
                          "cells": values["retained"]} for m in modules],
                  parameters=params, clustering=values.copy(), model_sha256=dataset.get("model_sha256"),
                  filtering={"sha256": values["filtering"].copy(), "n_cells": dataset["loaded_shape"][0]},
                  cross_platform={"sha256": values["labels"].copy(), "n_cells": values["retained"]})
    report["reference_check"] = {"direct_predictions_match": True}
    assert not compare(case, report, profile)
    assert "qc_method" in compare(case, report, "legacy" if profile == "default" else "default")
    if case == "nextgem":
        assert "model_sha256" in compare(case, dict(report, model_sha256={}), profile)
        assert "direct_predictions_match" in compare(case, dict(report, reference_check={}), profile)
    assert "environment" in compare(case, dict(report, environment={}), profile)
    assert "input integrity" in compare(case, dict(report, input_sha256_after="changed"), profile)
    assert "workflow steps" in compare(case, dict(report, steps=report["steps"][1:]), profile)
    report["filtering"]["sha256"]["retained"] = "swapped"
    report["cross_platform"]["sha256"]["cell_type"] = "changed"
    report["clustering"].pop("partition_sha256")
    params["s08_clustering"]["random_seed"] = 1
    assert set(compare(case, report, profile)) == {
        "filtering.retained", "cross_platform.cell_type", "partition_sha256", "parameters"}
    assert compare(case, {})


@pytest.mark.parametrize("document", ["README.md", "docs/README.zh-CN.md", "docs/BENCHMARK.md"])
def test_benchmark_tables_match_both_profiles(document):
    baselines = json.loads((ROOT / "docs/PBMC_BASELINES.json").read_text(encoding="utf-8"))
    profiles = {"default": "default", "legacy": "legacy", "当前默认": "default", "历史回放": "legacy"}
    expected = {}
    for name, case in (("PBMC 3k", "pbmc3k"), ("Next GEM PBMC 5k", "nextgem")):
        for profile in ("default", "legacy"):
            item = baselines[case][profile]
            expected[name, profile] = (baselines[case]["loaded_shape"][0], item["retained"],
                                       item["cluster_count"], item["expressing_cells"])
    for line in (ROOT / document).read_text(encoding="utf-8").splitlines():
        row = [cell.strip() for cell in line.strip("|").split("|")]
        if len(row) != 6 or row[1] not in profiles:
            continue
        name = row[0].removeprefix("10x ").split(" (")[0].split("（")[0]
        assert tuple(int(v.replace(",", "")) for v in row[2:]) == expected.pop((name, profiles[row[1]]))
    assert not expected, f"Missing benchmark rows: {list(expected)}"


def test_cell_pairing_is_independent_of_row_order_but_not_identity():
    import pandas as pd

    fingerprint = runpy.run_path(str(ROOT / "scripts/validate_project_userflow.py"))["cell_digests"]
    ids = pd.Index(["a", "b"])
    expected = fingerprint(ids, {"qc_pass": [True, False]})
    assert fingerprint(ids[::-1], {"qc_pass": [False, True]}) == expected
    assert fingerprint(ids, {"qc_pass": [False, True]}) != expected
    with pytest.raises(ValueError, match="unique"):
        fingerprint(pd.Index(["a", "a"]), {"qc_pass": [True, False]})
    with pytest.raises(ValueError, match="Incomplete"):
        fingerprint(ids, {"qc_pass": [True]})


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
    tag = "v" + __version__.removesuffix("b1") + "-beta"
    assert citation["url"] == f"https://github.com/raindrew/scAtelier/releases/tag/{tag}"
    archive = f"https://github.com/raindrew/scAtelier/archive/refs/tags/{tag}.zip"
    for path in ("README.md", "docs/README.zh-CN.md", "docs/INSTALL.md", "docs/RELEASE_NOTES.md"):
        document = (ROOT / path).read_text(encoding="utf-8")
        assert archive in document, path
        if "README" in path:
            assert document.count("<details>") == document.count("</details>")
            screenshot = "workspace-demo.zh-CN.png" if "zh-CN" in path else "workspace-demo.png"
            assert screenshot in document and (ROOT / "docs" / screenshot).is_file()
        else:
            assert __version__ in document, path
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
