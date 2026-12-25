"""Local source packaging and practice-project checks; no remote service."""
import hashlib
import io
import json
from pathlib import Path
import runpy
import tarfile
import tomllib

from click.testing import CliRunner
import numpy as np
import pytest

from scatelier import __version__
from scatelier.cli.main import cli
from scatelier.engine.context import AnalysisContext


ROOT = Path(__file__).resolve().parents[2]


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
    constraints = (ROOT / "packaging/macos/constraints-py313.txt").read_text().splitlines()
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
