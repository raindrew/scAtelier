"""Saving a result never removes the last recoverable dataset before manifest commit."""

from pathlib import Path

import numpy as np
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext


def project(tmp_path, data):
    context = AnalysisContext(project_dir=str(tmp_path), adata=data.copy())
    context.commit_result("s01_load", StepResult.ok(adata=context.adata))
    return context


def test_readonly_result_retains_checkpoint_and_restores_artifact_paths(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    path = context.checkpoint_path("s01_load")
    before = path.stat().st_mtime_ns
    monkeypatch.setattr(context.adata, "write_h5ad", lambda *a, **k: pytest.fail("read-only analysis copied expression"))
    result = StepResult.ok(adata=context.adata, data_changed=False,
                           artifacts={"figures": ["volcano.pdf"], "summaries": [{"n_donors": 3}], "matrix": np.ones((3, 4))})
    context.commit_result("s13_deg", result)
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1
    assert path.stat().st_mtime_ns == before
    assert restored.step_results["s13_deg"]["artifacts"]["figures"] == ["volcano.pdf"]
    assert "matrix" not in restored.step_results["s13_deg"]["artifacts"]


def test_readonly_first_result_still_saves_the_initial_dataset(tmp_path, mini_adata):
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    context.commit_result("s13_deg", StepResult.ok(adata=mini_adata, data_changed=False))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.adata.shape == mini_adata.shape


def test_manifest_failure_on_same_step_rerun_keeps_original_data_and_manifest(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    old = context.checkpoint_path("s01_load")
    manifest = (tmp_path / "project.scatelier").read_bytes()
    changed = mini_adata.copy()
    changed.X = changed.X * 2
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        context.commit_result("s01_load", StepResult.ok(adata=changed))
    assert old.exists()
    assert (tmp_path / "project.scatelier").read_bytes() == manifest
    assert list((tmp_path / "checkpoints").glob("*.h5ad")) == [old]
    restored = AnalysisContext.load_project_file(str(tmp_path))
    np.testing.assert_array_equal(restored.adata.X, mini_adata.X)


def test_partial_checkpoint_write_is_removed_without_pruning_last_save(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    old = context.checkpoint_path("s01_load")
    changed = mini_adata.copy()

    def interrupted(path, **kwargs):
        Path(path).write_bytes(b"partial H5AD")
        raise OSError("interrupted")
    monkeypatch.setattr(changed, "write_h5ad", interrupted)
    with pytest.raises(OSError, match="interrupted"):
        context.commit_result("s02_qc", StepResult.ok(adata=changed))
    assert old.exists()
    assert not list((tmp_path / "checkpoints").glob("*.tmp"))
    assert AnalysisContext.load_project_file(str(tmp_path)).adata is not None


def test_last_checkpoint_survives_until_manifest_commit_and_repeated_labels_are_newest(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    old = context.checkpoint_path("s01_load")
    save = context.save_project_file

    def checked_save():
        assert old.exists()
        save()
    monkeypatch.setattr(context, "save_project_file", checked_save)
    context.commit_result("s02_qc", StepResult.ok(adata=mini_adata))
    assert not old.exists()
    monkeypatch.setattr(context, "save_project_file", save)
    context.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    assert list(context.checkpoint_paths) == ["s01_load"]
    assert len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1


def test_checkpoint_cleanup_cannot_remove_external_inputs(tmp_path, mini_adata):
    source = tmp_path / "original.h5ad"
    mini_adata.write_h5ad(source)
    folder = tmp_path / "project"
    context = AnalysisContext(project_dir=str(folder), adata=mini_adata, checkpoint_paths={"legacy": str(source)})
    context.commit_result("s02_qc", StepResult.ok(adata=mini_adata))
    assert source.exists()


def test_missing_checkpoint_is_explicit_when_reopening_project(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    context.checkpoint_path("s01_load").unlink()
    with pytest.raises(FileNotFoundError, match="Saved dataset is missing|缺少检查点"):
        AnalysisContext.load_project_file(str(tmp_path))


def test_moving_project_rebases_output_artifacts_but_not_external_sources(tmp_path, mini_adata):
    folder = tmp_path / "original"
    context = project(folder, mini_adata)
    figure = folder / "outputs" / "volcano.pdf"
    figure.parent.mkdir(parents=True)
    figure.write_bytes(b"test artifact")
    external = tmp_path / "reference.pdf"
    context.commit_result("s13_deg", StepResult.ok(data_changed=False, artifacts={
        "figures": [str(figure)], "reference": str(external),
    }))
    moved = tmp_path / "moved"
    folder.rename(moved)
    restored = AnalysisContext.load_project_file(str(moved))
    artifacts = restored.step_results["s13_deg"]["artifacts"]
    assert artifacts["figures"] == [str(moved / "outputs" / "volcano.pdf")]
    assert Path(artifacts["figures"][0]).exists()
    assert artifacts["reference"] == str(external)


def test_sample_identity_is_committed_with_the_loaded_dataset(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    original = [{"name": "original", "data_path": "/data/original.h5"}]
    context.samples = original.copy()
    replacement = [{"name": "replacement", "data_path": "/data/new.h5"}]
    result = StepResult.ok(adata=mini_adata.copy(), artifacts={"sample_definitions": replacement})
    save = context.save_project_file
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        context.commit_result("s01_load", result)
    assert context.samples == original
    monkeypatch.setattr(context, "save_project_file", save)
    context.commit_result("s01_load", result)
    assert context.samples == replacement
    assert AnalysisContext.load_project_file(str(tmp_path)).samples == replacement
