"""Branch isolation, shared checkpoint lifetime, portability and conflicting writers."""

import json
from pathlib import Path

import numpy as np
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext


def saved_project(folder, data):
    context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"), adata=data.copy())
    context.commit_result("s01_load", StepResult.ok(adata=context.adata))
    return context


def test_branch_shares_checkpoint_but_isolates_results_parameters_and_matrix(tmp_path, mini_adata):
    context = saved_project(tmp_path, mini_adata)
    original = context.checkpoint_path("s01_load")
    output = Path(context.output_dir) / "test.txt"
    output.parent.mkdir(parents=True)
    output.write_text("original")
    context.commit_result("s13_deg", StepResult.ok(data_changed=False, artifacts={"table": str(output)}), {"alpha": 1})
    fork = context.create_branch("Alternative")
    assert len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1
    Path(context.output_dir, "test.txt").write_text("changed")
    context.adata.X *= 2
    context.commit_result("s02_qc", StepResult.ok(adata=context.adata), {"alpha": 2})
    assert original.exists()
    main = AnalysisContext.load_project_file(str(tmp_path), "main")
    np.testing.assert_array_equal(main.adata.X, mini_adata.X)
    assert Path(main.step_results["s13_deg"]["artifacts"]["table"]).read_text() == "original"
    assert main.params["s13_deg"] == {"alpha": 1}
    assert main.active_branch == "main"
    main.save_project_file()
    restored = AnalysisContext.load_project_file(str(tmp_path), fork)
    np.testing.assert_array_equal(restored.adata.X, mini_adata.X * 2)
    assert Path(restored.output_dir, "test.txt").read_text() == "changed"
    assert restored.branches[fork]["parent"] == "main"


def test_moved_branch_output_paths_are_restored(tmp_path, mini_adata):
    folder = tmp_path / "one"
    context = saved_project(folder, mini_adata)
    fork = context.create_branch("Experiment")
    result = Path(context.output_dir, "result.txt")
    result.write_text("result")
    context.commit_result("s13_deg", StepResult.ok(data_changed=False, artifacts={"tables": [str(result)]}))
    folder.rename(tmp_path / "two")
    restored = AnalysisContext.load_project_file(str(tmp_path / "two"), fork)
    assert restored.output_dir == str(tmp_path / "two" / "branches" / fork / "outputs")
    assert Path(restored.step_results["s13_deg"]["artifacts"]["tables"][0]).exists()


def test_stale_writer_cannot_overwrite_a_branch_change(tmp_path, mini_adata):
    context = saved_project(tmp_path, mini_adata)
    stale = AnalysisContext.load_project_file(str(tmp_path))
    context.create_branch("New branch")
    manifest = (tmp_path / "project.scatelier").read_bytes()
    with pytest.raises(RuntimeError, match="another window"):
        stale.commit_result("s02_qc", StepResult.ok(adata=mini_adata))
    assert (tmp_path / "project.scatelier").read_bytes() == manifest
    assert len(json.loads(manifest)["branches"]) == 2


def test_failed_branch_creation_keeps_active_branch_and_removes_partial_outputs(tmp_path, mini_adata, monkeypatch):
    context = saved_project(tmp_path, mini_adata)
    manifest = (tmp_path / "project.scatelier").read_bytes()
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError):
        context.create_branch("Failed")
    assert context.active_branch == "main"
    assert set(context.to_dict()["branches"]) == {"main"}
    assert (tmp_path / "project.scatelier").read_bytes() == manifest
    assert not list((tmp_path / "branches").glob("*/outputs"))


def test_existing_folder_survives_branch_collision(tmp_path, mini_adata, monkeypatch):
    from uuid import UUID

    context = saved_project(tmp_path, mini_adata)
    existing = tmp_path / "branches" / "000000000000" / "outputs"
    existing.mkdir(parents=True)
    (existing / "saved.txt").write_text("keep")
    monkeypatch.setattr("scatelier.engine.context.uuid4", lambda: UUID(int=0))
    with pytest.raises(FileExistsError):
        context.create_branch("Alternative")
    assert (existing / "saved.txt").read_text() == "keep"
    assert context.active_branch == "main"


def test_branch_cannot_write_through_linked_root(tmp_path, mini_adata):
    context = saved_project(tmp_path, mini_adata)
    outside = tmp_path / "external"
    outside.mkdir()
    (tmp_path / "branches").symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError, match="symbolic"):
        context.create_branch("Alternative")
    assert not list(outside.iterdir())


def test_branch_names_are_validated_and_not_used_as_paths(tmp_path, mini_adata):
    context = saved_project(tmp_path, mini_adata)
    identifier = context.create_branch("A / B 中文")
    assert "/" not in identifier
    with pytest.raises(ValueError, match="already"):
        context.create_branch("a / b 中文")
    with pytest.raises(ValueError):
        context.rename_branch(" ")
    context.rename_branch("Renamed")
    assert AnalysisContext.load_project_file(str(tmp_path)).branches[identifier]["name"] == "Renamed"
