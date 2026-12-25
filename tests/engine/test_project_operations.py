"""An outdated or competing window cannot write analysis files before validation."""

from pathlib import Path
from types import SimpleNamespace
import threading

import pytest

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.params import ParamDefinition
from scatelier.engine.pipeline import Pipeline
from scatelier.engine.errors import StepFailedError
from scatelier.gui.workers import AgentPlanWorker, PipelineWorker


class Writer(BaseModule):
    module_id = "writer"

    def __init__(self):
        self.calls = []

    def parameters(self):
        return {"tag": ParamDefinition("tag", "Tag", "str", "current")}

    def run(self, adata=None, params=None, output_dir="", progress=None):
        self.calls.append(params["tag"])
        path = Path(output_dir) / "result.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(params["tag"])
        return StepResult.ok(adata=adata, data_changed=False, artifacts={"tables": [str(path)]})


def project(folder):
    context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"))
    context.save_project_file()
    return context


@pytest.mark.parametrize("driver", ["gui", "agent", "pipeline"])
def test_stale_window_is_rejected_before_writing_outputs(tmp_path, mini_adata, monkeypatch, driver):
    current = project(tmp_path)
    current.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    stale = AnalysisContext.load_project_file(str(tmp_path))
    current.project_name = "Updated in another window"
    current.save_project_file()
    output = Path(current.output_dir) / "result.csv"
    output.parent.mkdir()
    output.write_text("current")
    manifest = (tmp_path / "project.scatelier").read_bytes()
    module = Writer()
    if driver == "pipeline":
        with pytest.raises(StepFailedError):
            Pipeline([module], stale).execute(params={"writer": {"tag": "stale"}}, force=True)
    else:
        if driver == "gui":
            worker = PipelineWorker(module, stale, {"tag": "stale"})
        else:
            import scatelier.engine.registry as registry
            monkeypatch.setattr(registry, "get_module", lambda name: module)
            worker = AgentPlanWorker([SimpleNamespace(module_id="writer", params={"tag": "stale"})], stale)
        errors = []
        worker.step_error.connect(lambda *messages: errors.append(messages))
        worker.run()
        assert errors
    assert not module.calls
    assert output.read_text() == "current"
    assert (tmp_path / "project.scatelier").read_bytes() == manifest
    assert "writer" not in stale.step_results


def test_project_lock_is_reentrant_only_for_the_same_thread_and_directory(tmp_path):
    from scatelier.engine.project_io import ProjectBusyError, project_lock

    failures = []

    def competing():
        try:
            with project_lock(tmp_path):
                failures.append("Unexpectedly acquired the lock")
        except ProjectBusyError:
            pass

    with project_lock(tmp_path):
        with project_lock(tmp_path):
            thread = threading.Thread(target=competing)
            thread.start()
            thread.join(5)
            assert not thread.is_alive()
    assert not failures
    with project_lock(tmp_path):
        pass


def test_project_lock_excludes_a_separate_process_and_releases_after_exit(tmp_path, source_env):
    import subprocess
    import sys
    from scatelier.engine.project_io import ProjectBusyError, project_lock

    script = ("import sys; from scatelier.engine.project_io import project_lock; "
              "lock=project_lock(sys.argv[1]); lock.__enter__(); print('locked', flush=True); "
              "sys.stdin.readline(); lock.__exit__(None,None,None)")
    process = subprocess.Popen([sys.executable, "-c", script, str(tmp_path)], stdin=subprocess.PIPE,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=source_env)
    try:
        assert process.stdout.readline().strip() == "locked"
        with pytest.raises(ProjectBusyError):
            with project_lock(tmp_path):
                pytest.fail("Cross-process lock failed")
    finally:
        process.communicate("done\n", timeout=15)
    assert process.returncode == 0
    with project_lock(tmp_path):
        pass


def test_inherited_thread_state_does_not_grant_ownership_to_a_different_pid(tmp_path, monkeypatch):
    import os
    from scatelier.engine.project_io import ProjectBusyError, project_lock

    owner = os.getpid()
    with project_lock(tmp_path):
        with monkeypatch.context() as changed:
            changed.setattr(os, "getpid", lambda: owner + 1)
            with pytest.raises(ProjectBusyError):
                with project_lock(tmp_path):
                    pytest.fail("Inherited process-local state bypassed the file lock")


def test_missing_manifest_is_checked_before_computation(tmp_path):
    from scatelier.engine.project_io import StaleProjectError
    context = project(tmp_path)
    (tmp_path / "project.scatelier").unlink()
    module = Writer()
    with pytest.raises(StaleProjectError):
        context.execute_module(module, {"tag": "unsafe"})
    assert not module.calls
    assert not (tmp_path / "outputs").exists()


def test_failure_to_fork_restores_remapped_resources(tmp_path, monkeypatch):
    context = project(tmp_path)
    resource = str(Path(context.output_dir) / "gene_sets.gmt")
    context.params = {"s14_gsea": {"gmt_path": resource}}
    context.plugin_data = {"resource": resource}
    context.save_project_file()
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        context.create_branch("Failed")
    assert context.params["s14_gsea"]["gmt_path"] == resource
    assert context.plugin_data["resource"] == resource
    assert context.active_branch == "main"


def test_moved_on_demand_project_restores_its_internal_metadata_and_sample_paths(tmp_path, mini_adata):
    import pandas as pd
    from scatelier.engine.modules.s01_load import S01LoadData

    folder = tmp_path / "original"
    inputs = folder / "inputs"
    inputs.mkdir(parents=True)
    source = inputs / "counts.h5ad"
    mini_adata.write_h5ad(source)
    metadata = inputs / "metadata.csv"
    pd.DataFrame({"cell_id": mini_adata.obs_names, "donor": "one"}).to_csv(metadata, index=False)
    params = {"samples": [{"name": "internal", "path": str(source)}], "load_mode": "backed", "cell_metadata": str(metadata)}
    result = S01LoadData().run(params=params)
    assert result.success, result.errors
    context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"))
    context.commit_result("s01_load", result, params)
    context.adata.close()
    moved = tmp_path / "moved"
    folder.rename(moved)
    restored = AnalysisContext.load_project_file(str(moved))
    try:
        assert restored.adata.isbacked
        assert set(restored.adata.obs.donor) == {"one"}
        assert restored.params["s01_load"]["cell_metadata"] == str(moved / "inputs/metadata.csv")
        assert restored.samples[0]["path"] == str(moved / "inputs/counts.h5ad")
        assert not (moved / "checkpoints").exists()
    finally:
        restored.adata.close()


def test_running_operation_excludes_other_writers_but_not_other_projects(tmp_path):
    context = project(tmp_path / "one")
    other = AnalysisContext.load_project_file(context.project_dir)
    independent = project(tmp_path / "two")
    started, release = threading.Event(), threading.Event()
    errors = []

    class Slow(Writer):
        def run(self, **kwargs):
            started.set()
            assert release.wait(15)
            return super().run(**kwargs)

    def execute():
        try:
            context.execute_module(Slow(), {"tag": "owner"})
        except Exception as exc:
            errors.append(exc)
            started.set()

    thread = threading.Thread(target=execute)
    thread.start()
    try:
        assert started.wait(10)
        assert not errors, errors
        module = Writer()
        before = (Path(context.project_dir) / "project.scatelier").read_bytes()
        from scatelier.engine.modules.s19_export import S19Export
        for operation in (lambda: other.execute_module(module, {"tag": "competitor"}),
                          lambda: other.save_project_file(), lambda: other.create_branch("Unsafe fork"),
                          lambda: AnalysisContext.load_project_file(context.project_dir),
                          lambda: S19Export().run(output_dir=context.output_dir)):
            with pytest.raises(RuntimeError):
                operation()
        assert not module.calls
        assert not (Path(context.project_dir) / "branches").exists()
        assert not (Path(context.output_dir) / "19-export").exists()
        assert (Path(context.project_dir) / "project.scatelier").read_bytes() == before
        assert independent.execute_module(Writer(), {"tag": "independent"}).success
    finally:
        release.set()
        thread.join(15)
    assert not thread.is_alive()
    assert not errors, errors
    assert Path(context.step_results["writer"]["artifacts"]["tables"][0]).read_text() == "owner"
    assert AnalysisContext.load_project_file(context.project_dir).is_complete("writer")


def test_stale_commit_cannot_create_a_checkpoint(tmp_path, mini_adata, monkeypatch):
    current = project(tmp_path)
    stale = AnalysisContext.load_project_file(str(tmp_path))
    current.save_project_file()
    monkeypatch.setattr(mini_adata, "write_h5ad", lambda *a, **k: pytest.fail("Stale result wrote a checkpoint"))
    with pytest.raises(RuntimeError):
        stale.commit_result("writer", StepResult.ok(adata=mini_adata))
    assert not (tmp_path / "checkpoints").exists()


def test_failed_operation_records_failure_and_releases_its_lock(tmp_path):
    context = project(tmp_path)

    class Broken(Writer):
        def run(self, **kwargs):
            raise ValueError("model failed")

    with pytest.raises(ValueError, match="model failed"):
        context.execute_module(Broken(), {"tag": "failed"})
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.step_status("writer") == "failed"
    assert restored.execute_module(Writer(), {"tag": "retry"}).success


def test_branch_and_move_rebase_current_output_resources_not_external_sources(tmp_path):
    context = project(tmp_path / "original")
    output = Path(context.output_dir)
    output.mkdir()
    resource = output / "gene_sets.gmt"
    resource.write_text("set\tna\tA\tB\n")
    external = tmp_path / "external.gmt"
    external.write_text("external")
    context.params = {"s14_gsea": {"gmt_path": str(resource), "external": str(external)}}
    context.plugin_data = {"resource": str(resource)}
    context.save_project_file()
    branch = context.create_branch("Alternative")
    assert context.params["s14_gsea"]["gmt_path"] == str(Path(context.output_dir) / resource.name)
    assert context.plugin_data["resource"] == context.params["s14_gsea"]["gmt_path"]
    assert context.params["s14_gsea"]["external"] == str(external)
    parent = AnalysisContext.load_project_file(context.project_dir, "main")
    assert parent.params["s14_gsea"]["gmt_path"] == str(resource)
    moved = tmp_path / "moved"
    Path(context.project_dir).rename(moved)
    restored = AnalysisContext.load_project_file(str(moved), branch)
    assert restored.params["s14_gsea"]["gmt_path"] == str(Path(restored.output_dir) / resource.name)
    assert Path(restored.plugin_data["resource"]).is_file()
