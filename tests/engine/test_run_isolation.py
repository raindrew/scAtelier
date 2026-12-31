"""Failed/restarted attempts never become the current scientific result."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import numpy as np
import pytest

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s19_export import S19Export


class Writer(BaseModule):
    module_id = "writer"

    def parameters(self):
        return {}

    def run(self, adata=None, params=None, output_dir="", **kwargs):
        path = Path(output_dir) / "same.csv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(params.get("value", "valid"), encoding="utf-8")
        if params.get("mutate"):
            adata.X[:] = 99
            adata.obs["unsafe"] = True
        if params.get("raise"):
            raise ValueError("backend failed")
        if params.get("fail"):
            return StepResult.fail(["backend rejected"])
        return StepResult.ok(adata=adata, artifacts={"tables": [str(path)]})


def project(tmp_path, data):
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"))
    context.commit_result("s01_load", StepResult.ok(adata=data.copy()))
    return context


def test_preflight_warning_survives_run_and_reopen(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    result = context.execute_module(Writer(), preflight_warnings=("check inputs", "check inputs"))
    record = json.loads((Path(result.metrics["run_output_dir"]) / "run.json").read_text())
    assert record["warnings"] == ["check inputs"] and record["status"] == "warning"
    step = AnalysisContext.load_project_file(str(tmp_path)).step_results["writer"]
    assert step["warnings"] == record["warnings"]
    assert step["artifacts"]["input_shape"] == step["artifacts"]["output_shape"] == list(mini_adata.shape)


def test_stop_during_rerun_does_not_replace_the_saved_attempt(tmp_path, mini_adata):
    from scatelier.engine.progress import AnalysisCancelled, ProgressTracker

    context = project(tmp_path, mini_adata)
    original = context.execute_module(Writer())
    revision = context.revision
    stop = []
    tracker = ProgressTracker("writer", cancelled=lambda: bool(stop))
    with pytest.raises(AnalysisCancelled):
        context.execute_module(Writer(), {"mutate": True, "value": "partial"}, tracker,
                               before_commit=lambda: stop.append(True))
    journals = [json.loads(p.read_text()) for p in (tmp_path / "outputs/runs").glob("*/run.json")]
    assert sorted(j["status"] for j in journals) == ["cancelled", "success"]
    for state in [context, AnalysisContext.load_project_file(str(tmp_path))]:
        assert state.revision == revision and state.is_complete("writer")
        assert state.latest_attempt("writer")["run_id"] == original.metrics["analysis_run_id"]
        assert "unsafe" not in state.adata.obs


def test_reruns_use_distinct_paths_and_keep_previous_files(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    first = context.execute_module(Writer(), {"value": "first"})
    second = context.execute_module(Writer(), {"value": "second"})
    a, b = Path(first.artifacts["tables"][0]), Path(second.artifacts["tables"][0])
    assert a != b and a.read_text() == "first" and b.read_text() == "second"
    assert a.is_relative_to(tmp_path / "outputs/runs")
    assert not (tmp_path / "outputs/same.csv").exists()
    assert json.loads((a.parent / "run.json").read_text())["status"] == "success"


@pytest.mark.parametrize("failure", ["fail", "raise"])
def test_failed_mutating_rerun_restores_data_metadata_outputs_and_dependents(tmp_path, mini_adata, failure):
    context = project(tmp_path, mini_adata)
    valid = context.execute_module(Writer(), {"value": "good"})
    context.mark_complete("s13_deg", {"artifacts": {"tables": ["kept.csv"]}})
    context.save_project_file()
    summary = dict(context.step_results["writer"])
    checkpoint = dict(context.checkpoint_paths)
    try:
        result = context.execute_module(Writer(), {"value": "partial", "mutate": True, failure: True})
        assert not result.success
    except ValueError:
        assert failure == "raise"
    assert context.step_results["writer"] == summary
    assert context.is_complete("writer") and context.is_complete("s13_deg")
    assert context.step_status("writer") == "failed"
    assert context.checkpoint_paths == checkpoint
    assert Path(valid.artifacts["tables"][0]).read_text() == "good"
    np.testing.assert_array_equal(context.adata.X, mini_adata.X)
    assert "unsafe" not in context.adata.obs
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.step_status("writer") == "failed"
    assert restored.step_results["writer"] == summary


def test_manifest_failure_restores_in_memory_matrix_and_last_committed_files(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    valid = context.execute_module(Writer(), {})
    original = (tmp_path / "project.scatelier").read_bytes()
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        context.execute_module(Writer(), {"mutate": True})
    np.testing.assert_array_equal(context.adata.X, mini_adata.X)
    assert (tmp_path / "project.scatelier").read_bytes() == original
    assert Path(valid.artifacts["tables"][0]).read_text() == "valid"
    assert len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1


def test_process_exit_before_commit_recovers_previous_result_on_reopen(tmp_path, mini_adata, source_env):
    context = project(tmp_path, mini_adata)
    result = context.execute_module(Writer(), {"value": "old"})
    before = (tmp_path / "project.scatelier").read_bytes()
    script = """
import os, sys
from pathlib import Path
from scatelier.engine.context import AnalysisContext
class Exit:
    module_id = 'writer'
    def run(self, adata=None, output_dir='', **kwargs):
        Path(output_dir, 'same.csv').write_text('incomplete')
        adata.X[:] = 99
        os._exit(37)
AnalysisContext.load_project_file(sys.argv[1]).execute_module(Exit())
"""
    process = subprocess.run([sys.executable, "-c", script, str(tmp_path)], env=source_env, capture_output=True, timeout=30)
    assert process.returncode == 37, process.stderr.decode()
    assert (tmp_path / "project.scatelier").read_bytes() == before
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert reopened.latest_attempt("writer")["status"] == "interrupted"
    assert reopened.step_results["writer"]["metrics"]["analysis_run_id"] == result.metrics["analysis_run_id"]
    np.testing.assert_array_equal(reopened.adata.X, mini_adata.X)
    assert Path(result.artifacts["tables"][0]).read_text() == "old"
    assert AnalysisContext.load_project_file(str(tmp_path)).step_status("writer") == "failed"
    exported = reopened.execute_module(S19Export())
    assert exported.success, exported.errors
    with zipfile.ZipFile(exported.artifacts["archive"]) as bundle:
        snapshot = json.loads(bundle.read("project_snapshot.json"))
        latest = snapshot["plugin_data"]["analysis_attempts"]["writer"]
        assert latest["status"] == "interrupted"
        assert latest["run_id"] == reopened.latest_attempt("writer")["run_id"]
        assert snapshot["step_results"]["writer"]["metrics"]["analysis_run_id"] == result.metrics["analysis_run_id"]


@pytest.mark.parametrize("field, value", [("status", None), ("started_at", "bad"), ("errors", 5), ("module_id", [])])
def test_malformed_journal_is_ignored_without_rewriting_it(tmp_path, mini_adata, field, value):
    context = project(tmp_path, mini_adata)
    result = context.execute_module(Writer(), {})
    journal = Path(result.metrics["run_output_dir"]) / "run.json"
    record = json.loads(journal.read_text())
    if value is None:
        del record[field]
    else:
        record[field] = value
    journal.write_text(json.dumps(record))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.step_status("writer") == "success"
    np.testing.assert_array_equal(restored.adata.X, mini_adata.X)
    assert json.loads(journal.read_text()) == record


def test_commit_is_authoritative_if_process_exits_before_journal_finalization(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    result = context.execute_module(Writer(), {})
    journal = Path(result.metrics["run_output_dir"]) / "run.json"
    record = json.loads(journal.read_text())
    record["status"] = "running"
    journal.write_text(json.dumps(record))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert restored.step_status("writer") == "success"
    assert json.loads(journal.read_text())["status"] == "success"


def test_input_checkpoint_failure_does_not_start_backend(tmp_path, mini_adata, monkeypatch):
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    monkeypatch.setattr(mini_adata, "write_h5ad", lambda *a, **k: (_ for _ in ()).throw(OSError("no space")))
    with pytest.raises(OSError, match="no space"):
        context.execute_module(Writer())
    assert not (tmp_path / "outputs/runs").exists()


def test_failed_run_parameters_are_redacted_on_disk(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    context.execute_module(Writer(), {"api_key": "never-store", "fail": True})
    journal = Path(context.latest_attempt("writer")["record_path"])
    assert "never-store" not in journal.read_text()
    assert "never-store" not in (tmp_path / "project.scatelier").read_text()


def test_saved_checkpoint_is_not_rewritten_on_failed_attempt(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    checkpoint = context.checkpoint_path(context.latest_checkpoint_label())
    digest = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    context.execute_module(Writer(), {"fail": True})
    assert hashlib.sha256(checkpoint.read_bytes()).hexdigest() == digest


def test_failed_initial_manifest_save_does_not_start_backend_or_leak_checkpoint(tmp_path, mini_adata, monkeypatch):
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    monkeypatch.setattr(context, "save_project_file", lambda: (_ for _ in ()).throw(OSError("no space")))
    with pytest.raises(OSError, match="no space"):
        context.execute_module(Writer())
    assert not context.checkpoint_paths
    assert not list((tmp_path / "checkpoints").glob("*.h5ad"))
    assert not (tmp_path / "outputs/runs").exists()


def test_failed_run_does_not_appear_as_current_after_upstream_invalidation(tmp_path, mini_adata):
    context = project(tmp_path, mini_adata)
    module = Writer()
    module.module_id = "s09_markers"
    context.execute_module(module, {"fail": True})
    assert context.step_status("s09_markers") == "failed"
    context.commit_result("s05_normalize", StepResult.ok(adata=context.adata))
    assert AnalysisContext.load_project_file(str(tmp_path)).step_status("s09_markers") == "pending"


def test_isolated_comparison_is_used_by_enrichment_and_export(tmp_path, mini_adata):
    import pandas as pd
    from scatelier.engine.shared.comparison_state import begin_comparison, current_comparisons, publish_comparison

    class Comparison(Writer):
        module_id = "s13_deg"

        def run(self, adata=None, output_dir="", **kwargs):
            identifier = begin_comparison(output_dir)
            folder = Path(output_dir) / "13-deg"
            folder.mkdir()
            path = folder / "deg_test.csv"
            pd.DataFrame({"gene": [f"G{i}" for i in range(40)], "stat": np.linspace(6, -6, 40),
                          "log2FC": np.linspace(2, -2, 40)}).to_csv(path, index=False)
            artifacts = publish_comparison(output_dir, [path], identifier=identifier)
            return StepResult.ok(adata=adata, data_changed=False, artifacts={**artifacts, "tables": [str(path)]})

    context = project(tmp_path, mini_adata)
    result = context.execute_module(Comparison())
    inputs = current_comparisons(context.output_dir)
    assert inputs.files == [Path(result.artifacts["tables"][0])]
    gmt = tmp_path / "sets.gmt"
    gmt.write_text("positive\ttest\t" + "\t".join(f"G{i}" for i in range(10)) + "\nnegative\ttest\t" + "\t".join(f"G{i}" for i in range(30, 40)) + "\n")
    from scatelier.engine.modules.s14_gsea import S13GSEA
    enriched = context.execute_module(S13GSEA(), {"gmt_path": str(gmt), "permutation_num": 50})
    assert enriched.success, enriched.errors
    assert enriched.metrics["tested_terms"] == 2
    exported = context.execute_module(S19Export())
    assert exported.success and exported.metrics["missing_or_excluded_files"] == 0
    with zipfile.ZipFile(exported.artifacts["archive"]) as bundle:
        assert bundle.read("results/13-deg/deg_test.csv") == inputs.files[0].read_bytes()


def test_error_after_manifest_replace_does_not_delete_committed_checkpoint(tmp_path, mini_adata, monkeypatch):
    context = project(tmp_path, mini_adata)
    save = context.save_project_file

    def saved_then_error():
        save()
        raise OSError("cleanup after replace failed")

    monkeypatch.setattr(context, "save_project_file", saved_then_error)
    result = context.execute_module(Writer(), {})
    assert result.success
    reopened = AnalysisContext.load_project_file(str(tmp_path))
    assert reopened.is_complete("writer")
    assert reopened.adata.shape == mini_adata.shape
    assert Path(reopened.step_results["writer"]["artifacts"]["tables"][0]).is_file()
