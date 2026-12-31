"""A results bundle is branch-specific, complete about omissions and matrix-free."""

import copy
import json
from pathlib import Path
import shutil
from types import SimpleNamespace
import zipfile

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import export_state, sha256
from scatelier.engine.modules.s19_export import S19Export
import scatelier.engine.modules.s19_export as export_module


@pytest.fixture
def project(tmp_path, monkeypatch):
    monkeypatch.setattr(export_module, "_detect_installed_packages", lambda: {"scanpy": "test", "anndata": "test"})
    folder = tmp_path / "project"
    output = folder / "outputs"
    (output / "09-markers").mkdir(parents=True)
    marker = output / "09-markers" / "markers.csv"
    marker.write_text("gene,score\nCOL1A1,2\n", encoding="utf-8")
    context = AnalysisContext(project_dir=str(folder), output_dir=str(output), project_name="Results")
    context.record_step_result("s09_markers", StepResult.ok(artifacts={"marker_csv": str(marker)}),
                               params={"method": "wilcoxon", "nested": {"api_key": "do-not-export"}})
    context.plugin_data = {"interactive_annotations": {"leiden": {"0": "Reviewed"}}, "auth": {"access_token": "hidden"}}
    context.save_project_file()
    return context


def run(context, data=None, **params):
    return S19Export().run(data, params, output_dir=context.output_dir)


def bundle(result):
    return Path(result.artifacts["output_dir"])


def test_export_preserves_original_step_environment_and_parameters(project):
    step = project.step_results["s09_markers"]
    assert step["environment"]["architecture"]
    assert step["environment"]["packages"]["scanpy"]
    step["environment"]["python"] = "3.11.1"
    project.save_project_file()
    with zipfile.ZipFile(run(project).artifacts["archive"]) as archive:
        record = json.loads(archive.read("parameters.json"))["step_results"]["s09_markers"]
        assert record["environment"] == step["environment"]
        assert record["params"]["method"] == "wilcoxon"
        assert record["params"]["nested"]["api_key"] == "[redacted]"


@pytest.mark.parametrize("module,reason,warning,expected_warning", [
    ("s07_batch", "pass_through", "", False),
    ("s07_batch", "skipped", "", False),
    ("s07_batch", "pass_through", "Review input", True),
    ("s07_batch", "unavailable", "", True),
    ("s03_doublets", "skipped", "", True),
])
def test_export_distinguishes_expected_batch_skip(project, module, reason, warning, expected_warning):
    project.record_step_result(module, StepResult(
        status="skipped", warnings=[warning] if warning else [],
        artifacts={"batch_status": reason, "correction_performed": False,
                   "batch_enabled": reason != "skipped", "n_batches": 1},
    ))
    project.save_project_file()
    result = run(project)
    assert result.status == "success" and not result.warnings
    assert bool(result.artifacts["upstream_notes"]) == expected_warning
    snapshot = json.loads((bundle(result) / "project_snapshot.json").read_text())
    assert snapshot["step_results"][module]["status"] == "skipped"


@pytest.mark.parametrize("lang", ["en", "zh"])
def test_export_includes_model_versions_without_warning_text(project, monkeypatch, lang):
    from scatelier.engine.shared import i18n

    monkeypatch.setattr(i18n, "_current_language", lang)
    for trained, visible in (("0.24.1", True), ("0.24.1\nprivate note", False)):
        project.record_step_result("s10_annotation", StepResult.ok(
            warnings=["private input"], artifacts={"sklearn_training": trained, "sklearn_runtime": "1.9.0"}))
        project.save_project_file()
        summary = (bundle(run(project)) / "analysis_summary.md").read_text()
        assert ("0.24.1" in summary and "1.9.0" in summary) == visible
        assert "private" not in summary


def test_export_names_the_step_without_copying_diagnostics(project, monkeypatch):
    from scatelier.engine.shared import i18n
    from scatelier.engine.modules.s11_module_scores import S11ModuleScores

    monkeypatch.setattr(i18n, "_current_language", "zh")
    project.record_step_result(S11ModuleScores.module_id, StepResult.ok(warnings=["private input"]))
    project.save_project_file()
    result = run(project)
    assert result.status == "success" and not result.warnings
    assert result.artifacts["upstream_notes"] == ["基因集评分: 完成，但有警告"]
    summary = (bundle(result) / "analysis_summary.md").read_text()
    assert "基因集评分" in summary and "private input" not in summary
    assert "## 需复核的上游步骤" in summary and "## Upstream" not in summary
    assert "## 分析警告记录" in summary and "s11_modules: 1 条" in summary
    for name in ("parameters.json", "project_snapshot.json"):
        snapshot = (bundle(result) / name).read_text()
        assert "private input" not in snapshot
        assert json.loads(snapshot)["step_results"][S11ModuleScores.module_id]["warning_count"] == 1
    assert project.step_results[S11ModuleScores.module_id]["warnings"] == ["private input"]


@pytest.mark.parametrize("include_params", [True, False])
def test_export_keeps_step_and_attempt_diagnostics_local(project, include_params):
    from scatelier.engine.runs import ATTEMPTS

    project.record_step_failure("s14_gsea", "private-record in failure")
    project.step_results["s09_markers"]["messages"] = ["private-record in progress"]
    project.plugin_data[ATTEMPTS] = {
        "s09_markers": {"status": "failed", "errors": ["private-record in retry"]},
    }
    project.save_project_file()
    manifest = Path(project.project_dir, "project.scatelier")
    original = manifest.read_bytes()
    assert original.count(b"private-record") >= 3
    with zipfile.ZipFile(run(project, include_params=include_params).artifacts["archive"]) as archive:
        for name in ("Methods.en.md", "Methods.zh-CN.md"):
            assert (name in archive.namelist()) == include_params
        assert all(b"private-record" not in archive.read(name) for name in archive.namelist())
        snapshot = json.loads(archive.read("project_snapshot.json"))
        assert snapshot["step_results"]["s14_gsea"]["error_count"] == 1
        assert snapshot["step_results"]["s09_markers"]["message_count"] == 1
        attempt = snapshot["plugin_data"][ATTEMPTS]["s09_markers"]
        assert attempt == {"status": "failed", "error_count": 1}
    assert manifest.read_bytes() == original


def test_methods_use_completed_results_not_current_settings_or_untrusted_text(project):
    project.record_step_result("s01_load", StepResult.ok(artifacts={
        "n_cells": 8268, "n_samples": 2, "n_donors": 8, "samples": ["private-input"],
    }))
    project.record_step_result("s02_qc", StepResult.ok(artifacts={
        "n_cells_before": 8268, "n_flagged": 179, "cap_high_rna": False,
        "qc_ranges": {"total_counts": {"lower": [20, 50]}}, "qc_method": "adaptive",
    }), params={"cap_high_rna": True})
    project.record_step_result("s04_filter", StepResult.ok(artifacts={
        "filter_mode": "manual", "manual_limits": {"min_genes": 99, "min_counts": 45, "max_counts": 999},
        "n_after": 8041, "excluded_qc": 227, "excluded_doublets": 0, "filter_doublets": False,
    }))
    project.record_step_result("s07_batch", StepResult.ok(artifacts={
        "batch_method": "Harmony", "batch_status": "correction_failed", "correction_performed": False,
    }, warnings=["private-input"]))
    project.record_step_result("s10_annotation", StepResult.ok(artifacts={
        "method": "celltypist", "reference_models": [{"model": "private-input",
        "model_sha256": "private-input", "sklearn_training": "1.2 private-input", "min_confidence": "private-input"}],
    }))
    project.save_project_file()
    result = run(project)
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        files = {item["path"]: item for item in json.loads(archive.read("result_manifest.json"))["files"]}
        for lang in ("en", "zh"):
            path = Path(result.artifacts["methods_" + lang])
            doc = archive.read(path.name).decode()
            assert path.read_text() == doc and sha256(path) == files[path.name]["sha256"]
            assert "private-input" not in doc and "Harmony" not in doc
            assert "20–50" in doc and "8041" in doc and "179" in doc and "genes ≥ 99" in doc
            assert ("No upper limits" if lang == "en" else "均不设上限") in doc
            assert ("correction failed" if lang == "en" else "校正失败") in doc


def test_methods_include_review_denominators_and_completed_gene_panels_only():
    from scatelier.engine.methods import render_methods
    artifacts = {
        "s10_annotation": dict(lineage_version="lineage-v1", lineage_revised=8,
                               lineage_conflict=10, lineage_isolated=1, lineage_limited_panel=4),
        "s11_modules": dict(n_modules=13, set_count=14, score_method="scanpy", modules=["private"]),
        "s15_genepanel": dict(n_genes=5, n_figures=2, feature_ids=["private"]),
    }
    snapshot = {"completed_steps": list(artifacts), "step_results": {
        key: {"status": "success", "artifacts": data} for key, data in artifacts.items()}}
    en = render_methods(snapshot, {}, lang="en")
    zh = render_methods(snapshot, {}, lang="zh")
    assert "11 (10 conflicts and 1 isolated" in en and "复核共 11 个" in zh
    assert "5 genes, 2 figures" in en and "5 个基因，2 张图" in zh
    assert all("13/14" in doc and "private" not in doc for doc in (en, zh))
    snapshot["step_results"]["s11_modules"]["status"] = "failed"
    assert "13/14" not in render_methods(snapshot, {}, lang="en")


def test_methods_reuse_bbknn_and_ignore_stale_or_failed_modules():
    from scatelier.engine.methods import render_methods

    def step(**fields):
        return {"status": "success", "artifacts": fields}

    snapshot = {"completed_steps": ["s08_clustering", "s05_normalize", "s09_markers"], "step_results": {
        "s08_clustering": step(n_clusters=15, clustering={"representation": "BBKNN", "partition_sha256": "a" * 64}),
        "s07_batch": step(batch_method="Harmony", correction_performed=True),
        "s05_normalize": {"status": "failed", "artifacts": {"n_hvg": 4567}},
        "s09_markers": step(gene_scope="skipped_single_cluster"),
    }}
    text = render_methods(snapshot, {}, lang="en")
    assert "reused the BBKNN graph" in text and "k=" not in text and "a" * 64 in text
    assert all(value not in text for value in ("4567", "Harmony", "Wilcoxon"))


def test_export_retains_assistant_status_without_conversation(project):
    from scatelier.engine.runs import ATTEMPTS

    project.record_step_result("s20_llm", StepResult.ok(artifacts={"response": "private-answer"}),
                               params={"custom_prompt": "private-question"})
    project.plugin_data[ATTEMPTS] = {"s20_llm": {"status": "success", "parameters": {"custom_prompt": "private-question"}}}
    project.save_project_file()
    manifest = Path(project.project_dir, "project.scatelier").read_text()
    assert "private-question" in manifest and "do-not-export" not in manifest
    with zipfile.ZipFile(run(project).artifacts["archive"]) as archive:
        for name in archive.namelist():
            assert b"private-question" not in archive.read(name)
            assert b"private-answer" not in archive.read(name)
        snapshot = json.loads(archive.read("project_snapshot.json"))
        assert snapshot["step_results"]["s20_llm"] == {"success": True, "status": "success"}
    assert Path(project.project_dir, "project.scatelier").read_text() == manifest


def test_archive_copies_registered_results_records_checksums_and_never_changes_source(project):
    original = (Path(project.project_dir) / "project.scatelier").read_bytes()
    result = run(project)
    folder = bundle(result)
    assert result.success and not result.warnings and not result.data_changed
    manifest = json.loads((folder / "result_manifest.json").read_text())
    assert manifest["branch_id"] == "main"
    assert not manifest["expression_matrices_included"]
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        assert archive.testzip() is None
        assert len(archive.namelist()) == result.metrics["archive_files"]
        assert "results/09-markers/markers.csv" in archive.namelist()
        assert "project.scatelier" not in archive.namelist()
        for item in manifest["files"]:
            assert sha256(folder / item["path"]) == item["sha256"]
            assert (folder / item["path"]).stat().st_size == item["bytes"]
            assert archive.read(item["path"]) == (folder / item["path"]).read_bytes()
    assert (Path(project.project_dir) / "project.scatelier").read_bytes() == original
    snapshot = json.loads((folder / "project_snapshot.json").read_text())
    assert snapshot["plugin_data"]["interactive_annotations"]["leiden"]["0"] == "Reviewed"
    for filename in ("project_snapshot.json", "parameters.json"):
        content = (folder / filename).read_text()
        assert "do-not-export" not in content and "hidden" not in content
    assert "not a reopenable project" in (folder / "analysis_summary.md").read_text()


def test_paths_are_removed_from_shareable_files_but_preserved_in_project(project, tmp_path, mini_adata):
    external = str(tmp_path / "private donor" / "raw.h5")
    project.plugin_data["paths"] = {external: 1, external + ".bak": 2}
    project.plugin_data["note"] = f"Missing: {external}"
    project.plugin_data["values"] = ["https://example.org/example", "T/NK", "relative/file.csv", 0.25]
    project.step_results["s09_markers"]["artifacts"]["missing_csv"] = external
    project.save_project_file()
    mini_adata.obs["ambient_raw_path"] = external
    result = run(project, mini_adata, nested=[external, Path(external).as_uri(), r"C:\private donor\raw.h5",
                                              r"\\host\private donor\raw.h5", "~/private donor/raw.h5"])
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        for filename in archive.namelist():
            content = archive.read(filename)
            assert str(tmp_path).encode() not in content and b"private donor" not in content
        snapshot = json.loads(archive.read("project_snapshot.json"))
        assert sorted(snapshot["plugin_data"]["paths"].values()) == [1, 2]
        assert snapshot["plugin_data"]["values"] == project.plugin_data["values"]
        assert snapshot["project_dir"] == "."
        assert b"ambient_raw_path" not in archive.read("metadata/cells.csv")
    assert external in (Path(project.project_dir) / "project.scatelier").read_text()
    assert (mini_adata.obs["ambient_raw_path"] == external).all()


def test_old_qc_and_registered_json_are_sanitized_with_separate_checksums(project, tmp_path):
    folder = Path(project.output_dir) / "09-markers"
    data = str(tmp_path / "donor, private.h5")
    qc, provenance = folder / "qc_cell_metrics.csv", folder / "metrics.json"
    qc.write_text(f'cell,ambient_raw_path,score\ncellA,"{data}",0.100\n')
    provenance.write_text(json.dumps({"file": data, "score": 0.1}))
    project.step_results["s09_markers"]["artifacts"]["tables"] = [qc.name, provenance.name]
    project.save_project_file()
    dest = bundle(run(project))
    manifest = json.loads((dest / "result_manifest.json").read_text())
    changed = [item for item in manifest["files"] if "source_transform" in item]
    assert len(changed) == 2
    for record in changed:
        original = Path(project.output_dir) / record["source"]
        exported = dest / record["path"]
        assert data in original.read_text() and data not in exported.read_text()
        assert sha256(original) == record["source_sha256"]
        assert sha256(exported) == record["sha256"] != record["source_sha256"]
    assert (dest / "results/09-markers/qc_cell_metrics.csv").read_text() == "cell,score\ncellA,0.100\n"


def test_reference_export_includes_tables_and_identifies_excluded_model(project):
    files = {"summary": "scalable_analysis.json", "cell_analysis": "cell_analysis.csv.gz",
             "gene_counts": "gene_counts.csv", "reference_model": "reference_model.npz"}
    for filename in files.values():
        (Path(project.output_dir) / filename).write_bytes(b"reference")
    project.record_step_result("s08_clustering", StepResult.ok(artifacts=files))
    project.save_project_file()
    result = run(project)
    assert result.success and result.warnings
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        manifest = json.loads(archive.read("result_manifest.json"))
        for key in ("summary", "cell_analysis", "gene_counts"):
            assert archive.read("results/" + files[key]) == b"reference"
        assert not any(name.endswith(".npz") for name in archive.namelist())
        assert manifest["issues"] == [{"module_id": "s08_clustering", "reference": "reference_model.npz",
                                       "reason": "matrix_or_unsupported_type"}]


def test_missing_invalidated_failed_and_unregistered_outputs_are_not_silently_packaged(project):
    output = Path(project.output_dir)
    (output / "09-markers" / "orphan.csv").write_text("old results")
    (output / "13-deg").mkdir()
    (output / "13-deg" / "stale.csv").write_text("old DEG")
    project.record_step_result("s13_deg", StepResult.ok(artifacts={"tables": ["stale.csv"]}))
    project.completed_steps.discard("s13_deg")
    project.record_step_failure("s14_gsea", "Failed enrichment")
    project.step_results["s09_markers"]["artifacts"]["top_markers_csv"] = "missing.csv"
    project.save_project_file()
    result = run(project)
    assert result.warnings and result.success
    manifest = json.loads((bundle(result) / "result_manifest.json").read_text())
    assert len(manifest["issues"]) == 1
    assert manifest["issues"][0]["reference"] == "missing.csv"
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        assert not any("orphan" in name or "stale" in name for name in archive.namelist())
        assert "s14_gsea: failed" in archive.read("analysis_summary.md").decode()


def test_relative_figures_use_module_folder_not_arbitrary_same_name_search(project):
    output = Path(project.output_dir)
    (output / "02-integration").mkdir()
    (output / "02-integration" / "same.png").write_bytes(b"correct")
    (output / "09-markers" / "same.png").write_bytes(b"wrong")
    project.record_step_result("s08_clustering", StepResult.ok(artifacts={"figures": ["same.png"]}))
    project.save_project_file()
    result = run(project)
    assert (bundle(result) / "results/02-integration/same.png").read_bytes() == b"correct"


def test_each_branch_uses_its_saved_results_even_if_another_branch_is_active(project):
    main_output = project.output_dir
    child = project.create_branch("Alternative")
    marker = Path(project.output_dir) / "09-markers/markers.csv"
    marker.write_text("gene,score\nCHILD,8\n")
    project.params["s09_markers"]["method"] = "t-test"
    project.save_project_file()
    child_result = run(project)
    parent_result = S19Export().run(output_dir=main_output)
    child_manifest = json.loads((bundle(child_result) / "result_manifest.json").read_text())
    parent_manifest = json.loads((bundle(parent_result) / "result_manifest.json").read_text())
    assert child_manifest["branch_id"] == child
    assert parent_manifest["branch_id"] == "main"
    assert "CHILD" in (bundle(child_result) / "results/09-markers/markers.csv").read_text()
    assert "COL1A1" in (bundle(parent_result) / "results/09-markers/markers.csv").read_text()
    assert json.loads((bundle(parent_result) / "parameters.json").read_text())["analysis_parameters"]["s09_markers"]["method"] == "wilcoxon"


def test_moved_project_and_branch_paths_are_rebased_without_loading_a_checkpoint(project, tmp_path):
    branch = project.create_branch("Moved")
    moved = tmp_path / "moved"
    shutil.copytree(project.project_dir, moved)
    output = moved / "branches" / branch / "outputs"
    result = S19Export().run(output_dir=str(output))
    assert result.success and not result.warnings
    assert (bundle(result) / "results/09-markers/markers.csv").exists()
    marker = json.loads((bundle(result) / "parameters.json").read_text())["step_results"]["s09_markers"]["artifacts"]["marker_csv"]
    assert marker == (output / "09-markers/markers.csv").relative_to(moved).as_posix()


def test_metadata_and_embeddings_do_not_read_expression(project):
    class MatrixGuard:
        obs = pd.DataFrame({"leiden": ["0", "1"], "interactive_cell_type": ["Reviewed", "Unknown"]}, index=["a", "b"])
        var = pd.DataFrame({"gene_symbol": ["COL1A1"]}, index=["id1"])
        obsm = {"X_umap": np.array([[1, 2], [3, 4]]), "X_pca": np.ones((2, 50))}
        obs_names = obs.index
        n_obs, n_vars = 2, 1

        @property
        def X(self):
            raise AssertionError("Export must never load expression")

        layers = X
        raw = X

    result = run(project, MatrixGuard())
    folder = bundle(result)
    cells = pd.read_csv(folder / "metadata/cells.csv", index_col=0)
    assert cells.index.tolist() == ["a", "b"]
    assert cells["interactive_cell_type"].tolist() == ["Reviewed", "Unknown"]
    assert (folder / "metadata/X_umap.csv").exists()
    assert not (folder / "metadata/X_pca.csv").exists()


def test_no_data_export_does_not_crash_on_na_numeric_formatting(project):
    result = run(project)
    assert result.success
    assert "Cells: N/A" in (bundle(result) / "analysis_summary.md").read_text()


def test_repeated_export_preserves_prior_archive_and_disabled_options_leave_no_remnants(project):
    first = run(project)
    original_hash = sha256(first.artifacts["archive"])
    second = run(project, include_source=False, include_citations=False, include_params=False)
    assert bundle(first) != bundle(second)
    assert sha256(first.artifacts["archive"]) == original_hash
    with zipfile.ZipFile(second.artifacts["archive"]) as archive:
        assert not {"parameters.json", "citations.bib", "project_scripts.zip"} & set(archive.namelist())
        snapshot = json.loads(archive.read("project_snapshot.json"))
        assert "params" not in snapshot
        assert "params" not in snapshot["step_results"]["s09_markers"]


def test_scripts_exclude_configuration_caches_other_branches_and_symlinks(project, tmp_path):
    root = Path(project.project_dir)
    (root / "analysis.py").write_text("print('example')")
    (root / "credentials.json").write_text('{"api_key":"do-not-collect"}')
    (root / ".venv").mkdir()
    (root / ".venv" / "package.py").write_text("ignore")
    (root / "branches").mkdir()
    (root / "branches" / "other.py").write_text("ignore")
    external = tmp_path / "external.py"
    external.write_text("ignore")
    (root / "external.py").symlink_to(external)
    (Path(project.output_dir) / "generated.py").write_text("ignore")
    assert not (bundle(run(project)) / "project_scripts.zip").exists()
    result = run(project, include_source=True)
    with zipfile.ZipFile(bundle(result) / "project_scripts.zip") as archive:
        assert archive.namelist() == ["analysis.py"]


def test_external_or_symlink_results_and_matrices_are_excluded_with_warning(project, tmp_path):
    output = Path(project.output_dir)
    external = tmp_path / "secret.csv"
    external.write_text("not a project result")
    (output / "09-markers" / "linked.csv").symlink_to(external)
    (output / "09-markers" / "matrix.h5ad").write_text("not metadata")
    project.step_results["s09_markers"]["artifacts"].update(tables=[str(external), "linked.csv", "matrix.h5ad"])
    project.save_project_file()
    result = run(project)
    assert result.metrics["missing_or_excluded_files"] == 3
    with zipfile.ZipFile(result.artifacts["archive"]) as archive:
        assert not any(name.endswith(("secret.csv", "linked.csv", "matrix.h5ad")) for name in archive.namelist())


def test_incomplete_build_is_removed_and_old_archive_survives(project, monkeypatch):
    first = run(project)
    original = sha256(first.artifacts["archive"])
    def fail(*args):
        raise OSError("No disk space")
    monkeypatch.setattr(export_module, "write_metadata", fail)
    with pytest.raises(OSError, match="disk space"):
        run(project)
    assert sha256(first.artifacts["archive"]) == original
    assert list((Path(project.output_dir) / "19-export").iterdir()) == [bundle(first)]


@pytest.mark.parametrize("modified", [True, False])
def test_timestamp_refresh_requires_matching_bytes(project, monkeypatch, modified):
    import os
    from scatelier.engine import export_archive

    original = export_archive._copy_result

    def touched(source, target, root):
        result = original(source, target, root)
        stat = source.stat()
        if modified:
            source.write_bytes(source.read_bytes().replace(b"COL1A1", b"COL1A2"))
        os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 2_000_000_000))
        return result

    monkeypatch.setattr(export_archive, "_copy_result", touched)
    if modified:
        with pytest.raises(OSError, match="changed while exporting"):
            run(project)
    else:
        assert run(project).success


def test_manifest_change_during_export_prevents_false_success(project, monkeypatch):
    def changed(*args):
        project.project_name = "Changed elsewhere"
        project.save_project_file()
    monkeypatch.setattr(export_module, "write_metadata", changed)
    with pytest.raises(RuntimeError, match="changed while exporting"):
        run(project)
    assert not list((Path(project.output_dir) / "19-export").iterdir())


def test_wrong_project_and_corrupt_manifest_fail_instead_of_empty_success(project, tmp_path):
    with pytest.raises(ValueError, match="does not belong"):
        S19Export().run(params={"project_dir": project.project_dir}, output_dir=str(tmp_path / "elsewhere"))
    with pytest.raises(ValueError, match="No saved project"):
        S19Export().run(output_dir=str(tmp_path / "elsewhere"))
    (Path(project.project_dir) / "project.scatelier").write_text("broken")
    with pytest.raises(json.JSONDecodeError):
        run(project)


def test_explicit_project_folder_cannot_silently_export_another_branch(project, tmp_path):
    other = tmp_path / "other"
    other.mkdir()
    state = copy.deepcopy(project.to_dict())
    state.update(project_dir=str(other), output_dir=str(other / "outputs"))
    (other / "project.scatelier").write_text(json.dumps(state))
    with pytest.raises(ValueError, match="does not belong"):
        export_state(project.output_dir, str(other))


def test_versions_use_distribution_metadata_not_a_subprocess(monkeypatch):
    dist = SimpleNamespace(metadata={"Name": "Some-Package"}, version="1.2.3")
    monkeypatch.setattr(export_module, "distributions", lambda: [dist])
    assert export_module._detect_installed_packages() == {"some-package": "1.2.3"}
