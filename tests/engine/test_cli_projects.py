"""CLI initialization and first on-demand load use the same persistence contracts."""

from click.testing import CliRunner

from scatelier.cli.main import cli
from scatelier.engine.context import AnalysisContext
from scatelier.engine.pipeline import Pipeline


def test_init_never_overwrites_an_existing_project(tmp_path):
    runner = CliRunner()
    first = runner.invoke(cli, ["init", str(tmp_path), "--name", "First"])
    assert first.exit_code == 0, first.output
    original = (tmp_path / "project.scatelier").read_bytes()
    second = runner.invoke(cli, ["init", str(tmp_path), "--name", "Replacement"])
    assert second.exit_code != 0 and "already exists" in second.output
    assert (tmp_path / "project.scatelier").read_bytes() == original


def test_cli_prints_step_warnings_after_success(tmp_path, monkeypatch):
    from scatelier.engine.base import StepResult

    runner = CliRunner()
    assert runner.invoke(cli, ["init", str(tmp_path)]).exit_code == 0
    monkeypatch.setattr(Pipeline, "execute", lambda *a, **kw: {
        "s03_doublets": StepResult.ok(adata=None, warnings=["Review doublet thresholds"])})
    result = runner.invoke(cli, ["run", str(tmp_path), "-t", "s04_filter"])
    assert result.exit_code == 0 and "[s03_doublets] Warning: Review doublet thresholds" in result.output


def test_cli_loads_configured_source_before_building_data_dependent_dag(tmp_path, mini_adata, monkeypatch):
    source = tmp_path / "counts.h5ad"
    mini_adata.write_h5ad(source)
    project = tmp_path / "project"
    context = AnalysisContext(project_dir=str(project), output_dir=str(project / "outputs"),
        samples=[{"path": str(source)}], params={"s01_load": {"load_mode": "backed"}})
    context.save_project_file()
    calls = []

    def execute(pipeline, **kwargs):
        assert pipeline.context.adata.isbacked
        assert pipeline._topological_sort("s08_clustering") == ["s01_load", "s08_clustering"]
        calls.append(True)
        return {}
    monkeypatch.setattr(Pipeline, "execute", execute)
    result = CliRunner().invoke(cli, ["run", str(project), "--target", "s08_clustering"])
    assert result.exit_code == 0, result.output
    assert calls
    restored = AnalysisContext.load_project_file(str(project))
    assert restored.is_complete("s01_load") and restored.adata.isbacked
    restored.adata.close()


def test_readonly_assessment_is_only_included_when_explicitly_targeted(tmp_path, mini_adata, monkeypatch):
    context = AnalysisContext(project_dir=str(tmp_path), adata=mini_adata)
    from scatelier.engine.base import StepResult
    context.commit_result("s01_load", StepResult.ok(adata=mini_adata))
    seen = []

    def execute(pipeline, **kwargs):
        seen.append((kwargs.get("target"), "s07_assess" in pipeline._modules))
        return {}
    monkeypatch.setattr(Pipeline, "execute", execute)
    runner = CliRunner()
    default = runner.invoke(cli, ["run", str(tmp_path)])
    assert default.exit_code == 0, default.output
    targeted = runner.invoke(cli, ["run", str(tmp_path), "--target", "s07_assess"])
    assert targeted.exit_code == 0, targeted.output
    assert seen == [(None, False), ("s07_assess", True)]
