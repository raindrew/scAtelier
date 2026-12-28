"""Bound upstream inputs, explicit ranking and honest enrichment outcomes."""

import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import gseapy
import numpy as np
import pandas as pd
import pytest

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s13_deg import S12DEG
from scatelier.engine.modules.s14_gsea import S13GSEA
from scatelier.engine.shared.comparison_state import begin_comparison, current_comparisons, publish_comparison
from scatelier.engine.shared.enrichment import prepare_ranking


GENES = ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "CXCL10", "IRF7", "ACTB", "GAPDH", "VIM", "JUN", "FOS"]


@pytest.fixture
def inputs(tmp_path):
    output = tmp_path / "project" / "outputs"
    folder = output / "13-deg"
    folder.mkdir(parents=True)
    path = folder / "deg_current.csv"
    pd.DataFrame({"gene": [f"id{i}" for i in range(len(GENES))], "gene_symbol": GENES,
                  "stat": np.linspace(5, -5, len(GENES)), "log2FC": np.linspace(2, -2, len(GENES))}).to_csv(path, index=False)
    artifacts = publish_comparison(output, [path])
    return output, path, artifacts


@pytest.fixture
def backend(monkeypatch):
    calls = []
    def prerank(**options):
        calls.append(options)
        return SimpleNamespace(res2d=pd.DataFrame({"Term": ["Interferon_Response"], "NES": [1.8], "FDR q-val": [.01]}))
    monkeypatch.setattr(gseapy, "prerank", prerank)
    return calls


def save_project(output, artifacts):
    context = AnalysisContext(project_dir=str(output.parent), output_dir=str(output))
    context.record_step_result("s13_deg", StepResult.ok(artifacts=artifacts, data_changed=False), params={"test_method": "wilcoxon"})
    context.save_project_file()
    return context


def test_only_registered_comparisons_are_used_not_old_csvs(inputs, backend):
    output, path, _artifacts = inputs
    shutil.copyfile(path, path.with_name("deg_stale.csv"))
    result = S13GSEA().run(output_dir=str(output))
    assert result.success and result.metrics["n_comparisons"] == 1
    assert len(backend) == 1 and backend[0]["rnk"].gene.tolist() == GENES
    assert backend[0]["min_size"] == 5
    assert "ascending" in backend[0] and backend[0]["ascending"] is None
    report = json.loads(Path(result.artifacts["provenance_json"]).read_text())
    assert len(report["source_comparison"]["files"]) == 1


def test_changed_table_and_unregistered_old_folders_are_refused(inputs, backend, tmp_path):
    output, path, _ = inputs
    path.write_text(path.read_text() + "other,OTHER,1,1\n")
    result = S13GSEA().run(output_dir=str(output))
    assert not result.success and "changed" in result.errors[0]
    assert not backend
    other = tmp_path / "orphan" / "13-deg"
    other.mkdir(parents=True)
    shutil.copyfile(path, other / "deg_orphan.csv")
    assert not S13GSEA().run(output_dir=str(other.parent)).success


def test_manifest_is_bound_to_the_committed_project_not_a_new_uncommitted_attempt(inputs, backend):
    output, path, artifacts = inputs
    save_project(output, {**artifacts, "tables": [str(path)]})
    publish_comparison(output, [path])
    result = S13GSEA().run(output_dir=str(output))
    assert not result.success and "not committed" in result.errors[0]
    assert not backend


def test_project_manifest_tampering_and_failed_saved_step_cannot_be_enriched(inputs, backend):
    output, path, artifacts = inputs
    context = save_project(output, {**artifacts, "tables": [str(path)]})
    manifest = Path(artifacts["comparison_manifest_json"])
    manifest.write_text(manifest.read_text() + "\n")
    assert not S13GSEA().run(output_dir=str(output)).success
    context.record_step_failure("s13_deg", "Failed rerun")
    context.save_project_file()
    assert not S13GSEA().run(output_dir=str(output)).success
    assert not backend


def test_legacy_project_uses_registered_tables_only_with_an_explicit_warning(inputs, backend):
    output, path, _artifacts = inputs
    (output / "13-analysis-kind.json").write_text('{"analysis_kind":"gene_expression"}')
    save_project(output, {"tables": [str(path)]})
    shutil.copyfile(path, path.with_name("deg_orphan.csv"))
    result = S13GSEA().run(output_dir=str(output))
    assert result.success and len(backend) == 1
    assert any("Legacy" in warning for warning in result.warnings)


def test_branch_and_moved_project_keep_explicit_file_identity(inputs, tmp_path):
    output, path, artifacts = inputs
    context = save_project(output, {**artifacts, "tables": [str(path)]})
    branch = context.create_branch("Enrichment alternative")
    current = current_comparisons(context.output_dir)
    assert current.files[0].is_relative_to(Path(context.output_dir))
    moved = tmp_path / "moved"
    shutil.copytree(context.project_dir, moved)
    restored = AnalysisContext.load_project_file(str(moved), branch)
    restored.save_project_file()
    moved_inputs = current_comparisons(restored.output_dir)
    assert moved_inputs.files[0].is_relative_to(moved)
    moved_inputs.verify_unchanged()


def test_an_older_run_cannot_publish_over_a_newer_running_comparison(inputs):
    output, path, _ = inputs
    older = begin_comparison(output)
    newer = begin_comparison(output)
    with pytest.raises(RuntimeError, match="Another comparison"):
        publish_comparison(output, [path], identifier=older)
    publish_comparison(output, [path], identifier=newer)
    assert current_comparisons(output).provenance["run_id"] == newer


def test_all_backend_failures_are_not_reported_as_no_significant_terms(inputs, monkeypatch):
    output, _path, _ = inputs
    def fail(**options):
        raise RuntimeError("Backend did not run")
    monkeypatch.setattr(gseapy, "prerank", fail)
    result = S13GSEA().run(output_dir=str(output))
    assert not result.success and result.status == "failed"
    assert "not evidence" in result.errors[0]
    assert Path(result.artifacts["failure_report_json"]).exists()


def test_computed_but_nonsignificant_is_a_successful_test_not_empty_execution(inputs, backend):
    output, _path, _ = inputs
    result = S13GSEA().run(params={"fdr_threshold": 0}, output_dir=str(output))
    assert result.success and result.metrics["n_comparisons"] == 1
    assert result.metrics["tested_terms"] == 1 and result.metrics["passing_terms"] == 0
    assert not result.artifacts["figures"]


def test_minimum_size_is_not_lowered_to_get_an_answer(inputs, backend):
    output, _, _ = inputs
    result = S13GSEA().run(params={"min_size": 11}, output_dir=str(output))
    assert not result.success and not backend
    assert any("not lowered" in error for error in result.errors)


def test_input_change_during_backend_execution_prevents_success(inputs, monkeypatch):
    output, path, _ = inputs
    def changed(**options):
        path.write_text(path.read_text() + "changed,CHANGED,1,1\n")
        return SimpleNamespace(res2d=pd.DataFrame({"Term": ["term"], "NES": [1.], "FDR q-val": [.1]}))
    monkeypatch.setattr(gseapy, "prerank", changed)
    result = S13GSEA().run(output_dir=str(output))
    assert not result.success and "changed during" in result.errors[0]


def test_rank_chooses_gene_ids_for_id_gmt_and_symbols_for_symbol_gmt():
    frame = pd.DataFrame({"gene": ["id1", "id2", "id3", "id4"], "gene_symbol": ["A", "B", "C", "D"], "stat": [4, 3, 2, -1]})
    rank, _, settings = prepare_ranking(frame, {"set": ["id1", "id2"]})
    assert rank.gene.tolist() == frame.gene.tolist() and settings["identifier_column"] == "gene"
    rank, _, settings = prepare_ranking(frame, {"set": ["A", "B"]})
    assert rank.gene.tolist() == frame.gene_symbol.tolist() and settings["identifier_column"] == "gene_symbol"


def test_deg_passes_feature_names_to_ranking_without_replacing_ids(tmp_path, mini_adata):
    data = mini_adata
    data.obs["cell_type"] = ["A"] * 50 + ["B"] * 50
    data.var = pd.DataFrame({"feature_name": [f"Gene{i}" for i in range(data.n_vars)]},
                            index=[f"ENSG{i}" for i in range(data.n_vars)])
    params = dict(test_method="wilcoxon", comparison_mode="cross_celltype", celltype_1="A", celltype_2="B")
    result = S12DEG().run(data, params, str(tmp_path))
    assert result.success, result.errors
    table = pd.read_csv(next(tmp_path.rglob("deg_*.csv")))
    assert table.gene_symbol.tolist() == data.var.loc[table.gene].feature_name.tolist()
    for name in ("gene_symbol", "feature_name"):
        frame = table.rename(columns={"gene_symbol": name})
        _, _, audit = prepare_ranking(frame, {"symbols": table.gene_symbol.tolist()}, metric="log2FC")
        assert audit["identifier_column"] == name


def test_rank_excludes_duplicates_nonfinite_and_untestable_but_not_only_padj_na():
    frame = pd.DataFrame({"gene": ["A", "A", "B", "C", "D", "E", "F", "G"],
        "stat": [9, -9, np.inf, 4, 3, 2, -1, 0], "pvals": [.1, .2, .3, .5, .3, .9, .1, np.nan],
        "pvals_adj": [np.nan] * 8})
    rank, audit, settings = prepare_ranking(frame, {"set": ["C", "D"]})
    assert rank.gene.tolist() == ["C", "D", "E", "F"]
    assert set(audit.exclusion_reason) == {"", "duplicate_identifier", "nonfinite_score", "untestable_pvalue"}
    assert settings["excluded_rows"] == 4


def test_ties_are_deterministic_and_raw_fc_ratios_are_not_silently_used():
    frame = pd.DataFrame({"gene": ["B", "A", "C"], "stat": [2, 2, -1], "FC": [4, 2, .5]})
    rank, _, settings = prepare_ranking(frame, {"set": ["A"]})
    assert rank.gene.tolist() == ["A", "B", "C"] and settings["tied_score_rows"] == 2
    with pytest.raises(ValueError, match="unambiguous signed"):
        prepare_ranking(frame, {"set": ["A"]}, "FC")


def test_percent_fdr_and_negative_nes_are_not_misparsed():
    frame = pd.DataFrame({"Term": ["positive", "negative", "bad"], "NES": [1, -2, np.inf], "FDR q-val": ["5%", ".02", "0"]})
    result = S13GSEA()._prepare_matrix(frame, .05)
    assert result.Term.tolist() == ["positive", "negative"]
    assert result.FDR.tolist() == [.05, .02]


def test_failed_deg_rerun_blocks_gsea_and_preserves_old_table(inputs, mini_adata, monkeypatch):
    output, path, _ = inputs
    before = path.read_bytes()
    mini_adata.obs["cell_type"] = ["A"] * 50 + ["B"] * 50
    monkeypatch.setattr(S12DEG, "_run_standard_de", lambda *args: None)
    result = S12DEG().run(mini_adata, {"test_method": "wilcoxon", "comparison_mode": "cross_celltype", "celltype_1": "A", "celltype_2": "B"}, str(output))
    assert not result.success and path.read_bytes() == before
    enrichment = S13GSEA().run(output_dir=str(output))
    assert not enrichment.success and "failed" in enrichment.errors[0]


def test_prerank_does_not_read_or_duplicate_expression(inputs, backend):
    class NoMatrix:
        @property
        def X(self):
            raise AssertionError("Enrichment must not read expression")
    output, _, _ = inputs
    data = NoMatrix()
    result = S13GSEA().run(data, output_dir=str(output))
    assert result.success and result.adata is data and not result.data_changed


def test_custom_gmt_is_supported_and_can_be_reopened_without_the_original_gmt(inputs, backend, tmp_path):
    output, _, _ = inputs
    gmt = tmp_path / "focused.gmt"
    gmt.write_text("set\tdescription\tIFIT1\tIFIT2\tIFIT3\tISG15\tMX1\n")
    result = S13GSEA().run(params={"gmt_path": str(gmt)}, output_dir=str(output))
    assert result.success
    assert backend[0]["gene_sets"] == {"set": ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1"]}
    assert not any("illustrative" in warning for warning in result.warnings)
    report = json.loads(Path(result.artifacts["provenance_json"]).read_text())
    assert report["parameters"]["gmt_path"] == str(gmt)


def test_comparison_file_names_do_not_collide_after_sanitizing_or_truncation():
    module = S12DEG()
    assert module._sanitize_name("A/B") != module._sanitize_name("A_B")
    assert module._sanitize_name("x" * 100 + "A") != module._sanitize_name("x" * 100 + "B")


def test_backed_project_preflight_allows_file_only_enrichment_without_reading_expression():
    from scatelier.engine.preflight import check_module_ready
    class Data:
        isbacked = True

        @property
        def X(self):
            raise AssertionError("Preflight must not load expression")
    context = AnalysisContext(adata=Data(), completed_steps={"s13_deg"})
    assert check_module_ready(S13GSEA(), context, {}).ready


def test_upstream_design_uncertainty_remains_visible_in_enrichment(inputs, backend):
    output, path, _ = inputs
    publish_comparison(output, [path], warnings=["Few biological replicates; inspect uncertainty."])
    result = S13GSEA().run(output_dir=str(output))
    assert result.success
    assert any("Few biological replicates" in warning for warning in result.warnings)


def test_empirical_zero_fdr_is_flagged_and_does_not_create_a_color_scale_of_300():
    import matplotlib.pyplot as plt
    module = S13GSEA()
    with np.errstate(divide="raise", invalid="raise"):
        matrix = module._prepare_matrix(pd.DataFrame({"Term": ["zero", "small"], "NES": [2, -1.5], "FDR q-val": [0, .00001]}), .25)
    assert matrix.loc[matrix.Term.eq("zero"), "-log10(FDR)"].isna().all()
    assert matrix.FDR_is_zero.sum() == 1
    figure = module._build_bubble(matrix, "test", 1 / 201)
    assert max(figure.axes[0].collections[0].get_array()) <= np.log10(201)
    np.testing.assert_allclose(figure.axes[0].collections[0].get_clim(), [0, np.log10(201)])
    assert max(figure.axes[1].get_yticks()) <= np.log10(201)
    plt.close(figure)
