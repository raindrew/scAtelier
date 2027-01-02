"""Scientific regressions for non-destructive QC and honest detection states."""

import sys
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s02_qc import S02QC
from scatelier.engine.modules.s03_doublets import S03DoubletDetection
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.shared.qc import count_source, recommend_qc


def counts_data(n=30):
    matrix = np.tile([20, 30, 50, 100], (n, 1))
    matrix[-1] = [300, 1, 1, 1]
    return anndata.AnnData(
        sparse.csr_matrix(matrix),
        obs=pd.DataFrame({"sample": ["library1"] * n}, index=[f"c{i}" for i in range(n)]),
        var=pd.DataFrame(index=["MT-CO1", "RPL3", "HBB", "CD3D"]),
    )


def preview(adata, tmp_path):
    return S02QC().run(adata, {
        "qc_method": "manual", "min_ncount": 0, "min_nfeature": 0,
        "max_mt_percent": 25, "min_gene_umi": 0,
    }, str(tmp_path))


def test_reference_retention_does_not_feed_back_into_qc(tmp_path):
    data = counts_data(44)
    data.obs["cell_type"] = "unverified"
    data.X[19, 0] = 300
    before = preview(data, tmp_path)
    assert "qc_reference_retention.csv" not in before.artifacts["tables"]
    data.obs["protein_class"] = ["T"] * 20 + ["Unknown"] * 3 + ["B"] * 20 + ["rare"]
    after = preview(data, tmp_path)
    pd.testing.assert_series_equal(before.adata.obs.qc_pass, after.adata.obs.qc_pass)
    table = pd.read_csv(tmp_path / "01-qc/qc_reference_retention.csv")
    assert table.cells.sum() == 41 and set(table.reference) == {"T", "B", "rare"}
    assert after.artifacts["qc_reference_cells"] == 41
    assert any("41/44" in warning for warning in after.warnings)
    assert after.artifacts["qc_retention_gap_pp"] == 5


def test_qc_preserves_every_cell_and_gene_and_exports_reasons(tmp_path):
    data = counts_data()
    data.obs["sample"] = pd.Categorical(data.obs["sample"])
    result = preview(data, tmp_path)
    assert result.success, result.errors
    assert result.adata.shape == data.shape
    assert "qc_pass" not in data.obs
    assert result.adata.obs["qc_pass"].sum() == len(data) - 1
    assert result.adata.obs["qc_reason"].iloc[-1] == "pct_counts_mt"
    assert {"pct_counts_ribo", "pct_counts_hb"}.issubset(result.adata.obs)
    exported = pd.read_csv(tmp_path / "01-qc" / "qc_cell_metrics.csv")
    assert len(exported) == data.n_obs
    path = tmp_path / "with_qc.h5ad"
    result.adata.write_h5ad(path)
    restored = anndata.read_h5ad(path)
    pd.testing.assert_frame_equal(restored.uns["scatelier_qc"]["thresholds"], result.adata.uns["scatelier_qc"]["thresholds"])
    assert preview(restored, tmp_path).success


def test_filter_applies_saved_qc_only_once_and_records_removed_cells(tmp_path):
    qc = preview(counts_data(), tmp_path).adata
    result = S04FilterCells().run(qc, {"filter_doublets": False}, str(tmp_path))
    assert result.success, result.errors
    assert result.adata.n_obs == 29
    assert qc.n_obs == 30
    audit = pd.read_csv(tmp_path / "01-qc" / "cell_filter_decisions.csv", index_col=0)
    assert audit["retained"].sum() == 29
    assert audit.loc["c29", "reason"] == "pct_counts_mt"


def test_incomplete_10x_or_redacted_path_is_actionable(tmp_path):
    from scatelier.engine.modules.s01_load import S01LoadData
    run = S01LoadData().run
    (tmp_path / "matrix.mtx").touch()
    result = run(None, {"samples": [{"path": str(tmp_path)}]})
    assert not result.success and "features.tsv" in result.errors[0] and "barcodes.tsv" in result.errors[0]
    result = run(None, {"samples": [{"path": "[local path omitted]"}]})
    assert not result.success and "original data" in result.errors[0]


def test_partial_qc_fails_before_creating_filter_outputs(tmp_path):
    data = counts_data()
    data.obs["qc_pass"] = True
    run = S04FilterCells().run
    assert not run(data, {"filter_doublets": False}, str(tmp_path)).success
    qc = preview(data, tmp_path).adata
    qc.obs.drop(columns="qc_reason", inplace=True)
    assert not run(qc, {"filter_doublets": False}, str(tmp_path)).success
    qc.obs["qc_reason"] = ""
    qc.obs["qc_pass"] = "False"
    assert not run(qc, {"filter_doublets": False}, str(tmp_path)).success
    assert not S03DoubletDetection().run(qc, {}, str(tmp_path)).success
    assert not (tmp_path / "01-qc" / "cell_filter_decisions.csv").exists()


def test_tags_audit_actual_exclusions_without_driving_selection(tmp_path):
    from scatelier.engine.shared.decision_review import selection_notes
    qc = preview(counts_data(7), tmp_path).adata
    qc.obs["sample"] = ["A"] * 4 + ["B"] * 3
    qc.obs["doublet_status"] = ["tested"] * 6 + ["qc_excluded"]
    qc.obs["predicted_doublet"] = pd.array([True, False, True, False, False, False, None], dtype="boolean")
    qc.obs["doublet_priority"] = pd.array([True, True, False, None, False, False, True], dtype="boolean")
    qc.uns["scatelier_doublets"] = {"batch_key": "sample", "boundary_ready": False}
    run = S04FilterCells().run
    rejected = run(qc, {"boundary_review": True}, str(tmp_path))
    assert not rejected.success and "No eligible boundary pair" in rejected.errors[0]
    base = run(qc, {}, str(tmp_path / "no_tags"))
    assert not base.artifacts["doublet_tag_counts"]
    qc.obs["HTO_classification.global"] = pd.Categorical(
        ["Doublet", "Doublet", "Singlet", None, "negative", " Singlet ", "Doublet"])
    result = run(qc, {}, str(tmp_path))
    assert result.success and result.adata.obs_names.equals(base.adata.obs_names)
    counts = result.artifacts["doublet_tag_counts"]
    assert counts["doublet"]["tested"] == 2 and counts["doublet"]["not_called"] == 1
    assert counts["doublet"]["excluded_qc"] == counts["doublet"]["excluded_doublets"] == 1
    assert counts["singlet"]["excluded_doublets"] == counts["unassigned"]["retained"] == 1
    assert counts["negative"]["cells"] == 1 and len(selection_notes(result.artifacts)) == 3
    table = pd.read_csv(tmp_path / "01-qc" / "doublet_tag_audit.csv")
    assert table.groupby("sample").cells.sum().to_dict() == {"A": 4, "B": 3}
    assert (table.retained + table.excluded_qc + table.excluded_doublets == table.cells).all()
    assert (table.tested + table.untested == table.cells).all()
    assert table.retained_priority.sum() == 1
    assert (table.retained_priority <= table.retained_not_called).all()
    kept = run(qc, {"filter_doublets": False}, str(tmp_path / "keep"))
    assert kept.artifacts["doublet_tag_counts"]["doublet"]["retained_predicted"] == 1
    assert kept.artifacts["doublet_tag_counts"]["singlet"]["excluded_doublets"] == 0


def test_sample_specific_mad_does_not_confuse_different_sequencing_depths():
    data = counts_data(60)
    data.obs["sample"] = ["low"] * 30 + ["high"] * 30
    base = np.arange(100, 130)
    data.obs["total_counts"] = np.r_[base, base * 20]
    data.obs["n_genes_by_counts"] = 4
    data.obs["pct_counts_mt"] = 5.0
    recommend_qc(data, {"min_ncount": 0, "min_nfeature": 0, "max_ncount": 100000})
    assert data.obs["qc_pass"].all()
    table = data.uns["scatelier_qc"]["thresholds"]
    bounds = table[table.metric == "total_counts"].set_index("sample")
    assert bounds.loc["high", "lower"] > bounds.loc["low", "upper"]


def test_qc_reports_extra_adaptive_exclusions_without_double_counting():
    data = counts_data()
    data.obs["total_counts"] = np.r_[np.arange(1000, 1028), 3000, 10]
    data.obs["n_genes_by_counts"] = 400
    data.obs["pct_counts_mt"] = np.r_[np.linspace(2, 3, 28), 12, 12]
    summary, _ = recommend_qc(data, {})
    assert list(data.obs_names[data.obs.qc_adaptive_only]) == ["c28"]
    assert summary.adaptive_only.sum() == 1
    limits = data.uns["scatelier_qc"]["thresholds"].set_index("metric")
    assert limits.loc["total_counts", ["below_lower", "above_upper", "nonfinite"]].tolist() == [1, 1, 0]
    assert limits.loc["pct_counts_mt", "above_upper"] == 2
    recommend_qc(data, {"qc_method": "manual"})
    assert not data.obs.qc_adaptive_only.any()


@pytest.mark.parametrize("method", ["adaptive", "manual"])
def test_high_rna_limit_toggle_is_specific_and_deduplicated(method):
    data = counts_data()
    data.obs["total_counts"] = np.r_[np.arange(1000, 1025), 90000, 90000, np.inf, 1, 2400]
    data.obs["n_genes_by_counts"] = np.r_[np.arange(380, 405), 9000, 9000, 9000, 9000, 400]
    data.obs["pct_counts_mt"] = np.r_[np.repeat(2., 26), 90, 2, 2, 2]
    params = {"qc_method": method}
    summary, _ = recommend_qc(data, params)
    expected = data.obs.qc_pass | data.obs.qc_high_rna_only
    assert summary.high_rna_only.sum() == (2 if method == "adaptive" else 1)
    assert not data.obs.qc_high_rna_only.iloc[26:29].any()
    recommend_qc(data, {**params, "cap_high_rna": False})
    pd.testing.assert_series_equal(data.obs.qc_pass, expected, check_names=False)
    assert not data.obs.qc_high_rna_only.any()
    limits = data.uns["scatelier_qc"]["thresholds"].set_index("metric")
    assert limits.loc["pct_counts_mt", "above_upper"] == 1
    assert limits.loc["total_counts", "nonfinite"] == 1
    assert pd.isna(limits.loc["n_genes_by_counts", "upper"])
    assert not limits.loc["total_counts", "upper_enabled"]


def test_no_mt_symbols_is_not_zero_mt_and_manual_counts_filter_still_works(tmp_path):
    from scatelier.engine.modules.s06_cell_cycle import S06CellCycle
    data = counts_data()
    data.var_names = ["CD4", "RPL3", "HBB", "CD3D"]
    result = preview(data, tmp_path)
    assert result.success and result.adata.obs.qc_pass.all()
    assert result.adata.obs.pct_counts_mt.isna().all()
    assert result.artifacts["qc_mt_upper"] is None and not result.artifacts["qc_mt_available"]
    table = pd.read_csv(tmp_path / "01-qc/qc_thresholds.csv").set_index("metric")
    assert not table.loc["pct_counts_mt", "available"]
    assert not table.loc["pct_counts_mt", ["below_lower", "above_upper", "nonfinite"]].any()
    assert not S06CellCycle().run(result.adata, {"regress_mt": True}).success
    outcome = S04FilterCells().run(result.adata, {
        "filter_mode": "manual", "min_counts": 1, "min_genes": 1, "filter_doublets": False,
    }, str(tmp_path))
    assert outcome.success and outcome.adata.n_obs == data.n_obs


def test_zero_mad_uses_hard_limits_without_flagging_constant_population():
    data = counts_data()
    data.obs["total_counts"] = 1000
    data.obs["n_genes_by_counts"] = 400
    data.obs["pct_counts_mt"] = 2.0
    recommend_qc(data, {})
    assert data.obs["qc_pass"].all()


def test_qc_uses_count_layer_with_ensembl_gene_names(tmp_path):
    from scatelier.engine.modules.s01_load import _input_overview

    data = counts_data()
    data.var["gene_symbols"] = data.var_names
    data.var_names = [f"ENSG{i}" for i in range(data.n_vars)]
    assert _input_overview(data)["standard_mt_found"]
    assert not _input_overview(data[:, ~data.var.gene_symbols.str.lower().str.startswith("mt-")])["standard_mt_found"]
    data.layers["counts"] = data.X.copy()
    data.X = data.X.astype(float)
    data.X.data = np.log1p(data.X.data)
    result = preview(data, tmp_path)
    assert result.success, result.errors
    assert result.adata.obs["total_counts"].iloc[0] == 200
    assert result.adata.var["mt"].sum() == 1
    assert result.adata.uns["scatelier_qc"]["count_source"] == "counts"


def test_count_check_validates_values_not_storage_type_or_normalized_x():
    data = counts_data()
    data.layers["counts"] = data.X.astype("float32")
    data.X = data.X.astype(float).log1p()
    matrix, source = count_source(data)
    assert source == "counts" and matrix is data.layers["counts"]
    data.layers["counts"].data[0] += .25
    with pytest.raises(ValueError, match="integer"):
        count_source(data)


def test_normalized_data_without_raw_counts_cannot_masquerade_as_qc(tmp_path):
    data = counts_data()
    data.X = data.X.astype(float)
    data.X.data = np.log1p(data.X.data)
    assert not preview(data, tmp_path).success
    with pytest.raises(ValueError, match="raw integer"):
        count_source(data)


def test_multi_sample_qc_returns_combined_data_and_preserves_sample_overrides(tmp_path):
    samples = []
    for i, threshold in enumerate([5, 25]):
        data = counts_data()
        path = tmp_path / f"library{i}.h5ad"
        data.write_h5ad(path)
        samples.append({"name": f"library{i}", "path": str(path), "qc_params": {"max_mt_percent": threshold}})
    result = S02QC().run(params={
        "samples": samples, "qc_method": "manual", "min_ncount": 0, "min_nfeature": 0,
    }, output_dir=str(tmp_path))
    assert result.success, result.errors
    assert result.adata.n_obs == 60
    assert result.adata.obs_names.is_unique
    assert result.adata.obs.loc[result.adata.obs["sample"] == "library0", "qc_pass"].sum() == 0
    assert result.adata.obs.loc[result.adata.obs["sample"] == "library1", "qc_pass"].sum() == 29


def test_extreme_doublet_cutoffs_prompt_review_without_forcing_calls(monkeypatch, tmp_path):
    class LowSensitivity:
        threshold_ = .8
        doublet_scores_sim_ = np.linspace(.01, .4, 60)

        def __init__(self, *args, **kwargs):
            pass

        def scrub_doublets(self, **kwargs):
            scores = np.linspace(.01, .3, 30)
            return scores, scores > self.threshold_

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=LowSensitivity))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10}, str(tmp_path))
    assert result.status == "warning" and result.artifacts["threshold_review_libraries"] == 1
    assert result.artifacts["total_doublets"] == 0 and result.artifacts["tested_cells"] == 30
    table = pd.read_csv(tmp_path / "03-doublets/doublet_sample_summary.csv")
    assert table.threshold_review.all() and table.simulated_above_threshold.iloc[0] == 0


def test_missing_scrublet_does_not_assign_singlets(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "scrublet", None)
    data = counts_data()
    result = S03DoubletDetection().run(data, output_dir=str(tmp_path))
    assert not result.success
    assert "predicted_doublet" not in data.obs


def test_skipped_detection_is_not_a_singlet_result(tmp_path):
    data = preview(counts_data(), tmp_path).adata
    result = S03DoubletDetection().run(data, {"min_cells": 100}, str(tmp_path))
    assert result.status == "skipped"
    assert result.adata.obs["doublet_score"].isna().all()
    assert result.artifacts["tested_cells"] == 0
    filtered = S04FilterCells().run(result.adata, {}, str(tmp_path))
    assert not filtered.success
    assert "turn off Remove Doublets" in filtered.errors[0]


def test_all_scrublet_models_failing_is_a_failed_step(monkeypatch, tmp_path):
    class BrokenScrublet:
        def __init__(self, *args, **kwargs):
            raise ValueError("simulation failed")

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=BrokenScrublet))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10}, str(tmp_path))
    assert not result.success
    assert result.adata.obs["doublet_status"].eq("failed").all()
    assert result.adata.obs["doublet_score"].isna().all()


def test_unresolved_threshold_preserves_scores_and_diagnostics(monkeypatch, tmp_path):
    class NoThreshold:
        threshold_ = None
        doublet_scores_sim_ = np.array([0.1, 0.2, 0.3])

        def __init__(self, matrix, **kwargs):
            self.n = matrix.shape[0]

        def scrub_doublets(self, **kwargs):
            return np.linspace(0.01, 0.2, self.n), None

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=NoThreshold))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10}, str(tmp_path))
    assert not result.success
    assert result.adata.obs["doublet_score"].notna().all()
    assert result.adata.obs["doublet_status"].eq("needs_threshold").all()
    assert (tmp_path / "03-doublets" / "doublet_score_distributions.png").exists()
    saved = pd.read_csv(tmp_path / "03-doublets" / "doublet_cell_scores.csv")
    assert saved.predicted_doublet.isna().all()


def test_explicit_threshold_uses_scrublet_call_doublets(monkeypatch, tmp_path):
    class ManualThreshold:
        threshold_ = None

        def __init__(self, matrix, **kwargs):
            self.n = matrix.shape[0]

        def scrub_doublets(self, **kwargs):
            self.scores = np.linspace(0.01, 0.2, self.n)
            return self.scores, None

        def call_doublets(self, threshold):
            self.threshold_ = threshold
            return self.scores > threshold

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=ManualThreshold))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10, "score_threshold": 0.1}, str(tmp_path))
    assert result.success
    assert result.adata.obs["doublet_status"].eq("tested").all()
    assert result.adata.obs["predicted_doublet"].sum() > 0


def test_partial_detection_reports_coverage_and_uses_raw_count_layer(monkeypatch, tmp_path):
    class SuccessfulScrublet:
        threshold_ = 0.2

        def __init__(self, matrix, **kwargs):
            assert sparse.issparse(matrix)
            assert np.allclose(matrix.data, np.rint(matrix.data))
            self.n = matrix.shape[0]

        def scrub_doublets(self, **kwargs):
            return np.repeat(0.1, self.n), np.arange(self.n) == 0

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=SuccessfulScrublet))
    data = counts_data(35)
    data.obs["sample"] = ["large"] * 30 + ["small"] * 5
    data.layers["counts"] = data.X.copy()
    data.X = data.X.astype(float) * 0.123
    result = S03DoubletDetection().run(data, {"min_cells": 10}, str(tmp_path))
    assert result.success and result.status == "warning"
    assert result.artifacts["tested_cells"] == 30
    assert result.artifacts["untested_cells"] == 5
    assert result.artifacts["pct_doublets"] == pytest.approx(100 / 30)
    assert data.obs["doublet_score"].iloc[-5:].isna().all()
    data.write_h5ad(tmp_path / "doublets.h5ad")
    calls = anndata.read_h5ad(tmp_path / "doublets.h5ad").obs["predicted_doublet"]
    assert calls.iloc[-5:].isna().all() and calls.iloc[:30].notna().all()
    assert calls.sum() == 1


def test_legacy_qc_exclusions_are_read_as_missing_without_rewriting_file(tmp_path):
    from scatelier.engine.context import _read_checkpoint
    data = counts_data(4)
    data.uns["scatelier_doublets"] = {"tested_cells": 2}
    data.obs["doublet_status"] = ["tested", "tested", "qc_excluded", "failed"]
    data.obs["predicted_doublet"] = [True, False, False, False]
    path = tmp_path / "old.h5ad"
    data.write_h5ad(path)
    before = path.read_bytes()
    restored = _read_checkpoint(path)
    assert restored.obs.predicted_doublet.iloc[:2].tolist() == [True, False]
    assert restored.obs.predicted_doublet.iloc[2:].isna().all()
    assert path.read_bytes() == before


def test_scrublet_uses_exact_neighbors_and_records_per_cell_evidence(monkeypatch, tmp_path):
    class ExactModel:
        threshold_ = 0.15
        doublet_scores_sim_ = np.linspace(0.01, 0.3, 60)

        def __init__(self, counts, **kwargs):
            self.n = counts.shape[0]

        def scrub_doublets(self, **kwargs):
            assert kwargs["use_approx_neighbors"] is False
            values = np.linspace(0.01, 0.2, self.n)
            return values, values > self.threshold_

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=ExactModel))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10}, str(tmp_path))
    assert result.success, result.errors
    assert result.artifacts["neighbor_search"] == "sklearn_exact"
    saved = pd.read_csv(tmp_path / "03-doublets" / "doublet_cell_scores.csv")
    np.testing.assert_allclose(saved.doublet_score, result.adata.obs.doublet_score)
    assert saved.predicted_doublet.sum() == result.artifacts["total_doublets"]
    simulated = pd.read_csv(tmp_path / "03-doublets" / "doublet_simulated_scores.csv")
    np.testing.assert_allclose(simulated.doublet_score, ExactModel.doublet_scores_sim_)


def test_constant_observed_and_simulated_scores_cannot_be_forced_into_success(monkeypatch, tmp_path):
    class ConstantModel:
        threshold_ = .1
        doublet_scores_sim_ = np.repeat(.001, 60)

        def __init__(self, counts, **kwargs):
            self.n = counts.shape[0]

        def scrub_doublets(self, **kwargs):
            return np.repeat(.001, self.n), np.zeros(self.n, dtype=bool)

        def call_doublets(self, threshold):
            pytest.fail("A manual threshold must not conceal a degenerate model")

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=ConstantModel))
    result = S03DoubletDetection().run(counts_data(), {"min_cells": 10, "score_threshold": .1}, str(tmp_path))
    assert not result.success
    assert result.artifacts["tested_cells"] == 0
    assert "both constant" in str(result.errors)


def test_rerun_skipped_step_clears_previous_completed_status():
    context = AnalysisContext()
    context.mark_complete("s03_doublets", {})
    context.record_step_result("s03_doublets", StepResult.skipped("No eligible libraries"))
    assert not context.is_complete("s03_doublets")


def test_rerun_doublets_invalidates_filters_and_all_their_downstream_results():
    context = AnalysisContext()
    context.completed_steps.update({"s02_qc", "s03_doublets", "s04_filter", "s05_normalize", "s08_clustering"})
    invalidated = context.invalidate_downstream("s03_doublets")
    assert {"s04_filter", "s05_normalize", "s08_clustering"}.issubset(invalidated)
    assert not context.is_complete("s04_filter")


def test_doublet_filtering_requires_a_completed_detection_step():
    from scatelier.engine.preflight import check_module_ready

    context = AnalysisContext(adata=counts_data())
    context.mark_complete("s02_qc", {})
    checked = check_module_ready(S04FilterCells(), context)
    assert not checked.ready
    assert checked.missing_dependencies == ["s03_doublets"]
    assert check_module_ready(S04FilterCells(), context, {"filter_doublets": False}).ready


def test_celltypist_preserves_evidence_and_rejects_low_confidence(monkeypatch, tmp_path):
    from celltypist import models
    import celltypist
    from scatelier.engine.modules.s10_annotation import run_celltypist_annotation

    data = counts_data(4)
    data.obs["leiden"] = ["0", "0", "1", "1"]
    labels = pd.DataFrame({"predicted_labels": ["T"] * 4, "majority_voting": ["T"] * 4}, index=data.obs_names)
    probability = pd.DataFrame({"T": [0.9, 0.9, 0.3, 0.3], "B": [0.1, 0.1, 0.2, 0.2]}, index=data.obs_names)
    monkeypatch.setattr(models, "get_model_path", lambda name: str(tmp_path / name))
    monkeypatch.setattr(models, "download_models", lambda **kwargs: None)
    monkeypatch.setattr(models.Model, "load", lambda name: name)
    monkeypatch.setattr(celltypist, "annotate", lambda *args, **kwargs: SimpleNamespace(predicted_labels=labels, probability_matrix=probability))
    result = run_celltypist_annotation(data)
    assert result == {"0": "T", "1": "Unknown"}
    assert data.obs["celltypist_label"].iloc[-2:].eq("Unknown").all()
    assert data.obs["celltypist_prediction"].eq("T").all()
    assert data.obs["celltypist_confidence"].iloc[0] == 0.9
    from scatelier.engine.modules.s10_annotation import S10Annotation

    data.obsm["X_umap"] = np.arange(8).reshape(4, 2).astype(float)
    result = S10Annotation().run(data, {"method": "celltypist"}, str(tmp_path))
    assert result.success, result.errors
    assert result.adata.obs["cell_type"].iloc[-2:].eq("Unknown").all()
    assert (tmp_path / "10-annotation" / "celltypist_evidence.csv").exists()


def test_assistant_quality_context_resets_when_opening_empty_project():
    from scatelier.engine.llm_bridge import LLMBridge

    data = counts_data()
    data.obs["doublet_status"] = "too_small"
    bridge = LLMBridge()
    bridge.load_context(AnalysisContext(adata=data))
    assert "30 cells have no doublet prediction" in bridge.ctx.to_summary()
    bridge.load_context(AnalysisContext())
    assert bridge.ctx.n_cells == 0
    assert not bridge.ctx.quality_notes


def test_clustering_does_not_reuse_harmony_after_correction_is_disabled(monkeypatch, tmp_path):
    import scanpy as sc
    from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP

    data = counts_data()
    data.obsm["X_pca"] = np.random.default_rng(3).normal(size=(data.n_obs, 3))
    data.obsm["X_harmony"] = np.zeros((data.n_obs, 3))
    data.uns["scatelier_batch"] = {"batch_method": "Harmony", "correction_performed": False}
    selected = []
    monkeypatch.setattr(sc.pp, "neighbors", lambda *args, **kwargs: selected.append(kwargs["use_rep"]))
    monkeypatch.setattr(sc.tl, "leiden", lambda adata, **kwargs: adata.obs.__setitem__("leiden", pd.Categorical(["0"] * adata.n_obs)))
    monkeypatch.setattr(sc.tl, "umap", lambda adata, **kwargs: adata.obsm.__setitem__("X_umap", adata.obsm["X_pca"][:, :2]))
    result = S08ClusteringUMAP().run(data, output_dir=str(tmp_path))
    assert result.success
    assert selected == ["X_pca"]
    assert result.artifacts["neighbor_graph"] == "X_pca"
