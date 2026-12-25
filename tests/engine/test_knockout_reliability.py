"""Counts, feature identity, independent KO and unsigned-score contracts."""

import json
from pathlib import Path
from types import SimpleNamespace

from anndata import AnnData
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.modules import s18_knk as knk
from scatelier.engine.shared.knockout import prepare_input, validate_result


@pytest.fixture
def counts():
    values = np.random.default_rng(7).poisson(3, (80, 45)).astype(float)
    data = AnnData(sparse.csr_matrix(values), obs=pd.DataFrame(index=[f"c{i}" for i in range(80)]),
        var=pd.DataFrame(index=[f"id{i}" for i in range(45)]))
    data.layers["counts"] = data.X.copy()
    data.obs["label"] = ["A"] * 40 + ["AA"] * 40
    data.var["gene_symbols"] = [f"GENE{i}" for i in range(45)]
    return data


def result_frame(genes, fdr=.8):
    return pd.DataFrame({"Gene": list(genes), "FC": np.arange(len(genes), dtype=float), "adjusted p-value": fdr})


def test_counts_layer_wins_over_scaled_x_and_exact_population(counts):
    counts.X = -np.ones(counts.shape)
    before = counts.layers["counts"].copy()
    params = {"annotation_col": "label", "population": "A", "max_cells": 25, "n_top_genes": 30}
    expr, targets, selection, mappings, options = prepare_input(counts, params, ["gene3", "id3"])
    assert expr.shape == (30, 25) and targets == ["id3"] and len(mappings) == 2
    assert options["counts_source"] == "layers/counts"
    assert set(expr.columns).issubset(set(counts.obs_names[:40]))
    np.testing.assert_array_equal(expr.T, before[counts.obs_names.get_indexer(expr.columns)][:, counts.var_names.get_indexer(expr.index)].toarray())
    assert selection.selected.sum() == 25 and (selection.iloc[40:].reason == "outside_population").all()
    pd.testing.assert_frame_equal(expr, prepare_input(counts, params, ["gene3", "id3"])[0])


@pytest.mark.parametrize("bad", ["missing", "Ambiguous"])
def test_missing_or_ambiguous_targets_never_silently_skipped(counts, bad):
    counts.var.loc[["id0", "id1"], "gene_symbols"] = "Ambiguous"
    with pytest.raises(ValueError, match="missing or ambiguous"):
        prepare_input(counts, {}, ["id2", bad])
    assert prepare_input(counts, {}, ["id0"])[1] == ["id0"]


@pytest.mark.parametrize("kind", ["log", "negative", "nan"])
def test_non_counts_are_rejected_without_raw_fallback(counts, kind):
    counts.raw = counts.copy()
    del counts.layers["counts"]
    values = counts.X.toarray()
    counts.X = np.log1p(values) if kind == "log" else -values if kind == "negative" else values * np.nan
    with pytest.raises(ValueError, match="integer counts"):
        prepare_input(counts, {}, ["id0"])


@pytest.mark.parametrize("params", [{"annotation_col": "label", "population": "Absent"},
    {"annotation_col": "label"}, {"n_top_genes": 1501}, {"max_cells": 19}])
def test_invalid_population_and_resource_limits_fail(counts, params):
    with pytest.raises(ValueError):
        prepare_input(counts, params, ["id0"])


def test_zero_and_constant_targets_fail(counts):
    values = counts.layers["counts"].toarray()
    values[:, 0] = 0
    counts.layers["counts"] = values
    with pytest.raises(ValueError, match="unexpressed or constant"):
        prepare_input(counts, {}, ["id0"])


def test_score_contract_requires_adjusted_p_unsigned_fc_and_exact_panel():
    frame = result_frame(["A", "B"])
    validate_result(frame, ["A", "B"])
    for changed in (frame.rename(columns={"adjusted p-value": "p-value"}), frame.assign(FC=[-1, 2]),
        frame.assign(Gene=["A", "A"]), frame.assign(**{"adjusted p-value": [0, 2]})):
        with pytest.raises(ValueError):
            validate_result(changed, ["A", "B"])
    with pytest.raises(ValueError):
        validate_result(frame, ["A", "C"])


def test_plot_has_no_expression_direction_and_shared_filter():
    frame = result_frame(["KO", "A", "B", "C"])
    frame["adjusted p-value"] = [0, .01, .01, .8]
    frame["FC"] = [100, 1, 3, 9]
    assert knk._sig_genes(frame, knk._infer_cols(frame), .05, 2, "KO") == {"B"}
    figure = knk.build_volcano(frame, gene_col="Gene", fc_col="FC", padj_col="adjusted p-value", ko_gene="KO", fc_thr=2)
    assert "UP=" not in figure.axes[0].get_title()
    assert "not expression" in figure.axes[0].get_xlabel()
    plt.close(figure)


def test_batch_fits_one_wt_and_resets_independent_targets(monkeypatch, tmp_path):
    events, ko_inputs = [], []
    expr = pd.DataFrame(np.ones((20, 25)), index=[f"g{i}" for i in range(20)])
    class Model:
        def __init__(self, data, **kwargs):
            self.QC_dict = {"WT": data.copy()}
            self.tensor_dict = {"WT": pd.DataFrame(np.ones((20, 20)), index=data.index, columns=data.index)}
            self.manifold = pd.DataFrame([[1.]])
        def run_step(self, step, **kwargs):
            events.append(step)
            if step == "ko":
                ko_inputs.append(self.tensor_dict["WT"].copy())
                self.gene = kwargs["ko_genes"][0]
                self.tensor_dict["WT"].iloc[:, :] = 0
                if self.gene == "g1":
                    raise RuntimeError("test target failure")
            if step == "dr":
                self.d_regulation = result_frame(expr.index)
    monkeypatch.setattr(knk, "stf", SimpleNamespace(scTenifoldKnk=Model))
    monkeypatch.setattr(knk, "HAS_STF", True)
    audit = {}
    result = knk.run_knk_batch(expr, ["g0", "g1", "g2"], tmp_path, audit=audit)
    assert set(result) == {"g0", "g2"}
    assert events.count("nc") == events.count("td") == 1 and audit["wild_type_fits"] == 1
    assert [item["status"] for item in audit["targets"]] == ["success", "failed", "success"]
    for value in ko_inputs[1:]:
        pd.testing.assert_frame_equal(value, ko_inputs[0])


def test_reruns_keep_outputs_zero_hits_complete_and_read_only(counts, monkeypatch, tmp_path):
    monkeypatch.setattr(knk, "run_knk_batch", lambda expr, targets, out_dir, **kwargs: {gene: result_frame(expr.index) for gene in targets})
    module = knk.S36ScTenifoldKnk()
    first = module.run(counts, {"ko_genes": "GENE0,GENE1"}, str(tmp_path))
    second = module.run(counts, {"ko_genes": "GENE0"}, str(tmp_path))
    assert first.success and second.success and first.artifacts["n_sig_total"] == 0
    assert not first.data_changed and first.adata is counts
    assert first.artifacts["run_dir"] != second.artifacts["run_dir"]
    report = json.loads(Path(first.artifacts["provenance_json"]).read_text())
    assert all(item["status"] == "success" for item in report["target_status"])
    assert report["files"] and len(first.artifacts["figures"]) == 3


def test_all_backend_failures_are_not_success(counts, monkeypatch, tmp_path):
    monkeypatch.setattr(knk, "run_knk_batch", lambda *args, **kwargs: {})
    result = knk.S36ScTenifoldKnk().run(counts, {"ko_genes": "id0"}, str(tmp_path))
    assert not result.success and result.status == "failed" and not result.data_changed
    assert result.artifacts["target_status"][0]["status"] == "failed"


def test_sanitized_target_names_do_not_collide():
    assert knk._safe_filename("A/B") != knk._safe_filename("A_B")


def test_known_normalized_x_cannot_be_disguised_as_counts(counts):
    del counts.layers["counts"]
    counts.uns["log1p"] = {"base": None}
    with pytest.raises(ValueError, match="raw nonnegative integer counts"):
        prepare_input(counts, {}, ["id0"])


def test_knockout_is_explicitly_targeted_and_accepts_imported_counts(counts):
    module = knk.S36ScTenifoldKnk()
    assert module.opt_in and module.required_steps(counts) == []


def test_chinese_plot_font_covers_labels(monkeypatch):
    import warnings
    from matplotlib.font_manager import fontManager
    from scatelier.engine.shared import i18n
    if not any(font.name in {"Arial Unicode MS", "PingFang SC", "Heiti SC", "Noto Sans CJK SC", "Microsoft YaHei", "SimHei"} for font in fontManager.ttflist):
        pytest.skip("No installed Chinese font")
    monkeypatch.setattr(i18n, "_current_language", "zh")
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        frame = result_frame(["KO", "A"])
        figure = knk.build_volcano(frame, gene_col="Gene", fc_col="FC", padj_col="adjusted p-value", ko_gene="KO")
        figure.canvas.draw()
        plt.close(figure)
    assert not any("Glyph" in str(item.message) for item in captured)
