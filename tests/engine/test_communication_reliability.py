"""Expression provenance, global FDR, exact sampling and honest backend statuses."""

import copy
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules import s17_cellchat as module
from scatelier.engine.shared.communication import prepare_communication, permutation_prepared, liana_prepared


@pytest.fixture
def data():
    rng = np.random.default_rng(9)
    counts = rng.poisson(1, (80, 6)).astype(float)
    counts[:40, 0] += 12
    counts[40:, 1] += 10
    counts[:40, 2] += 8
    counts[40:, 3] += 7
    data = anndata.AnnData(X=rng.normal(size=(80, 6)),
        obs=pd.DataFrame({"label": ["A/B"] * 40 + ["A_B"] * 40, "donor": ["p1", "p2"] * 40}, index=[f"cell{i:03d}" for i in range(80)]),
        var=pd.DataFrame({"gene_symbol": ["CXCL12", "CXCR4", "CCL2", "CCR2", "ACTB", "OTHER"]}, index=[f"id{i}" for i in range(6)]),
        layers={"counts": sparse.csr_matrix(counts), "lognorm": sparse.csr_matrix(np.log1p(counts))})
    data.uns["sentinel"] = {"unchanged": True}
    return data


def run(data, output, **params):
    return module.S31CellChat().run(data, {"celltype_col": "label", "run_liana": False,
        "n_permutations": 50, "top_n_pairs": 10, **params}, str(output))


def report(result):
    assert result.success, result.errors
    return json.loads(Path(result.artifacts["provenance_json"]).read_text())


def test_sampled_cells_are_stratified_audited_and_invariant_to_input_row_order(data):
    args = dict(celltype_col="label", minimum=10, maximum=12, block_col="donor", seed=5)
    a, cells, mapping, preparation = prepare_communication(data, **args)
    b, _, _, _ = prepare_communication(data[::-1].copy(), **args)
    assert a.obs_names.equals(b.obs_names) and cells.selected.sum() == 24
    np.testing.assert_allclose(a.X.toarray(), b.X.toarray())
    assert a.obs.groupby(["cell_type", "block"]).size().eq(6).all()
    assert preparation["symbol_column"] == "gene_symbol" and set(mapping.feature_id) == set(data.var_names)
    assert "sampled_out" in cells.reason.values
    assert a.raw is None and not a.layers


def test_counts_normalize_once_before_excluding_ambiguous_symbols(data):
    data.layers.pop("lognorm")
    data.var.loc["id5", "gene_symbol"] = "ACTB"
    work, _, mapping, info = prepare_communication(data, "label")
    assert info["normalized_from_counts"] and info["n_excluded_features"] == 2
    indices = data.obs_names.get_indexer(work.obs_names)
    original = data.layers["counts"][indices].toarray()
    expected = np.log1p(original * (10000 / original.sum(axis=1))[:, None])[:, :4]
    np.testing.assert_allclose(work.X.toarray(), expected, rtol=1e-6)
    assert mapping.loc[mapping.symbol.eq("ACTB"), "included"].eq(False).all()


def test_empty_symbol_column_does_not_hide_a_valid_symbol_column(data):
    data.var["gene_symbols"] = ""
    work, _, _, info = prepare_communication(data, "label")
    assert "CXCL12" in work.var_names and info["symbol_column"] == "gene_symbol"


def test_missing_unknown_and_small_groups_have_explicit_exclusion_reasons(data):
    data.obs.loc[data.obs_names[:2], "label"] = None
    data.obs.loc[data.obs_names[2:4], "label"] = "Unknown"
    data.obs.loc[data.obs_names[4:6], "label"] = "Rare"
    _, cells, _, _ = prepare_communication(data, "label")
    assert (cells.reason == "missing_or_unreviewed_label").sum() == 4
    assert (cells.reason == "below_minimum_group").sum() == 2


@pytest.mark.parametrize("kind", ["column", "negative", "nonfinite", "one_group", "confounded", "trim_collision"])
def test_invalid_inputs_fail_before_claiming_computation(data, tmp_path, kind):
    params = {}
    if kind == "column":
        params["celltype_col"] = "missing"
    elif kind == "negative":
        data.layers.clear()
    elif kind == "nonfinite":
        data.layers["lognorm"].data[0] = np.inf
    elif kind == "one_group":
        data.obs["label"] = "same"
    elif kind == "confounded":
        data.obs["donor"] = data.obs.label
        params["block_col"] = "donor"
    else:
        data.obs.loc[data.obs_names[0], "label"] = " A/B "
    result = run(data, tmp_path, **params)
    assert not result.success


@pytest.mark.parametrize("blocked", [False, True])
def test_full_permutation_and_global_bh_match_independent_reference(data, blocked):
    work, _, _, _ = prepare_communication(data, "label", block_col="donor" if blocked else "")
    pairs = [("CXCL12", "CXCR4"), ("CCL2", "CCR2")]
    actual, _, expression, options = permutation_prepared(work, pairs, 37, 19, .05, .1, blocked)
    labels = work.obs.cell_type.to_numpy()
    groups = sorted(set(labels))
    blocks = [np.flatnonzero(work.obs.block.to_numpy() == block) for block in sorted(work.obs.block.unique())] if blocked else [np.arange(len(labels))]
    rng = np.random.default_rng(19)
    exceed = {(s, t, lig, rec): 0 for s in groups for t in groups if s != t for lig, rec in pairs}
    observed = {key: expression.loc[labels == key[0], key[2]].mean() * expression.loc[labels == key[1], key[3]].mean() for key in exceed}
    for _ in range(37):
        shuffled = labels.copy()
        for indices in blocks:
            shuffled[indices] = rng.permutation(labels[indices])
        for key in exceed:
            score = expression.loc[shuffled == key[0], key[2]].mean() * expression.loc[shuffled == key[1], key[3]].mean()
            exceed[key] += score >= observed[key]
    keys = list(exceed)
    pvalues = np.asarray([(exceed[key] + 1) / 38 for key in keys])
    adjusted = multipletests(pvalues, method="fdr_bh")[1]
    result = actual.set_index(["source", "target", "ligand", "receptor"])
    np.testing.assert_allclose(result.loc[keys].p_value, pvalues)
    np.testing.assert_allclose(result.loc[keys].p_adj, adjusted)
    assert options["n_hypotheses"] == 4 and result.p_value.min() >= 1 / 38


def test_zero_scores_stay_in_the_test_family_and_a_computed_null_is_success(data, tmp_path):
    matrix = data.layers["lognorm"].toarray()
    matrix[:, :4] = 0
    matrix[:, 4] = 1
    data.layers["lognorm"] = sparse.csr_matrix(matrix)
    result = run(data, tmp_path)
    details = report(result)
    backend = details["backends"][0]
    assert backend["status"] == "success" and backend["rows"] == 4 and backend["passing_fdr"] == 0
    table = pd.read_csv(Path(result.artifacts["provenance_json"]).parent / "lr_permutation_results.csv")
    assert table.p_value.eq(1).all() and table.p_adj.eq(1).all()
    assert not result.artifacts["figures"]


def test_no_gene_coverage_and_all_backend_failures_are_not_a_computed_null(data, tmp_path):
    data.var["gene_symbol"] = [f"unmatched{i}" for i in range(6)]
    result = run(data, tmp_path)
    assert not result.success
    assert Path(result.artifacts["failure_report_json"]).is_file()
    assert "not evidence" in result.errors[0]


def test_liana_uses_isolated_state_and_collision_free_labels(data, monkeypatch):
    work, _, _, _ = prepare_communication(data, "label")
    before = work.obs.copy()
    calls = []
    def aggregate(working, **settings):
        calls.append(settings)
        working.layers["temporary"] = working.X.copy()
        groups = working.obs.encoded_group.cat.categories
        return pd.DataFrame({"source": [groups[0]], "target": [groups[1]], "ligand_complex": ["L_COMPLEX"],
            "receptor_complex": ["R_COMPLEX"], "magnitude_rank": [.1], "specificity_rank": [.2]})
    monkeypatch.setitem(sys.modules, "liana", SimpleNamespace(mt=SimpleNamespace(rank_aggregate=aggregate)))
    result, settings = liana_prepared(work, pd.DataFrame({"ligand": ["L"], "receptor": ["R"]}), 12, 71, 9, .2)
    assert result.source.tolist() == ["A/B"] and result.target.tolist() == ["A_B"]
    assert settings["n_perms"] == 71 and settings["seed"] == 9 and settings["min_cells"] == 12
    assert calls[0]["expr_prop"] == .2 and calls[0]["use_raw"] is False and calls[0]["inplace"] is False
    assert "temporary" not in work.layers
    pd.testing.assert_frame_equal(work.obs, before)


def test_optional_failure_is_explicit_and_never_claimed_as_liana(data, tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "liana", SimpleNamespace(rs=SimpleNamespace(select_resource=lambda _: pd.DataFrame({"ligand": ["L"], "receptor": ["R"]}))))
    def failure(*args, **kwargs):
        raise RuntimeError("Simulated LIANA failure")
    monkeypatch.setattr(module, "liana_prepared", failure)
    result = run(data, tmp_path, run_liana=True)
    details = report(result)
    assert not result.artifacts["liana_done"] and result.metrics["failed_backends"] == 1
    assert details["backends"][1]["status"] == "failed"
    assert any("Simulated LIANA" in warning for warning in result.warnings)


def test_r_process_exit_without_output_is_not_success(data, tmp_path, monkeypatch):
    from scatelier.engine.rbridge.manager import RManager
    monkeypatch.setattr(RManager, "available", property(lambda self: True))
    monkeypatch.setattr(RManager, "run", lambda *args, **kwargs: None)
    result = run(data, tmp_path, use_cellchat_r=True)
    details = report(result)
    assert not result.artifacts["cellchat_done"]
    assert details["backends"][-1]["status"] == "failed"
    folder = Path(result.artifacts["provenance_json"]).parent
    assert not (folder / "expr_for_cellchat.csv").exists()


def test_plot_failure_does_not_invent_a_duplicate_failed_backend(data, tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise OSError("Simulated preview failure")
    monkeypatch.setattr(module.S31CellChat, "_pages", fail)
    result = run(data, tmp_path)
    details = report(result)
    assert len(details["backends"]) == 1 and details["backends"][0]["status"] == "success"
    assert result.metrics["failed_backends"] == 0
    assert any("preview failed" in warning for warning in result.warnings)


def test_r_convenience_api_passes_the_real_positional_contract(monkeypatch):
    from scatelier.engine.rbridge.manager import RManager
    captured = []
    monkeypatch.setattr(RManager, "run", lambda self, name, args: captured.append((name, args)))
    RManager().run_cellchat("expr", "meta", "out", 77, 8, 12)
    assert captured == [("cellchat_v2", ["expr", "meta", "out", "8", "12", "77"])]


def test_exact_focus_and_unique_attempts_preserve_the_full_family(data, tmp_path):
    first = run(data, tmp_path)
    first_path = Path(first.artifacts["provenance_json"])
    original = first_path.read_bytes()
    result = run(data, tmp_path, focus_celltype="A/B")
    details = report(result)
    assert details["backends"][0]["rows"] == 4
    assert (Path(result.artifacts["provenance_json"]).parent / "lr_focus.csv").is_file()
    assert first_path.read_bytes() == original
    assert not run(data, tmp_path, focus_celltype="A.*").success


def test_analysis_is_read_only_and_reopens_without_a_new_matrix_checkpoint(data, tmp_path):
    before_obs, before_uns = data.obs.copy(), copy.deepcopy(data.uns)
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=data)
    context.commit_result("s01_load", StepResult.ok(adata=data))
    checkpoints = dict(context.checkpoint_paths)
    result = run(data, Path(context.output_dir))
    assert result.success and result.adata is data and not result.data_changed
    pd.testing.assert_frame_equal(data.obs.astype(str), before_obs.astype(str))
    assert data.uns == before_uns
    context.commit_result("s17_cellchat", result)
    assert context.checkpoint_paths == checkpoints
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s17_cellchat")


def test_dense_conversion_is_limited_to_the_lr_panel(data, monkeypatch):
    work, _, _, _ = prepare_communication(data, "label")
    original = sparse.csr_matrix.toarray
    def checked(matrix, *args, **kwargs):
        assert matrix.shape[1] <= 2
        return original(matrix, *args, **kwargs)
    monkeypatch.setattr(sparse.csr_matrix, "toarray", checked)
    result, _, _, _ = permutation_prepared(work, [("CXCL12", "CXCR4")], 5)
    assert len(result) == 2


def test_backed_input_is_rejected_without_reading_expression(tmp_path):
    class Backed:
        isbacked = True
        @property
        def X(self):
            raise AssertionError("No implicit expression load")
    assert not run(Backed(), tmp_path).success
