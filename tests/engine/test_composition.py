"""Fractions use independent donors, paired permutations and audited denominators."""

from itertools import combinations, product
import json

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.shared.composition import prepare_composition, compare_composition
from scatelier.engine.modules.s13_deg import S12DEG
from scatelier.engine.registry import get_module, load_builtin_modules


def observations(paired=False):
    rows = []
    proportions = {"A": [80, 60, 70], "B": [20, 40, 30]}
    for group, fractions in proportions.items():
        for i, positive in enumerate(fractions):
            donor = f"d{i}" if paired else f"{group}{i}"
            rows.extend({"donor": donor, "condition": group, "cell_type": "T" if cell < positive else "B",
                         "capture": "capture1" if cell < 50 else "capture2"} for cell in range(100))
    return pd.DataFrame(rows, index=[f"cell{i}" for i in range(len(rows))])


def parameters(paired=False):
    return {"replicate_col": "donor", "group_col": "condition", "celltype_col": "cell_type",
            "group_1": "A", "group_2": "B", "paired_design": paired, "test_method": "cell_proportions"}


def test_unknown_category_is_not_missing_or_filtered_by_expression_settings():
    obs = observations(paired=True)
    params = {**parameters(paired=True), "celltype_1": "T", "comparison_mode": "same_celltype"}
    obs.loc["cell0", "cell_type"] = "Unknown"
    design = prepare_composition(obs, params)
    assert design.metadata.n_cells.eq(100).all()
    assert design.proportions.Unknown.max() == pytest.approx(.01)
    for invalid in (" ", None):
        obs.loc["cell0", "cell_type"] = invalid
        with pytest.raises(ValueError, match="blank|complete"):
            prepare_composition(obs, params)


def test_pools_captures_and_keeps_zero_celltype_counts():
    obs = observations()
    obs.loc[(obs.donor == "A0"), "cell_type"] = "T"
    design = prepare_composition(obs, parameters())
    assert len(design.counts) == 6
    assert design.metadata.n_cells.eq(100).all()
    identifier = design.metadata.index[design.metadata.donor == "A0"][0]
    assert design.counts.loc[identifier, "B"] == 0
    np.testing.assert_allclose(design.proportions.sum(axis=1), 1)


@pytest.mark.parametrize("paired", [False, True])
def test_exact_permutation_pvalues_match_independent_enumeration(paired):
    design = prepare_composition(observations(paired), parameters(paired))
    result, audit = compare_composition(design, n_resamples=99)
    left = np.array([.8, .6, .7])
    right = np.array([.2, .4, .3])
    statistic = left.mean() - right.mean()
    if paired:
        null = np.array([np.mean((left - right) * signs) for signs in product([-1, 1], repeat=3)])
    else:
        joined = np.r_[left, right]
        null = np.array([joined[list(indices)].mean() - np.delete(joined, indices).mean()
                         for indices in combinations(range(6), 3)])
    expected = min(1, 2 * min(np.mean(null >= statistic - 1e-12), np.mean(null <= statistic + 1e-12)))
    row = result.set_index("cell_type").loc["T"]
    assert np.isclose(row.difference_percentage_points, 40)
    assert np.isclose(row.pvalues, expected)
    assert audit["exact"] and audit["permutation_type"] == ("samples" if paired else "independent")
    assert row.ci95_low_percentage_points <= 40 <= row.ci95_high_percentage_points


def test_more_cells_do_not_create_more_biological_replicates_or_significance():
    obs = observations(True)
    repeated = pd.concat([obs] * 10, ignore_index=True)
    repeated.index = repeated.index.astype(str)
    original, _ = compare_composition(prepare_composition(obs, parameters(True)), 99, seed=4)
    expanded, _ = compare_composition(prepare_composition(repeated, parameters(True)), 99, seed=4)
    np.testing.assert_allclose(original.select_dtypes("number"), expanded.select_dtypes("number"))


def test_repeated_donors_require_pairing_and_incomplete_pairs_are_explicit():
    obs = observations(True)
    with pytest.raises(ValueError, match="same donor"):
        prepare_composition(obs, parameters(False))
    obs = obs.loc[~((obs.donor == "d0") & (obs.condition == "A"))]
    with pytest.raises(ValueError, match="Incomplete"):
        prepare_composition(obs, parameters(True))
    design = prepare_composition(obs, {**parameters(True), "drop_incomplete_pairs": True})
    assert len(design.metadata) == 4
    assert "incomplete_pair" in design.excluded.reason.values


def test_covariates_missing_labels_and_cell_identifiers_are_rejected():
    obs = observations()
    with pytest.raises(ValueError, match="covariates"):
        prepare_composition(obs, {**parameters(), "covariates": "age"})
    missing = obs.copy()
    missing.iloc[0, missing.columns.get_loc("donor")] = None
    with pytest.raises(ValueError, match="complete"):
        prepare_composition(missing, parameters())
    cells = obs.assign(donor=obs.index)
    with pytest.raises(ValueError, match="one cell"):
        prepare_composition(cells, parameters())


def test_runs_without_accessing_expression_and_blocks_stale_gsea(tmp_path):
    class MetadataOnly:
        obs = observations(True)

        @property
        def X(self):
            raise AssertionError("Composition must not read expression")
    data = MetadataOnly()
    result = S12DEG().run(data, {**parameters(True), "permutation_resamples": 99}, str(tmp_path))
    assert result.success and not result.data_changed and result.adata is data
    assert result.metrics["donor_conditions"] == 6
    audit = json.loads((tmp_path / "13-composition/design.json").read_text())
    assert audit["possible_label_assignments"] == 8
    assert "including literal Unknown" in audit["denominator"]
    assert len(result.artifacts["figures"]) == 2
    stale = tmp_path / "13-deg"
    stale.mkdir()
    (stale / "deg_old.csv").write_text("gene,logfoldchanges,pvals_adj\nold,8,0.001\n")
    load_builtin_modules()
    gsea = get_module("s14_gsea").run(None, {}, str(tmp_path))
    assert not gsea.success and "cell-proportion" in gsea.errors[0]


def test_zero_after_aggregate_exclusion_is_not_fabricated_as_a_tested_type():
    obs = observations()
    extra = pd.DataFrame({"donor": ["small"], "condition": ["A"], "cell_type": ["Rare"]}, index=["rare"])
    design = prepare_composition(pd.concat([obs, extra]), parameters())
    table, _ = compare_composition(design, 99)
    row = table.set_index("cell_type").loc["Rare"]
    assert not row.tested and pd.isna(row.pvalues_adj)


def test_readonly_result_and_state_survive_reopen_without_new_matrix(tmp_path, mini_adata):
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.base import StepResult
    data = mini_adata[:1].copy()
    context = AnalysisContext(project_dir=str(tmp_path), adata=data)
    context.commit_result("s01_load", StepResult.ok(adata=data))
    checkpoint = context.checkpoint_path("s01_load")
    result = S12DEG().run(type("Metadata", (), {"obs": observations(True)})(),
        {**parameters(True), "permutation_resamples": 99}, str(tmp_path / "outputs"))
    result.adata = data
    context.commit_result("s13_deg", result, parameters(True))
    restored = AnalysisContext.load_project_file(str(tmp_path))
    assert checkpoint.exists() and len(list((tmp_path / "checkpoints").glob("*.h5ad"))) == 1
    assert restored.params["s13_deg"]["test_method"] == "cell_proportions"
