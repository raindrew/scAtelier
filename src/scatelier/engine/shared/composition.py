"""Donor-level permutation tests of relative cell-type fractions, not cell-level tests."""

from dataclasses import dataclass, field
from importlib.metadata import version
import json
from math import comb
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import bootstrap, permutation_test, false_discovery_control

from scatelier.engine.base import StepResult


@dataclass
class CompositionDesign:
    counts: pd.DataFrame
    metadata: pd.DataFrame
    excluded: pd.DataFrame
    paired: bool
    group_1: str
    group_2: str
    warnings: list[str] = field(default_factory=list)

    @property
    def proportions(self):
        return self.counts.div(self.metadata["n_cells"], axis=0)


def prepare_composition(obs, params):
    donor = params.get("replicate_col", "")
    condition = params.get("group_col", "group")
    celltype = params.get("celltype_col", "cell_type")
    g1, g2 = str(params.get("group_1", "")), str(params.get("group_2", ""))
    if not donor or donor not in obs:
        raise ValueError("Select a biological donor column; individual cells or technical libraries are not independent replicates.")
    if condition not in obs or celltype not in obs:
        raise ValueError("Select existing condition and cell-type columns.")
    if len({donor, condition, celltype}) < 3:
        raise ValueError("Donor, condition and cell-type columns must describe different metadata.")
    if not g1 or not g2 or g1 == g2:
        raise ValueError("Select two different conditions for cell-proportion comparison.")
    if params.get("covariates"):
        raise ValueError("Donor-label permutation does not adjust covariates. Leave covariates empty; paired donors are supported. Use a dedicated model for covariate-adjusted compositional analysis.")
    if not obs.index.is_unique:
        raise ValueError("Cell identifiers must be unique; duplicate observations cannot be counted twice.")
    selected = obs.loc[obs[condition].astype(str).isin([g1, g2]), [donor, condition, celltype]].copy()
    from .samples import missing_labels
    if selected.empty or selected.isna().any().any() or missing_labels(selected[donor]).any():
        raise ValueError("Selected cells require complete donor, condition and cell-type labels.")
    selected.columns = ["donor", "condition", "cell_type"]
    selected = selected.astype(str)
    if selected.apply(lambda column: column.str.strip().eq("").any()).any():
        raise ValueError("Donor, condition and cell-type labels cannot be blank.")
    counts = selected.groupby(["donor", "condition", "cell_type"], observed=True).size().unstack("cell_type", fill_value=0)
    metadata = counts.index.to_frame(index=False)
    metadata.index = [f"donor_condition_{i:04d}" for i in range(len(metadata))]
    counts.index = metadata.index
    metadata["n_cells"] = counts.sum(axis=1)
    if metadata.n_cells.max() <= 1:
        raise ValueError("Every replicate has one cell. Select biological donors rather than cell identifiers.")
    minimum = int(params.get("min_cells_per_replicate", 10))
    if minimum < 1:
        raise ValueError("Minimum cells per donor/condition must be positive.")
    keep = metadata.n_cells >= minimum
    excluded = metadata.loc[~keep].copy()
    excluded["reason"] = "below_minimum_cells"
    metadata, counts = metadata.loc[keep].copy(), counts.loc[keep].copy()
    warnings = []
    if len(excluded):
        warnings.append(f"Excluded {len(excluded)} donor/condition aggregates below {minimum} total cells.")
    coverage = metadata.groupby("donor", observed=True)["condition"].nunique()
    paired = bool(params.get("paired_design", False))
    if paired:
        incomplete = coverage[coverage != 2].index
        if len(incomplete) and not params.get("drop_incomplete_pairs", False):
            raise ValueError("Incomplete donor pairs remain. Review the design or explicitly exclude incomplete pairs.")
        if len(incomplete):
            dropped = metadata.loc[metadata.donor.isin(incomplete)].copy()
            dropped["reason"] = "incomplete_pair"
            excluded = pd.concat([excluded, dropped])
            counts = counts.loc[~metadata.donor.isin(incomplete)]
            metadata = metadata.loc[~metadata.donor.isin(incomplete)]
            warnings.append(f"Explicitly excluded {len(incomplete)} incomplete donor pairs.")
    elif (coverage == 2).any():
        raise ValueError("The same donor occurs in both conditions. Enable paired design rather than counting repeated donors as independent.")
    n = metadata.condition.value_counts()
    if any(n.get(group, 0) < 2 for group in (g1, g2)):
        raise ValueError("At least two independent donors per condition, or two complete donor pairs, are required.")
    if n.min() < 3:
        warnings.append("Fewer than three donors per condition; uncertainty is high.")
    if len(selected) < len(obs):
        warnings.append(f"Excluded {len(obs) - len(selected)} cells outside the two selected conditions.")
    return CompositionDesign(counts, metadata, excluded, paired, g1, g2, warnings)


def _mean_difference(left, right, axis=0):
    return np.mean(left, axis=axis) - np.mean(right, axis=axis)


def compare_composition(design, n_resamples=9999, seed=0):
    if not 99 <= n_resamples <= 100000:
        raise ValueError("Permutation resamples must be between 99 and 100000.")
    proportions = design.proportions
    left_meta = design.metadata.loc[design.metadata.condition == design.group_1].sort_values("donor")
    right_meta = design.metadata.loc[design.metadata.condition == design.group_2].sort_values("donor")
    if design.paired and left_meta.donor.tolist() != right_meta.donor.tolist():
        raise ValueError("Paired donor order does not match.")
    left, right = proportions.loc[left_meta.index].to_numpy(), proportions.loc[right_meta.index].to_numpy()
    permutation_kind = "samples" if design.paired else "independent"
    tested = (design.counts.sum(axis=0) > 0).to_numpy()
    pvalues = np.full(len(tested), np.nan)
    ci_low, ci_high = np.full(len(tested), np.nan), np.full(len(tested), np.nan)
    result = permutation_test((left[:, tested], right[:, tested]), _mean_difference,
        permutation_type=permutation_kind, vectorized=True, n_resamples=n_resamples, batch=64,
        alternative="two-sided", axis=0, random_state=np.random.default_rng(seed))
    pvalues[tested] = result.pvalue
    interval = bootstrap((left[:, tested], right[:, tested]), _mean_difference,
        paired=design.paired, vectorized=True, n_resamples=2000, batch=64, method="percentile",
        axis=0, confidence_level=.95, random_state=np.random.default_rng(seed + 1)).confidence_interval
    ci_low[tested], ci_high[tested] = interval.low * 100, interval.high * 100
    adjusted = np.full(len(tested), np.nan)
    adjusted[tested] = false_discovery_control(pvalues[tested], method="bh")
    partitions = 2 ** len(left) if design.paired else comb(len(left) + len(right), len(left))
    table = pd.DataFrame({"cell_type": proportions.columns, "mean_fraction_group1": left.mean(axis=0),
        "mean_fraction_group2": right.mean(axis=0), "difference_percentage_points": (left.mean(axis=0) - right.mean(axis=0)) * 100,
        "ci95_low_percentage_points": ci_low, "ci95_high_percentage_points": ci_high,
        "pvalues": pvalues, "pvalues_adj": adjusted, "donors_group1": len(left), "donors_group2": len(right),
        "tested": tested})
    audit = {"test": "scipy_donor_level_two_sided_permutation", "permutation_type": permutation_kind,
        "scipy_version": version("scipy"),
        "n_resamples_requested": n_resamples, "possible_label_assignments": partitions,
        "exact": partitions <= n_resamples, "seed": seed,
        "confidence_interval": "2000 donor-bootstrap resamples; percentile 95%; paired resampling when paired",
        "effect_direction": "group1 minus group2; percentage points", "fdr": "Benjamini-Hochberg across present cell types",
        "denominator": "All cells within each retained biological donor/condition, including literal Unknown labels "
                       "when present; technical captures pooled"}
    return table, audit


def run_composition(adata, params, output_dir, progress=None):
    try:
        design = prepare_composition(adata.obs, params)
        if progress:
            progress.step_progress(20, "Comparing donor-level cell-type proportions...")
        table, audit = compare_composition(design, int(params.get("permutation_resamples", 9999)), int(params.get("random_seed", 0)))
        alpha = float(params.get("padj_cutoff", .05))
        if not np.isfinite(alpha) or not 0 < alpha <= 1:
            raise ValueError("Adjusted p-value cutoff must be in (0, 1].")
    except (ValueError, KeyError, TypeError) as exc:
        return StepResult.fail([str(exc)])
    directory = Path(output_dir) / "13-composition"
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, frame in (("cell_type_comparison", table), ("donor_cell_counts", design.counts),
                        ("donor_proportions", design.proportions), ("donor_metadata", design.metadata),
                        ("excluded_donor_conditions", design.excluded)):
        path = directory / f"{name}.csv"
        frame.to_csv(path, index=name != "cell_type_comparison")
        paths.append(str(path))
    audit.update(group_1=design.group_1, group_2=design.group_2,
        replicate_column=params.get("replicate_col"), condition_column=params.get("group_col", "group"),
        celltype_column=params.get("celltype_col", "cell_type"), paired=design.paired,
        min_cells_per_replicate=int(params.get("min_cells_per_replicate", 10)), warnings=design.warnings)
    (directory / "design.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    figures = _composition_figures(design, table, directory, alpha)
    warnings = design.warnings + ["Relative fractions are compositional: an increase can reflect a decrease in another population, not absolute cell expansion. This is donor-label permutation, not Milo/scCODA/propeller."]
    if audit["possible_label_assignments"] < 100:
        warnings.append(f"Only {audit['possible_label_assignments']} distinct label assignments are possible; small donor numbers severely limit p-value resolution.")
    return StepResult.ok(adata=adata, data_changed=False,
        metrics={"analysis_kind": "cell_proportions", "tested_cell_types": int(table.tested.sum()),
                 "significant_cell_types": int((table.pvalues_adj < alpha).sum()), "donor_conditions": len(design.metadata),
                 "included_cells": int(design.metadata.n_cells.sum()), "excluded_donor_conditions": len(design.excluded)},
        artifacts={"figures": figures, "tables": paths, "design": str(directory / "design.json")},
        messages=[f"Cell-type proportions: {design.group_1} minus {design.group_2}; donors, not cells, are the replicates. All cell types use the same donor-level denominator."], warnings=warnings)


def _composition_figures(design, table, directory, alpha):
    selected = table.loc[table.tested].assign(_effect=lambda frame: frame.difference_percentage_points.abs()).nlargest(20, "_effect").sort_values("difference_percentage_points")
    figure, axis = plt.subplots(figsize=(9, max(3.5, .34 * len(selected) + 1.8)))
    y = np.arange(len(selected))
    axis.hlines(y, selected.ci95_low_percentage_points, selected.ci95_high_percentage_points, color="#8e8e93", linewidth=1.5)
    axis.scatter(selected.difference_percentage_points, y, c=np.where(selected.pvalues_adj < alpha, "#007aff", "#636366"), s=26, zorder=3)
    axis.axvline(0, color="#d1d1d6", linewidth=1)
    axis.set_yticks(y, selected.cell_type)
    axis.set_xlabel(f"{design.group_1} minus {design.group_2} (percentage points; donor bootstrap 95% CI)")
    axis.set_title("Donor-level cell-type proportion comparison")
    figure.tight_layout()
    first = directory / "proportion_differences.pdf"
    figure.savefig(first)
    plt.close(figure)
    proportions = design.proportions.iloc[:50]
    top = proportions.mean().nlargest(12).index
    shown = proportions[top].copy()
    if len(top) < proportions.shape[1]:
        other = "Other cell types"
        while other in shown:
            other += " (pooled)"
        shown[other] = proportions.drop(columns=top).sum(axis=1)
    figure, axis = plt.subplots(figsize=(11, max(3.5, .32 * len(shown) + 1.5)))
    shown.plot.barh(stacked=True, ax=axis, width=.8, color=plt.colormaps["tab20"](np.linspace(0, 1, len(shown.columns))))
    labels = design.metadata.loc[shown.index]
    axis.set_yticklabels([f"{row.donor} | {row.condition}" for row in labels.itertuples()])
    axis.set_ylabel("")
    axis.set_xlabel("Fraction of all cells in donor/condition")
    axis.set_xlim(0, 1)
    axis.legend(loc="upper left", bbox_to_anchor=(1, 1), frameon=False, fontsize=8)
    axis.set_title("Donor-level composition (up to 50 aggregates shown)")
    figure.tight_layout()
    second = directory / "donor_composition.pdf"
    figure.savefig(second)
    plt.close(figure)
    return [str(first), str(second)]
