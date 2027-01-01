"""Leave one donor out when estimating agreement by support. Never update cell calls."""

import argparse
import json
from pathlib import Path

import pandas as pd

from scatelier.engine.shared.label_agreement import comparable, score_labels, support_agreement
from scatelier.engine.shared.samples import cell_table_header, missing_labels


def _brier(observed, estimate):
    """Mean squared error against individual binary matches within a stratum."""
    return observed * (1 - estimate)**2 + (1 - observed) * estimate**2


def evaluate(reference, calls):
    """One prespecified run per cell, with harmonized held-out labels and donor IDs."""
    for data, fields in ((reference, ("label", "donor")), (calls, ("after", "graph_confidence"))):
        if (data.empty or not data.columns.is_unique or not set(fields).issubset(data)
                or data.index.hasnans or not data.index.is_unique
                or (data.index.astype(str).str.strip() == "").any()
                or any(data[k].isna().any() or data[k].astype(str).str.strip().eq("").any() for k in fields)):
            raise ValueError("Use nonblank fields and unique cell IDs. Mark unavailable labels Excluded.")
    scored = score_labels(reference.label, calls.after)
    levels = support_agreement(scored, calls.graph_confidence)
    if (~comparable(calls.after) & calls.graph_confidence.ne("low")).any():
        raise ValueError("An unassigned cell cannot have moderate or high support.")
    donors = reference.donor.astype("string").str.strip()
    if missing_labels(donors[scored.eligible]).any() or donors[scored.eligible].str.casefold().eq("excluded").any():
        raise ValueError("Missing donor on a comparable cell.")
    valid = scored.loc[scored.eligible].assign(donor=donors, level=calls.graph_confidence)
    if valid.donor.nunique() < 3:
        raise ValueError("At least three donors with comparable labels are required.")

    # The fitting unit is a donor, not a capture. Insufficient levels are
    # excluded from BOTH Brier scores, not filled with the overall match rate.
    rates = valid.groupby(["donor", "level"], observed=True).matched.agg(["size", "mean"])
    pooled = valid.groupby("donor", observed=True).matched.mean()
    # Each row already combines all captures from this donor at one level.
    by_level = rates["mean"].groupby(level="level", observed=True)
    other = by_level.transform("size") - 1
    fitted = (by_level.transform("sum") - rates["mean"]) / other.where(other >= 2)
    held = rates.loc[fitted.notna()]
    estimate = fitted.loc[held.index]
    constant = ((pooled.sum() - pooled) / (len(pooled) - 1)).reindex(held.index, level="donor")
    observed = held["mean"]
    weights = held["size"] / held["size"].groupby(level="donor").transform("sum")

    def donor_mean(values):
        return float((values * weights).groupby(level="donor").sum().mean()) if len(held) else None

    return dict(cells=len(scored), comparable=len(valid), donors=len(pooled), levels=levels,
                evaluated_cells=int(held["size"].sum()), evaluated_donors=held.index.get_level_values("donor").nunique(),
                mean_absolute_gap=donor_mean((estimate - observed).abs()),
                brier_by_support=donor_mean(_brier(observed, estimate)),
                brier_constant=donor_mean(_brier(observed, constant)))


def read(path):
    if cell_table_header(path) != "cell_id":
        raise ValueError("First column must be cell_id.")
    return pd.read_csv(path, keep_default_na=False, dtype=str).set_index("cell_id")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="CSV: cell_id,label,donor for all retained cells")
    parser.add_argument("calls", type=Path, help="One partition_review.csv or a pool of distinct cells")
    args = parser.parse_args()
    print(json.dumps(evaluate(read(args.reference), read(args.calls)), indent=2, allow_nan=False))
