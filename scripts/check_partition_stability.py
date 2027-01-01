"""Compare per-cell annotation calls on a fixed set, optionally paired with a second filter."""

import argparse
import json
from pathlib import Path

import pandas as pd

from scatelier.engine.shared.refilter_guard import metrics
from scatelier.engine.shared.samples import cell_table_header


def _read(paths, start):
    if len(paths) < 2 or len(set(Path(p).resolve() for p in paths)) != len(paths):
        raise ValueError("Supply separate partition_review.csv files from two or more runs.")
    calls = []
    for path in paths:
        cell_table_header(path)
        df = pd.read_csv(path, usecols=["cell_id", start, "after"], dtype=str, keep_default_na=False)
        if df.empty or not df.cell_id.is_unique or any(df[k].str.strip().eq("").any() for k in df):
            raise ValueError("Expected distinct cell IDs and nonblank labels.")
        df = df.set_index("cell_id")
        if calls and len(calls[0].index.symmetric_difference(df.index)):
            raise ValueError("Cell sets differ. Evaluate retention separately before comparing partitions.")
        calls.append(df)
    return {key: pd.concat([df[key] for df in calls], axis=1, ignore_index=True) for key in (start, "after")}


def _summary(frames):
    report = {"cells": len(frames["after"]), "runs": frames["after"].shape[1]}
    for key, labels in frames.items():
        counts = metrics(labels)
        report[key] = dict(variable_cells=counts["variable"], conflicting_cells=counts["conflicts"],
                           ever_unknown=counts["ever_unknown"], unknown_calls=counts["unknown"])
    if "before_cell" in frames:
        before, after = frames["before_cell"], frames["after"]

        def introduced(a, b):
            return int((a.nunique(axis=1).le(1) & b.nunique(axis=1).gt(1)).sum())

        report["newly_variable"] = introduced(before, after)
        report["newly_conflicting"] = introduced(before.where(before.ne("Unknown")), after.where(after.ne("Unknown")))
        report["assigned_to_unknown"] = int((before.ne("Unknown") & after.eq("Unknown")).sum().sum())
    return report


def compare(paths, *, neighborhood=False, graph=False, cell=False, filtered=None):
    """Keep the complete denominators even when comparing shared IDs across filters."""
    if sum((graph, neighborhood, cell)) > 1:
        raise ValueError("Choose one review stage.")
    start = "before_cell" if cell else "before_graph" if graph else "before_local" if neighborhood else "before"
    original = _read(paths, start)
    if filtered is None:
        return _summary(original)
    if len(filtered) != len(paths) or {Path(p).resolve() for p in paths} & {Path(p).resolve() for p in filtered}:
        raise ValueError("Supply distinct runs in the same order and number for each filter.")
    revised = _read(filtered, start)
    a, b = original["after"].index, revised["after"].index
    common = a.intersection(b)
    if common.empty:
        raise ValueError("No shared cells across filters.")
    return dict(original=_summary(original), filtered=_summary(revised),
                added=len(b)-len(common), removed=len(a)-len(common),
                shared_original=_summary({k: v.loc[common] for k, v in original.items()}),
                shared_filtered=_summary({k: v.loc[common] for k, v in revised.items()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument("--neighborhood", action="store_true",
                        help="Compare the five-partition result with all subsequent reviews.")
    stages.add_argument("--graph", action="store_true",
                        help="Compare the neighborhood result with all subsequent reviews.")
    stages.add_argument("--cell", action="store_true",
                        help="Compare the graph-only result with the final cell-first decision.")
    parser.add_argument("tables", type=Path, nargs="+", help="One partition_review.csv per seed")
    parser.add_argument("--filtered", type=Path, nargs="+",
                        help="Second filter on the same input, same graph settings and order")
    args = parser.parse_args()
    print(json.dumps(compare(args.tables, neighborhood=args.neighborhood, graph=args.graph,
                             cell=args.cell, filtered=args.filtered), indent=2))
