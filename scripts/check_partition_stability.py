"""Compare per-cell annotation calls across runs on one fixed set of cells."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import pandas as pd

from scatelier.engine.shared.samples import cell_table_header


def compare(paths, *, neighborhood=False):
    """Only report aggregate counts. Never intersect away missing cells."""
    if len(paths) < 2 or len(set(Path(p).resolve() for p in paths)) != len(paths):
        raise ValueError("Supply separate partition_review.csv files from two or more runs.")
    calls = []
    start = "before_local" if neighborhood else "before"
    for path in paths:
        cell_table_header(path)
        df = pd.read_csv(path, usecols=["cell_id", start, "after"], dtype=str, keep_default_na=False)
        if df.empty or not df.cell_id.is_unique or any(df[k].str.strip().eq("").any() for k in df):
            raise ValueError("Expected distinct cell IDs and nonblank labels.")
        df = df.set_index("cell_id")
        if calls and len(calls[0].index.symmetric_difference(df.index)):
            raise ValueError("Cell sets differ. Evaluate retention separately before comparing partitions.")
        calls.append(df)
    report = {"cells": len(calls[0]), "runs": len(calls)}
    for key in (start, "after"):
        labels = pd.concat([df[key] for df in calls], axis=1, ignore_index=True)
        missing = labels.eq("Unknown")
        # A third abstention must not hide two incompatible assigned labels.
        different = pd.Series(False, index=labels.index)
        conflicts = different.copy()
        for a, b in combinations(labels.columns, 2):
            split = labels[a].ne(labels[b])
            different |= split
            conflicts |= split & ~missing[a] & ~missing[b]
        report[key] = dict(variable_cells=int(different.sum()), conflicting_cells=int(conflicts.sum()),
                           ever_unknown=int(missing.any(axis=1).sum()), unknown_calls=int(missing.sum().sum()))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--neighborhood", action="store_true",
                        help="Compare the five-partition result with the final neighborhood review.")
    parser.add_argument("tables", type=Path, nargs="+", help="One partition_review.csv per seed")
    args = parser.parse_args()
    print(json.dumps(compare(args.tables, neighborhood=args.neighborhood), indent=2))
