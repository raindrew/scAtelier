"""Offline, one-capture comparisons against paired protein or receptor evidence."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from scatelier.engine.shared.samples import cell_table_header


def table(path):
    cell_table_header(path)
    df = pd.read_csv(path, keep_default_na=False, dtype=str)
    df = df.set_index(df.columns[0])
    if not df.index.is_unique or (df.index.str.strip() == "").any():
        raise ValueError("Expected distinct nonblank cell IDs.")
    return df


def protein(adt, hashes, scale):
    """Exploratory GSE284727 gates. Keep all 192 ADTs for within-cell centering."""
    if adt.shape[1] != 192 or scale not in (.9, 1., 1.1):
        raise ValueError("Expected the complete 192-antibody panel and a predefined scale.")
    raw = adt.to_numpy(dtype=float)
    if not np.isfinite(raw).all() or (raw < 0).any() or (raw % 1).any():
        raise ValueError("Expected finite nonnegative ADT counts.")
    if not hashes.isin(["Singlet", "Doublet", "Negative"]).all():
        raise ValueError("Unexpected hash classification.")
    z = np.log2(adt.astype(float) + 1)
    z = z - z.median()
    z = z.sub(z.median(axis=1), axis=0)
    low, high = 1.5 * scale, 2.5 * scale

    def pair(a, b):
        panel = z[[a, b]]
        return panel.min(axis=1).ge(low) & panel.max(axis=1).ge(high)

    groups = pd.DataFrame({
        "T": pair("CD3", "CD5"),
        "NK": (pair("CD56", "CD335") | pair("CD56", "CD94")) & z.CD3.lt(low) & z.CD5.lt(low),
        "mono": pair("CD14", "CD64") & z.CD206.lt(low) & z.CD169.lt(low),
        "mac": pair("CD206", "CD163") | pair("CD206", "CD169"),
    })
    valid = hashes.reindex(z.index).eq("Singlet") & groups.sum(axis=1).eq(1)
    labels = groups.idxmax(axis=1).where(valid, "")
    return labels.mask(labels.eq("T") & z.CD8.ge(low), "CD8")


def receptors(paths, index):
    flags = ["is_cell", "high_confidence", "full_length", "productive"]
    parts = []
    for path in paths:
        cell_table_header(path)
        df = pd.read_csv(path, usecols=["barcode", "chain", *flags], keep_default_na=False, dtype=str)
        if df.barcode.str.strip().eq("").any():
            raise ValueError("Blank receptor barcode.")
        valid = df[flags].apply(lambda x: x.str.lower())
        if not valid.isin(["true", "false", "none", ""]).all().all():
            raise ValueError("Unknown receptor validity flag.")
        parts.append(df.loc[valid.eq("true").all(axis=1), ["barcode", "chain"]])
    chains = pd.concat(parts).groupby("barcode").chain.agg(set)
    if len(chains.index.intersection(index)) == 0:
        raise ValueError("No eligible receptor records matched input cells. Check prefixes.")

    def label(hits):
        if {"TRA", "TRB"} <= hits and not hits.intersection({"IGH", "IGK", "IGL"}):
            return "T"
        if ("IGH" in hits and hits.intersection({"IGK", "IGL"})
                and not hits.intersection({"TRA", "TRB", "TRG", "TRD"})):
            return "B"
        return ""

    return chains.map(label).reindex(index, fill_value=""), len(chains.index.difference(index))


def evaluate(reference, qc, calls, retained):
    if not reference.index.equals(qc.index) or len(calls.index.difference(qc.index)):
        raise ValueError("Reference and QC must cover all inputs and contain all calls.")
    if (len(retained.index.symmetric_difference(qc.index)) or not retained.isin(["True", "False"]).all()
            or len(retained.index[retained.eq("True")].symmetric_difference(calls.index))):
        raise ValueError("Filter decisions must cover all inputs and calls must match retained cells.")
    if not qc.qc_pass.isin(["True", "False"]).all() or calls.final.str.strip().eq("").any():
        raise ValueError("Expected explicit QC decisions and nonblank predictions.")
    actual = calls.final.replace({"T Cells": "T", "NK Cells": "NK", "Monocytes": "mono",
                                  "Macrophages": "mac", "Plasma Cells": "B", "B Cells": "B"})
    rows = []
    for label, group in reference[reference.ne("")].groupby(reference):
        kept = actual.loc[actual.index.intersection(group.index)]
        rows.append(dict(label=label, inputs=len(group), qc_pass=qc.qc_pass.loc[group.index].eq("True").sum(),
                         retained=len(kept), matches=kept.eq("T" if label == "CD8" else label).sum(),
                         unknown=kept.eq("Unknown").sum()))
    if not rows:
        raise ValueError("No reference labels were eligible.")
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qc", required=True, type=Path, help="qc_cell_metrics.csv")
    parser.add_argument("--decisions", required=True, type=Path, help="cell_filter_decisions.csv")
    parser.add_argument("--calls", required=True, type=Path, help="lineage_review.csv")
    kind = parser.add_mutually_exclusive_group(required=True)
    kind.add_argument("--protein", nargs=2, type=Path, metavar=("ADT", "HASH"))
    kind.add_argument("--receptors", nargs=2, type=Path, metavar=("T", "B"))
    args = parser.parse_args()
    qc, calls = table(args.qc), table(args.calls)
    retained = table(args.decisions).retained
    print(f"Inputs: {len(qc)}, retained: {len(calls)}")
    if args.protein:
        adt, hashes = map(table, args.protein)
        if len(adt.index.symmetric_difference(qc.index)) or len(hashes.index.difference(qc.index)):
            raise ValueError("Expected all RNA IDs in ADT and no extra hash IDs.")
        print("Missing hashes:", len(qc) - len(hashes))
        for scale in (.9, 1., 1.1):
            labels = protein(adt, hashes["HTO_classification.global"], scale)
            result = evaluate(labels.reindex(qc.index), qc, calls, retained)
            print(result.assign(scale=scale).to_string(index=False))
    else:
        labels, outside = receptors(args.receptors, qc.index)
        print("Eligible receptor IDs outside RNA:", outside)
        print(evaluate(labels, qc, calls, retained).to_string(index=False))


if __name__ == "__main__":
    main()
