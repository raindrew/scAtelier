"""Audit frozen call support on the same cells. Never output cell IDs."""

import argparse
import json

import numpy as np
import pandas as pd

from scatelier.engine.shared.annotation_reliability import ENDPOINTS


def load(path, fields):
    data = pd.read_csv(path, usecols=["cell_id", *fields], dtype=str, keep_default_na=False)
    if data.empty or data.cell_id.str.strip().eq("").any():
        raise ValueError("Missing cell IDs.")
    return data.set_index("cell_id", verify_integrity=True)


def calibration(y, p):
    if not len(y):
        return None
    bins = np.minimum((p * 10).astype(int), 9)
    residual = y.astype(int) - p
    return dict(agreement=float(y.mean()), mean=float(p.mean()), brier=float((residual ** 2).mean()),
                ece=float(np.abs(np.bincount(bins, weights=residual)).sum() / len(y)))


def compare(evidence, reference):
    scores = ("celltypist_confidence", "label_support", "pooled_support")
    x = load(evidence, ["cell_type", "axis_before", "celltypist_label", "label_check", *scores])
    t = load(reference, ["target"])
    if (not x.index.symmetric_difference(t.index).empty
            or not t.target.isin([*ENDPOINTS, "other", "unlabeled"]).all()):
        raise ValueError("Expected one reference status for each cell.")
    for field in scores:
        x[field] = pd.to_numeric(x[field], errors="raise")
        if not x[field].dropna().between(0, 1).all():
            raise ValueError("Invalid support.")
    assessed = x.label_support.notna()
    matched = assessed & x.cell_type.eq(x.celltypist_label)
    scope = x.label_check.eq("scope")
    flagged = x.label_check.ne("") & ~scope
    if (not x.label_check.isin(["", "gate", "shift", "low", "scope"]).all() or (flagged & ~assessed).any()
            or (scope & assessed).any() or not x.cell_type[scope].isin(ENDPOINTS).all()
            or not x.cell_type[assessed].isin(ENDPOINTS).all()
            or not x.cell_type[assessed].equals(x.axis_before[assessed])
            or not x.pooled_support.notna().equals(matched) or x.celltypist_confidence[matched].isna().any()):
        raise ValueError("Inconsistent export.")
    y = t.target.reindex(x.index)
    known = y.ne("unlabeled")
    agree = y.eq(x.cell_type)
    selected = matched & known
    report = dict(total=len(x), labeled=int(known.sum()), assessed=int(assessed.sum()),
                  comparable=int(selected.sum()), flagged=int(flagged.sum()), withheld=int(scope.sum()),
                  scores={k: calibration(agree[selected], x.loc[selected, k]) for k in scores})
    for name, group in (("review", flagged), ("remaining", ~flagged)):
        cells = known & assessed & group
        report[name] = dict(n=int(cells.sum()), disagreements=int((cells & ~agree).sum()))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence")
    parser.add_argument("reference")
    args = parser.parse_args()
    print(json.dumps(compare(args.evidence, args.reference), indent=2, allow_nan=False))
