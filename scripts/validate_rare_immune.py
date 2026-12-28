"""Paired audit of one S10 evidence CSV against independent per-cell reference labels."""

import argparse
import json

import pandas as pd


TARGETS = {"DC": ("DC", "pDC"), "Mast": ("Mast cells",), "Plasma": ("Plasma cells",)}


def _metrics(truth, calls):
    tp = int((truth & calls).sum())
    positives = int(truth.sum())
    predicted = int(calls.sum())
    return {
        "tp": tp, "fp": predicted - tp, "fn": positives - tp,
        "precision": tp / predicted if predicted else None,
        "recall": tp / positives if positives else None,
        "f1": 2 * tp / (predicted + positives) if predicted + positives else None,
    }


def audit(evidence, reference):
    def load(path, required):
        data = pd.read_csv(path, dtype=str, keep_default_na=False)
        if not {"cell_id", *required}.issubset(data):
            raise ValueError("Missing required evidence or reference columns.")
        if data[["cell_id", *required]].apply(lambda s: s.str.strip().eq("").any()).any():
            raise ValueError("Empty ID or label. Use unlabeled for missing reference labels.")
        return data.set_index("cell_id", verify_integrity=True)

    calls = load(evidence, ["celltypist_label", "cell_type"])
    ref = load(reference, ["target"])
    if calls.empty or len(ref.index.symmetric_difference(calls.index)):
        raise ValueError("Expected identical, nonempty sets of cell IDs.")
    ref = ref.loc[calls.index]
    if not ref.target.isin([*TARGETS, "Other", "unlabeled"]).all():
        raise ValueError("Reference target must be DC, Mast, Plasma, Other or unlabeled.")
    known = ref.target.ne("unlabeled")
    if not known.any():
        raise ValueError("No labeled cells.")
    ref, calls = ref[known], calls[known]
    report = {"cells": len(known), "labeled": len(calls), "tasks": {}}
    for task, labels in TARGETS.items():
        truth = ref.target.eq(task)
        if not truth.any():
            continue
        result = {}
        for name, column in (("original", "celltypist_label"), ("review", "cell_type")):
            prediction = calls[column].isin(labels)
            result[name] = _metrics(truth, prediction)
            if "donor" in ref:
                if ref.donor.str.strip().eq("").any():
                    raise ValueError("Missing donor ID.")
                by_donor = [_metrics(truth.loc[idx], prediction.loc[idx])["f1"]
                            for idx in ref.groupby("donor").groups.values() if truth.loc[idx].any()]
                result[name].update(donors_with_positives=len(by_donor),
                                    macro_f1=sum(by_donor) / len(by_donor))
        report["tasks"][task] = result
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence")
    parser.add_argument("reference")
    args = parser.parse_args()
    print(json.dumps(audit(args.evidence, args.reference), indent=2, allow_nan=False))
