"""Compare S10 atlas evidence with fixed independent labels, without exporting IDs."""

import argparse
import json

import pandas as pd

from scatelier.engine.shared.immune_transfer import NK, REJECT


def _load(path, columns):
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = ["cell_id", *columns]
    if frame.empty or not set(required).issubset(frame.columns):
        raise ValueError("Missing rows or required columns.")
    if any(frame[key].str.strip().eq("").any() for key in required):
        raise ValueError("Empty values. Use unlabeled for unscored cells.")
    return frame.set_index("cell_id", verify_integrity=True)


def compare(evidence, reference):
    data = _load(evidence, ["transfer_before", "transfer_reason", "cell_type", "celltypist_label",
                            "celltypist_subtype_score", "celltypist_subtype_prediction"])
    ref = _load(reference, ["target"])
    if not data.index.symmetric_difference(ref.index).empty:
        raise ValueError("Expected the same cell IDs in both tables.")
    truth = ref.target.reindex(data.index)
    labeled = truth.ne("unlabeled")
    if not labeled.any():
        raise ValueError("No labeled cells.")
    # Credit already available subtypes on BOTH sides, not only after review.
    score = pd.to_numeric(data.celltypist_subtype_score, errors="raise")
    if not score.between(0, 1).all():
        raise ValueError("Expected finite subtype scores in [0, 1].")
    before = data.transfer_before
    fine = data.celltypist_subtype_prediction.where(score.ge(.5) & before.eq(data.celltypist_label))

    def resolve(labels):
        calls = labels.mask(labels.eq("ILC") & fine.isin(NK), "NK cells")
        return calls.mask(labels.eq("DC") & fine.isin(["DC1", "DC2"]), fine)

    original, revised = resolve(before), resolve(data.cell_type)
    rejected = data.transfer_reason.isin(REJECT)
    if not (rejected == (before.ne("Unknown") & revised.eq("Unknown"))).all():
        raise ValueError("Rejection count is inconsistent with the per-cell decisions.")
    report = {"cells": len(data), "labeled": int(labeled.sum()), "withheld": int(rejected.sum()),
              "unknown_before": int(original.eq("Unknown").sum()), "unknown_after": int(revised.eq("Unknown").sum()),
              "classes": {}}
    for label in sorted(truth[labeled].unique()):
        positive = truth.eq(label)
        initial, final = original.eq(label), revised.eq(label)
        report["classes"][label] = {
            "n": int(positive.sum()), "before": int((positive & initial).sum()),
            "after": int((positive & final).sum()), "gained": int((positive & ~initial & final).sum()),
            "lost": int((positive & initial & ~final).sum()),
            "other_labeled_before": int((labeled & ~positive & initial).sum()),
            "other_labeled_after": int((labeled & ~positive & final).sum()),
            "withheld": int((positive & rejected).sum()),
        }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence")
    parser.add_argument("reference")
    args = parser.parse_args()
    print(json.dumps(compare(args.evidence, args.reference), indent=2, allow_nan=False))
