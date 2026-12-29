"""Evaluate DC2 review by exact cell ID. Never count a review lead as a prediction."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from validate_rare_immune import _metrics


def read(path, required):
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    if frame.empty or not {"cell_id", *required}.issubset(frame.columns):
        raise ValueError("Missing columns or empty input.")
    if frame[["cell_id", *required]].apply(lambda col: col.str.strip().eq("").any()).any():
        raise ValueError("Blank cell ID or label.")
    return frame.set_index("cell_id", verify_integrity=True)


def aligned(frame, index):
    if len(frame.index.symmetric_difference(index)):
        raise ValueError("Cell IDs differ. Do not drop uncertain calls or filtered cells.")
    return frame.loc[index]


def digest(frame):
    # Include IDs in the digest, never in the aggregate report.
    data = frame.sort_index().to_csv(lineterminator="\n")
    return hashlib.sha256(data.encode("utf-8")).hexdigest()


def mapping_check(calls, before, truth):
    from scatelier.engine.shared.state_mapping import COLUMNS, FOLDS, TARGET

    labels = ["cell_type", "myeloid_label"]
    old = aligned(read(before, labels), calls.index)
    if not {*COLUMNS, "rare_rule"}.issubset(calls.columns) or not old.myeloid_label.equals(calls.pre_state_label):
        raise ValueError("Incomplete mapping evidence or wrong prior labels.")
    changed = calls.state_applied.eq("True")
    if (not calls.state_applied.isin(["True", "False"]).all()
            or not changed.equals(calls.state_review.eq("revised"))
            or not changed.equals(calls.rare_rule.eq("state:DC2"))
            or not changed.equals(calls.myeloid_label.ne(old.myeloid_label))
            or not calls.loc[~changed, labels].equals(old.loc[~changed, labels])
            or not calls.loc[changed, "myeloid_label"].eq("DC2").all()):
        raise ValueError("Unexpected change outside state mapping.")
    fields = ["state_support", "state_margin", "state_stability"]
    present = calls[fields].ne("")
    scored = present.all(axis=1)
    values = calls.loc[scored, fields].astype(float)
    if (not scored.equals(present.any(axis=1)) or not np.isfinite(values).all().all()
            or not values.state_support.between(0, 1).all()
            or not values.state_stability.isin(np.arange(FOLDS + 1) / FOLDS).all()):
        raise ValueError("Invalid mapping scores.")
    states = ["uncertain", "discordant", "insufficient", "supported", "revised"]
    if (not calls.state_review.isin(["", *states]).all()
            or not calls.state_review.ne("").equals(calls.myeloid_label.eq("DC2"))):
        raise ValueError("Invalid state review classification.")
    strong = values.state_stability.ge(.875) & values.state_margin.ge(1) & values.state_support.ge(.75)
    valid = strong.reindex(calls.index, fill_value=False) & calls.state_match.isin(TARGET)
    if (calls.state_review.isin(["supported", "revised"]) & ~valid).any():
        raise ValueError("Unsupported state agreement.")
    return {"mapping_sha256": digest(calls[list(COLUMNS)]),
            "before": _metrics(truth, old.loc[truth.index, "myeloid_label"].eq("DC2")),
            "reviews": {key: {"cells": int(mask.sum()), "reference_dc2": int((mask & truth).sum())}
                        for key in states if (mask := calls.loc[truth.index, "state_review"].eq(key)).any()}}


def audit(evidence, reference, baseline=None, *, before_mapping=None):
    labels = ["cell_type", "myeloid_label"]
    calls = read(evidence, labels)
    ref = aligned(read(reference, ["target"]), calls.index)
    if not ref.target.isin(["DC2", "Other", "unlabeled"]).all() or ref.target.eq("unlabeled").all():
        raise ValueError("Expected DC2, Other or unlabeled, with at least one labeled cell.")
    if baseline is not None:
        old = aligned(read(baseline, labels), calls.index)
        if not calls[labels].equals(old[labels]):
            raise ValueError("Primary calls changed.")
    ranks = ["dc2_tail", "non_dc2_tail"]
    if not {"dc2_review", *ranks}.issubset(calls.columns):
        raise ValueError("Missing DC2 review evidence.")
    state = calls.dc2_review
    classified = state.isin(["supported", "ambiguous", "conflict", "insufficient"])
    if (not classified.equals(calls.myeloid_label.eq("DC2"))
            or not calls.loc[classified, "cell_type"].eq("DC").all()
            or (~classified & ~state.isin(["", "candidate"])).any()):
        raise ValueError("Inconsistent review state or DC2 label.")
    present = calls[ranks].ne("")
    if not present.all(axis=1).equals(present.any(axis=1)):
        raise ValueError("Incomplete tail pair.")
    measured = present.all(axis=1)
    values = calls.loc[measured, ranks].astype(float)
    if ((~np.isfinite(values)) | (values <= 0) | (values > 1)).any().any():
        raise ValueError("Invalid tail rank.")
    if ((state.eq("insufficient") & measured) | (~measured & ~state.isin(["", "insufficient"]))).any():
        raise ValueError("Review and available ranks differ.")
    supported = (values.dc2_tail > .10) & (values.non_dc2_tail <= .01)
    conflict = values.dc2_tail <= .05
    reviewed = state.loc[values.index]
    if ((reviewed.eq("candidate") & ~supported)
            | (reviewed.eq("supported") != (supported & classified.loc[values.index]))
            | (reviewed.eq("conflict") != (conflict & classified.loc[values.index]))).any():
        raise ValueError("Ranks and decisions disagree.")
    labeled = ref.target.ne("unlabeled")
    report = {"cells": len(calls), "labeled": int(labeled.sum()),
              "labels_sha256": digest(calls[labels]), "review_sha256": digest(calls[["dc2_review"]]),
              "ranks_sha256": digest(values.round(10))}
    truth = ref.loc[labeled, "target"].eq("DC2")
    report["all_calls"] = _metrics(truth, classified[labeled])
    if before_mapping is not None:
        report["state_mapping"] = mapping_check(calls, before_mapping, truth)
    report["supported_only"] = _metrics(truth, state[labeled].eq("supported"))
    report["strata"] = {
        k: {"cells": len(group), "reference_dc2": int(truth.loc[group.index].sum())}
        for k, group in state[labeled].groupby(state[labeled]) if k
    }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--before-mapping", type=Path, help="Evidence from the same run without blood mapping.")
    args = parser.parse_args()
    print(json.dumps(audit(args.evidence, args.reference, args.baseline, before_mapping=args.before_mapping),
                     allow_nan=False, indent=2))
