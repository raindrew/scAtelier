"""Audit one frozen S10 export against independent labels, without writing IDs."""

import argparse
import json

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from scatelier.engine.shared import embedding_atlas
from scatelier.engine.shared.myeloid_consensus import MIN_MEAN, MIN_SINGLE
from scatelier.engine.shared.myeloid_state import AMBIGUOUS

ENDPOINTS = ("Monocytes", "Macrophages")


def load(path, columns):
    data = pd.read_csv(path, dtype=str, keep_default_na=False, usecols=["cell_id", *columns])
    if data.empty or data.cell_id.str.strip().eq("").any():
        raise ValueError("Missing cell IDs.")
    return data.set_index("cell_id", verify_integrity=True)


def compare(evidence, reference):
    rows = load(evidence, ["axis_before", "axis_position", "axis_review", "cell_type"])
    truth = load(reference, ["target"])
    if not truth.index.symmetric_difference(rows.index).empty:
        raise ValueError("Expected exactly matching cell IDs.")
    y = truth.target.reindex(rows.index)
    if not y.isin([*ENDPOINTS, "other", "unlabeled"]).all() or not y.isin(ENDPOINTS).any():
        raise ValueError("Expected reference endpoints, other or unlabeled.")
    before, final = rows.axis_before, rows.cell_type
    after = final
    embedding = {}
    if set(pd.read_csv(evidence, nrows=0).columns).intersection(embedding_atlas.COLUMNS):
        atlas = load(evidence, embedding_atlas.COLUMNS)
        after = atlas.deep_before
        switch = atlas.deep_review.eq("switch")
        extra = atlas.deep_review.eq("provisional")
        update = switch | extra
        match = atlas.deep_fit.eq("matched")
        if (not atlas.deep_fit.isin(embedding_atlas.STATES).all()
                or not match.equals(atlas.deep_review.isin(["agree", "conflict", "switch", "provisional"]))
                or not atlas.deep_review[~match].eq("").all()
                or not atlas.deep_review.eq("agree").equals(match & after.eq(atlas.deep_label))
                or not before[update].equals(after[update]) or not rows.axis_review[extra].eq("").all()
                or atlas.deep_label[match].str.strip().eq("").any()
                or not update.equals(after.ne(final)) or not after[switch].isin(ENDPOINTS).all()
                or not after[extra].eq("Unknown").all() or not final[update].isin(ENDPOINTS).all()
                or not atlas.deep_label[update].equals(final[update])):
            raise ValueError("Invalid embedding transition.")
        sim, gap, other, hits, fraction = (pd.to_numeric(atlas[k][match]) for k in
                                            ("deep_similarity", "deep_gap", "deep_other", "deep_genes", "deep_fraction"))
        if (not sim.between(embedding_atlas.MIN_SIMILARITY, 1).all()
                or not gap.between(embedding_atlas.MIN_GAP, 2).all()
                or not other.between(embedding_atlas.MIN_OTHER, sim).all()
                or not (other > sim - gap).all()
                or not hits.between(embedding_atlas.MIN_DETECTED, embedding_atlas.scimilarity.WIDTH).all()
                or not (hits % 1 == 0).all()
                or not fraction.between(embedding_atlas.MIN_FRACTION, 1.000001).all()):
            raise ValueError("Invalid embedding evidence.")
        embedding = dict(atlas_switches=int(switch.sum()), atlas_provisional=int(extra.sum()),
                         atlas_gained=int((update & final.eq(y)).sum()), atlas_lost=int((update & after.eq(y)).sum()))
    changed = before.ne(after)
    consensus = rows.axis_review.eq("consensus")
    recovered = rows.axis_review.eq("recovered")
    refinement = rows.axis_review.eq("revised")
    if (before.str.strip().eq("").any() or after.str.strip().eq("").any()
            or not changed.equals(refinement | consensus | recovered) or not before[consensus].isin(ENDPOINTS).all()
            or not before[recovered].eq("Unknown").all()
            or not before[refinement].isin(AMBIGUOUS).all() or not after[changed].isin(ENDPOINTS).all()):
        raise ValueError("Unexpected label transition.")
    adjudicated = consensus | recovered
    if adjudicated.any():
        details = load(evidence, ["endpoint_mean", "endpoint_min", "axis_prediction"]).loc[adjudicated]
        mean = pd.to_numeric(details.endpoint_mean)
        weakest = pd.to_numeric(details.endpoint_min)
        if (not details.axis_prediction.equals(after[adjudicated]) or not mean.between(MIN_MEAN, 1).all()
                or not weakest.between(MIN_SINGLE, mean).all()):
            raise ValueError("Invalid endpoint change evidence.")
    pos = pd.to_numeric(rows.axis_position, errors="raise")
    scored = rows.axis_review.isin(["supported", "revised", "uncertain", "disagreed", "consensus", "recovered"])
    if (not scored.equals(pos.notna()) or not pos[scored].between(0, 1).all()
            or not rows.axis_review[~scored].isin(["", "insufficient", "dc_conflict"]).all()):
        raise ValueError("Invalid or missing position.")
    eligible = y.isin(ENDPOINTS) & scored
    auc = None
    if y[eligible].nunique() == 2:
        auc = float(roc_auc_score(y[eligible].eq("Macrophages"), pos[eligible]))
    report = {**embedding, "cells": len(y), "revised": int(changed.sum()), "scored": int(scored.sum()),
              "consensus": int(consensus.sum()),
              "recovered": int(recovered.sum()),
              "recovered_matches": int((recovered & after.eq(y)).sum()),
              "recovered_mismatches": int((recovered & y.ne("unlabeled") & after.ne(y)).sum()),
              "corrected": int((consensus & after.eq(y)).sum()),
              "lost": int((consensus & before.eq(y)).sum()),
              "disagreed": int(rows.axis_review.eq("disagreed").sum()),
              "auc_cells": int(eligible.sum()), "conditional_auc": auc, "classes": {}}
    for label in ENDPOINTS:
        positive = y.eq(label)
        other = ~positive & y.ne("unlabeled")
        report["classes"][label] = {
            "reference": int(positive.sum()), "scored": int((positive & scored).sum()),
            "before": int((positive & before.eq(label)).sum()),
            "after": int((positive & final.eq(label)).sum()),
            "other_before": int((other & before.eq(label)).sum()),
            "other_after": int((other & final.eq(label)).sum()),
        }
    return report


def calibration(logits, targets, groups, temperature):
    """Group-balanced multiclass Brier and ten-bin top-label ECE, not final accuracy."""
    from scipy.special import softmax

    p = softmax(logits / temperature, axis=1)
    scores = p.max(axis=1)
    correct = p.argmax(axis=1) == targets
    bins = np.minimum((scores * 10).astype(int), 9)
    weights = 1 / groups.groupby(groups).transform("size").to_numpy()
    errors = np.bincount(bins, weights=weights * (scores - correct), minlength=10)
    brier = np.sum((p - np.eye(p.shape[1])[targets]) ** 2, axis=1)
    return {"ece": float(np.abs(errors).sum() / weights.sum()),
            "brier": float(np.average(brier, weights=weights))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence")
    parser.add_argument("reference")
    args = parser.parse_args()
    print(json.dumps(compare(args.evidence, args.reference), indent=2, allow_nan=False))
