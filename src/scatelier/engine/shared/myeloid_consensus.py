"""Adjudicate mono/macrophage conflicts and supported abstentions with separate RNA fits."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
from scipy.special import expit

from . import annotation_reliability as support, immune_transfer, myeloid_state as axis

VERSION = "endpoint-consensus-v1"
SHA256 = "ade87dc8462023a45a8009304f7864f24923129553993e36c2c780aaa3db9443"
STUDIES = ("bal", "esca", "lu", "rcc")
ENDPOINTS = support.ENDPOINTS
MIN_HITS = 15
MIN_MEAN = .65
MIN_SINGLE = .40
MIN_AXIS = .60
MIN_VOTES = 3
MIN_BROAD = .10
REVISIONS = ("revised", "consensus", "recovered")
COLUMNS = ("endpoint_mean", "endpoint_min")


@lru_cache(maxsize=1)
def coefficients():
    raw = files(__package__).joinpath("endpoint_consensus_v1.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Endpoint reference checksum mismatch.")
    data = json.loads(raw)
    coef = np.asarray(data["coefficients"], dtype=float)
    if (data["version"] != VERSION or tuple(data["genes"]) != axis.GENES
            or tuple(data["studies"]) != STUDIES or tuple(data["classes"]) != ENDPOINTS
            or coef.shape != (len(STUDIES), len(axis.GENES) + 1) or not np.isfinite(coef).all()):
        raise ValueError("Invalid endpoint reference.")
    coef.setflags(write=False)
    return coef


def describe():
    coefficients()
    return dict(version=VERSION, sha256=SHA256, studies=" ".join(STUDIES),
                min_hits=MIN_HITS, min_mean=MIN_MEAN, min_single=MIN_SINGLE,
                recovery_support=MIN_AXIS, recovery_votes=MIN_VOTES, min_broad=MIN_BROAD)


def _recovery(x, rows, broad):
    """Retain explicit refusals and check lineage panels before recovering a call."""
    use = (rows.cell_type.eq("Unknown") & rows.axis_before.eq("Unknown") & rows.axis_review.eq("")
           & broad.prediction.isin(ENDPOINTS) & rows.transfer_reason.eq("retained")
           & rows.rare_rule.eq("") & ~rows.structural_signal)
    if not use.any():
        return None
    use &= broad.confidence.between(MIN_BROAD, .5, inclusive="left")
    if not use.any():
        return None
    candidates = x.loc[use]
    panels = immune_transfer.PANELS
    keep = candidates[panels["myeloid"]].gt(0).sum(axis=1) >= 2
    for key in ("stromal", "vascular", "epithelial", "b", "tcr"):
        keep &= candidates[panels[key]].gt(0).sum(axis=1) < 3
    panel = candidates.loc[keep, list(axis.GENES)]
    panel = panel.loc[panel.gt(0).sum(axis=1) >= MIN_HITS]
    if panel.empty:
        return None
    values = panel.to_numpy(float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Invalid expression in endpoint recovery.")
    pos, prob, votes, program = axis.estimate(values)
    expected = np.where(broad.prediction.loc[panel.index].eq("Monocytes"), 2, 1)
    ok = (prob.argmax(axis=1) == expected) & (votes >= MIN_VOTES) & (prob.max(axis=1) >= MIN_AXIS)
    if not ok.any():
        return None
    return panel.index[ok], pos[ok], prob.max(axis=1)[ok], votes[ok], program[ok]


def review(x, rows, fine, broad, coverage):
    """Use only RNA, never query reference labels, tissue or other query cells."""
    if not x.index.is_unique or not all(x.index.equals(v.index) for v in (rows, fine, broad)):
        raise ValueError("Misaligned endpoint evidence.")
    if not x.columns.is_unique or not set(axis.GENES).issubset(x.columns):
        raise ValueError("Invalid endpoint feature panel.")
    rows["endpoint_mean"] = np.nan
    rows["endpoint_min"] = np.nan
    if not axis.MIN_COVERAGE <= coverage <= 1:
        return
    eligible = (rows.axis_review.eq("disagreed") & rows.axis_before.isin(ENDPOINTS)
                & rows.axis_before.eq(rows.cell_type) & rows.transfer_reason.eq("retained")
                & rows.axis_prediction.isin(ENDPOINTS) & rows.axis_prediction.ne(rows.cell_type)
                & rows.label_support.notna() & rows.rare_rule.eq("") & ~rows.structural_signal)
    recovery = _recovery(x, rows, broad)
    if recovery is not None:
        eligible.loc[recovery[0]] = True
    if not eligible.any():
        return
    panel = x.loc[eligible, list(axis.GENES)]
    panel = panel.loc[panel.gt(0).sum(axis=1) >= MIN_HITS]
    if panel.empty:
        return
    ids = panel.index
    labels = rows.loc[ids, "axis_prediction"].copy()
    if recovery is not None:
        labels.loc[recovery[0]] = broad.prediction.loc[recovery[0]]
    mono = labels.eq("Monocytes")
    atlas = rows.loc[ids, "transfer_prediction"]
    subtype = fine.loc[ids, "prediction"]
    corroborated = (atlas.isin(immune_transfer.MONO) | subtype.isin(immune_transfer.MONO)).where(
        mono, atlas.str.contains(r"\b(?:Mph|macrophages?)\b", case=False, na=False)
        | subtype.str.contains(r"\b(?:macrophages?|Kupffer)\b", case=False, na=False))
    coef = coefficients()
    logits = axis.features(panel.to_numpy(float)) @ coef[:, 1:].T + coef[:, 0]
    score = expit(np.where(mono.to_numpy()[:, None], -logits, logits))
    mean, weakest = score.mean(axis=1), score.min(axis=1)
    change = corroborated.to_numpy(bool) & (mean >= MIN_MEAN) & (weakest >= MIN_SINGLE)
    # Do not expose a partial proposal as an axis result on a retained Unknown.
    report = change | rows.loc[ids, "axis_review"].eq("disagreed").to_numpy()
    rows.loc[ids[report], "endpoint_mean"] = mean[report]
    rows.loc[ids[report], "endpoint_min"] = weakest[report]
    revised = ids[change]
    if len(revised):
        rows.loc[revised, "cell_type"] = labels.loc[revised]
        rows.loc[revised, "axis_review"] = "consensus"
        if recovery is not None:
            proposed, pos, strength, votes, program = recovery
            ok = proposed.isin(revised)
            chosen = proposed[ok]
            rows.loc[chosen, "axis_review"] = "recovered"
            rows.loc[chosen, "axis_prediction"] = labels.loc[chosen]
            rows.loc[chosen, "axis_position"] = pos[ok]
            rows.loc[chosen, "axis_support"] = strength[ok]
            rows.loc[chosen, "axis_votes"] = votes[ok]
            rows.loc[chosen, "axis_program"] = program[ok]
        # These columns estimated agreement with the previous call only.
        rows.loc[revised, ["label_support", "pooled_support", "gate_contrast", "cohort_spread"]] = np.nan
        rows.loc[revised, "label_check"] = ""
