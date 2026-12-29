"""A separate, label-preserving second opinion on human myeloid calls."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np

VERSION = "dc2-audit-v1"
GENES = tuple((
    "CD207 SLC38A1 PKIB PLD4 NDRG2 PPP1R14A LGALS2 PLAC8 JAML CST7 PARM1 CCR6 LTB CACNA2D3 "
    "CFP P2RY14 IL22RA2 CD1D TLR10 AFF3 ASB2 PAK1 CEACAM4 P2RY13 KCNK6 HLA-DQB2 SUSD3 GAPT "
    "GPNMB FCGR3A CTSL S100A8 APOE S100A9 SLC11A1 RNASE1 C5AR1 NPL MSR1 APOC1 AQP9 LHFPL2 "
    "PLTP TREM2 SPP1 NRP1 CXCL2 CXCL3 FLT3 CLEC9A LAMP3 LILRA4 C1QA C1QB C1QC HLA-DRA "
    "HLA-DPA1 HLA-DPB1 CD74 LYZ CST3 CD14 CD1C CLEC10A CD1E FCER1A CD1A CD1B"
).split())
COLUMNS = ("dc2_review", "dc2_tail", "non_dc2_tail")
STATES = ("supported", "ambiguous", "conflict", "insufficient", "candidate")


@lru_cache(maxsize=1)
def _reference():
    blob = files(__package__).joinpath("dc2_audit_v1.json").read_bytes()
    model = json.loads(blob)
    if model["version"] != VERSION or tuple(model["genes"]) != GENES:
        raise ValueError("Incorrect DC2 audit reference.")
    return model, hashlib.sha256(blob).hexdigest()


def describe(missing):
    model, digest = _reference()
    return {"version": VERSION, "sha256": digest, "missing": " ".join(sorted(set(GENES) & set(missing))),
            "positive_cells": sum(model["positive"][1]), "negative_cells": sum(model["negative"][1])}


def score_bins(values, model):
    """Match sklearn's float32 splits and quantize the final logit, not each tree."""
    x = np.asarray(values, dtype=np.float32)
    if x.ndim != 2 or x.shape[1] != len(GENES) or not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Invalid expression input for DC2 review.")

    def evaluate(node):
        if not isinstance(node, list):
            return node
        feature, threshold, left, right = node
        return np.where(x[:, feature] <= np.float64(threshold), evaluate(left), evaluate(right))

    scores = np.full(len(x), model["bias"], dtype=float)
    for tree in model["trees"]:
        scores += evaluate(tree)
    return np.rint(scores * 100).astype(int)


def tails(bins, model):
    """Inclusive empirical ranks with a +1 correction; not posterior probabilities."""
    levels, counts = model["positive"]
    cumulative = np.cumsum([0, *counts])
    positive = (1 + cumulative[np.searchsorted(levels, bins, side="right")]) / (1 + cumulative[-1])
    levels, counts = model["negative"]
    cumulative = np.cumsum([0, *counts])
    negative = 1 - cumulative[np.searchsorted(levels, bins, side="left")] / (1 + cumulative[-1])
    return positive, negative


def review(x, result, fine, missing):
    """Leave both primary labels untouched, even when the references disagree."""
    called = result.myeloid_label.eq("DC2")
    result["dc2_review"] = np.where(called, "insufficient", "")
    result["dc2_tail"] = np.nan
    result["non_dc2_tail"] = np.nan
    if not set(GENES).isdisjoint(missing):
        return
    # Limit extra leads to unresolved cells, not confident alternative lineages.
    unresolved = (result.myeloid_label.isin(["DC", "Unknown", "Mono-mac", "MNP", "DC precursor"])
                  & result.rare_rule.eq("") & result.myeloid_prediction.eq("DC2")
                  & ~fine.prediction.isin(["DC1", "Migratory DCs", "pDC"])
                  & x[["CD1C", "CD1E", "CLEC10A", "FCER1A"]].gt(0).any(axis=1)
                  & x[["HLA-DRA", "HLA-DPA1", "HLA-DPB1", "CD74"]].gt(0).sum(axis=1).ge(2)
                  & ~x[["S100A8", "S100A9", "C5AR1", "CLEC9A", "LAMP3", "LILRA4"]].gt(0).any(axis=1))
    panel = x[list(GENES)]
    eligible = (called | unresolved) & panel.gt(0).sum(axis=1).ge(5)
    if not eligible.any():
        return
    model, _ = _reference()
    positive, negative = tails(score_bins(panel.loc[eligible], model), model)
    result.loc[eligible, "dc2_tail"] = positive
    result.loc[eligible, "non_dc2_tail"] = negative
    support = result.dc2_tail.gt(.10) & result.non_dc2_tail.le(.01)
    result.loc[called & eligible, "dc2_review"] = "ambiguous"
    result.loc[called & support, "dc2_review"] = "supported"
    result.loc[called & result.dc2_tail.le(.05), "dc2_review"] = "conflict"
    result.loc[unresolved & support & result.sorted_margin.gt(.05), "dc2_review"] = "candidate"
