"""Fit paired sorted RNA contrast and tissue-balanced label agreement models."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from scatelier.engine.shared import annotation_reliability as review, myeloid_state as axis


def paired_contrast(rows):
    if (rows.pair.isna().any() or rows.pair.astype(str).str.strip().eq("").any()
            or set(rows.gate) != {"positive", "negative"} or rows.duplicated(["pair", "gate"]).any()
            or len(rows) != 18 or rows.pair.nunique() != 9 or not rows.groupby("pair").size().eq(2).all()):
        raise ValueError("Expected nine matched positive/negative samples.")
    values = rows.set_index(["pair", "gate"])[list(review.GENES)].astype(float)
    if (not np.isfinite(values).all().all() or (values < 0).any().any()
            or (values > np.log1p(10000)).any().any() or values.sum(axis=1).eq(0).any()):
        raise ValueError("Invalid paired log1p CP10K profiles.")
    pos = values.xs("positive", level="gate").sort_index()
    neg = values.xs("negative", level="gate").reindex(pos.index)
    return (axis.features(pos.to_numpy()) - axis.features(neg.to_numpy())).mean(axis=0)


def fit(data, pairs):
    if (data.empty or not data.index.is_unique or data.index.hasnans or data["sample"].isna().any()
            or data["sample"].astype(str).str.strip().eq("").any()
            or set(data.cohort) != set(review.COHORTS)
            or data.groupby("sample").cohort.nunique().max() != 1
            or not data.axis_before.isin(review.ENDPOINTS).all() or not data.cell_type.equals(data.axis_before)
            or not data.axis_prediction.isin(review.ENDPOINTS).all()
            or not data.target.isin([*review.ENDPOINTS, "DC", "pDC", "Mast cells"]).all()
            or not data.axis_votes.isin(range(len(axis.COHORTS) + 1)).all()
            or not all(data[name].between(0, 1).all() for name in
                       ("celltypist_confidence", "celltypist_subtype_score", "axis_position"))):
        raise ValueError("Invalid study groups or cell evidence.")
    x = review.design(data.cell_type, data.axis_position, data.axis_prediction, data.axis_votes,
                      data.celltypist_label, data.celltypist_confidence, data.celltypist_subtype_prediction,
                      data.celltypist_subtype_score)
    target = data.cell_type.eq(data.target)
    coeff = []
    for omit in (None, *review.COHORTS):
        keep = data.cohort.ne(omit)
        rows = data.loc[keep]
        weights = 1 / (rows.groupby(["cohort", "sample"])["sample"].transform("size")
                       * rows.groupby("cohort")["sample"].transform("nunique"))
        model = LogisticRegression(C=.05, max_iter=1500, tol=1e-8)
        model.fit(x[keep], target[keep], sample_weight=weights / weights.mean())
        coeff.append(np.r_[model.intercept_, model.coef_.ravel()].round(8).tolist())
    return dict(version=review.VERSION, axis=axis.SHA256, genes=review.GENES,
                gate=paired_contrast(pairs).round(8).tolist(), coefficients=coeff,
                omissions=review.COHORTS, cells=len(data), groups=data["sample"].nunique())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("comparison", type=Path)
    cli.add_argument("pairs", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    cells = pd.read_csv(args.comparison, index_col="cell_id", dtype={"cell_id": str, "sample": str})
    model = fit(cells, pd.read_csv(args.pairs, dtype={"pair": str}))
    with args.output.open("x", encoding="utf-8") as f:
        f.write(json.dumps(model, sort_keys=True) + "\n")
