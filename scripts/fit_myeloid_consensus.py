"""Fit four independent endpoint models from harmonized development panels."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from scatelier.engine.shared import myeloid_consensus as model
from scatelier.engine.shared.myeloid_state import GENES, features


def fit(frame):
    if (frame[["group", "target", "study"]].isna().any().any()
            or frame["group"].astype(str).str.strip().eq("").any()
            or set(frame.study) != set(model.STUDIES)
            or not frame.target.isin(model.ENDPOINTS).all()):
        raise ValueError("Invalid study, sample group or reference label.")
    coef, sizes = [], []
    for name in model.STUDIES:
        rows = frame.loc[frame.study.eq(name)]
        x = rows.loc[:, list(GENES)].to_numpy(float)
        if not np.isfinite(x).all() or (x < 0).any():
            raise ValueError("Expected non-negative log1p CP10K.")
        use = np.count_nonzero(x, axis=1) >= model.MIN_HITS
        rows = rows.loc[use]
        y = rows.target.eq("Macrophages").astype(int)
        if y.nunique() != 2 or rows["group"].nunique() < 2:
            raise ValueError("Both classes and multiple sample groups are required.")
        counts = rows.groupby(["group", "target"]).target.transform("size")
        weights = 1 / np.sqrt(counts)
        weights *= len(rows) / 2 / weights.groupby(y).transform("sum")
        clf = LogisticRegression(C=2, max_iter=500).fit(features(x[use]), y, sample_weight=weights)
        if clf.n_iter_.max() >= clf.max_iter:
            raise ValueError("Endpoint fit did not converge.")
        coef.append(np.r_[clf.intercept_, clf.coef_[0]].round(9).tolist())
        sizes.append([int((y == i).sum()) for i in (0, 1)])
    return dict(version=model.VERSION, genes=GENES, studies=model.STUDIES, counts=sizes,
                classes=model.ENDPOINTS, coefficients=coef)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = pd.read_csv(args.panel, dtype={"group": str}).reset_index(drop=True)
    payload = json.dumps(fit(data), separators=(",", ":"), allow_nan=False)
    with args.output.open("x", encoding="ascii") as out:
        out.write(payload + "\n")
