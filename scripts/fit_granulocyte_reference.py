"""Refit the aggregate detection model from local, de-identified development count tables."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from scatelier.engine.shared.granulocyte_reference import GENES, VERSION


def fit(frame):
    # Each source/class stratum has the same mass within a class. Within a
    # stratum, give each donor equal weight even after depth augmentation.
    counts = frame.loc[:, list(GENES)].to_numpy(float)
    if (not np.isfinite(counts).all() or (counts < 0).any() or (counts > 2**31).any()
            or (counts != np.floor(counts)).any()):
        raise ValueError("Expected finite, non-negative integer RNA counts.")
    label = frame["positive"]
    if (set(label) != {0, 1} or frame[["stratum", "donor"]].isin([""]).any().any()
            or frame[["stratum", "donor"]].isna().any().any()):
        raise ValueError("Both classes and non-empty stratum and donor IDs required.")
    donor_size = frame.groupby(["positive", "stratum", "donor"]).positive.transform("size")
    donors = frame.groupby(["positive", "stratum"]).donor.transform("nunique")
    strata = frame.groupby("positive").stratum.transform("nunique")
    weight = 5000. / (donor_size * donors * strata)
    rng = np.random.default_rng(31)
    blocks = [counts > 0]
    for fraction in (.35, .1):
        blocks.append(rng.binomial(counts.astype(np.int64), fraction) > 0)
    clf = LogisticRegression(C=.25, max_iter=1000, tol=1e-9)
    clf.fit(np.vstack(blocks), np.tile(label, len(blocks)), sample_weight=np.tile(weight, len(blocks)))
    if clf.n_iter_[0] >= clf.max_iter:
        raise RuntimeError("Reference did not converge.")
    return dict(version=VERSION, genes=GENES, intercept=round(float(clf.intercept_[0]), 7),
                coefficients=clf.coef_[0].round(7).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    table = pd.read_csv(args.counts, dtype={"donor": str, "stratum": str}, keep_default_na=False)
    with args.output.open("x", encoding="utf-8") as out:
        out.write(json.dumps(fit(table), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
