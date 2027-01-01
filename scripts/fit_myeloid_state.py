"""Fit local, aggregate myeloid atlas coefficients. See docs/MYELOID_STATE.md."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import log_softmax
from sklearn.linear_model import LogisticRegression

from scatelier.engine.shared.myeloid_state import CLASSES, COHORTS, GENES, MIN_HITS, STATES, VERSION, features, logits

INFLAMMATORY = ("Mφ-C5-VCAN", "Mφ-C1-THBS1", "hM08_Macro-NLRP3", "MMP9+ Inflammatory macrophage")


def split(frame):
    """Reserve every fourth donor or sample group, never individual cells."""
    if (set(frame.cohort) != set(COHORTS) or not frame.index.is_unique or frame.index.hasnans
            or frame.donor.isna().any() or frame.donor.astype(str).str.strip().eq("").any()
            or frame.groupby("donor").cohort.nunique().max() != 1
            or not frame.target.isin(CLASSES).all()):
        raise ValueError("Expected distinct donors across cohorts, unique cells and known targets.")
    held = set()
    for _, rows in frame.groupby("cohort"):
        donors = sorted(rows.donor.unique())
        if len(donors) < 5:
            raise ValueError("Insufficient donors.")
        held.update(donors[::4])
    return frame.donor.isin(held)


def weights(rows):
    # Within each cohort and lineage, cap the influence of large donors.
    groups = rows.groupby(["cohort", "target"])
    if groups.ngroups != rows.cohort.nunique() * len(CLASSES):
        raise ValueError("Every split needs all three lineages in each cohort.")
    count = rows.groupby(["cohort", "target", "donor"]).donor.transform("size")
    w = 1 / (count * groups.donor.transform("nunique"))
    return (w / w.mean()).to_numpy()


def fit(frame):
    held = split(frame)
    panel = frame.loc[:, list(GENES)].to_numpy(dtype=float)
    if not np.isfinite(panel).all() or (panel < 0).any() or (panel > 9.211).any():
        raise ValueError("Expected finite log1p CP10K values.")
    keep = (panel > 0).sum(axis=1) >= MIN_HITS
    x = features(panel)
    # Separate the monocyte-like macrophage program before collapsing to
    # three endpoints. Donors with very few cells get square-root weighting.
    use = keep & ~held
    rows = frame.loc[use]
    inflammatory = rows.state.isin(INFLAMMATORY)
    if not rows.loc[inflammatory, "target"].eq("mac").all():
        raise ValueError("State contradicts lineage.")
    target = rows.target.mask(inflammatory, "inflamed")
    w = 1 / rows.groupby(["cohort", target, "donor"]).donor.transform("size").pow(.5)
    w /= w.groupby([rows.cohort, target]).transform("sum")
    w /= rows.cohort.groupby(target).transform("nunique")
    pooled = LogisticRegression(C=4, max_iter=2000, tol=1e-8)
    pooled.fit(x[use], target, sample_weight=w / w.mean())
    if tuple(pooled.classes_) != STATES:
        raise ValueError("Missing reference state.")
    atlas = np.column_stack([pooled.intercept_, pooled.coef_]).round(7)
    models = []
    for name in COHORTS:
        use = keep & ~held & frame.cohort.eq(name)
        rows = frame.loc[use]
        model = LogisticRegression(C=4, max_iter=2000, tol=1e-8)
        model.fit(x[use], rows.target, sample_weight=weights(rows))
        if tuple(model.classes_) != CLASSES:
            raise ValueError("Missing target.")
        models.append(np.column_stack([model.intercept_, model.coef_]).round(7))
    use = keep & held
    rows = frame.loc[use]
    # Calibrate on the observed mix within each donor, not training priors.
    w = 1 / rows.groupby("donor").donor.transform("size").to_numpy()
    scores, _ = logits(x[use], atlas)
    if set(rows.target) != set(CLASSES):
        raise ValueError("Incomplete calibration set.")
    target = pd.Index(CLASSES).get_indexer(rows.target)

    def loss(temp):
        return -np.average(log_softmax(scores / temp, axis=1)[np.arange(len(rows)), target], weights=w)

    fitted = minimize_scalar(loss, bounds=(.25, 4.), method="bounded")
    if not fitted.success or not np.isfinite(fitted.fun):
        raise ValueError("Temperature calibration failed.")
    return dict(version=VERSION, genes=GENES, classes=CLASSES, cohorts=COHORTS,
                states=STATES, atlas=atlas.tolist(), coefficients=np.asarray(models).tolist(),
                temperature=round(float(fitted.x), 7),
                fit_cells=int((keep & ~held).sum()), calibration_cells=len(rows),
                fit_groups=frame.loc[keep & ~held, "donor"].nunique(), calibration_groups=rows.donor.nunique())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = pd.concat([pd.read_csv(p, dtype={"cell_id": str, "donor": str}, index_col="cell_id")
                      for p in args.input], verify_integrity=True)
    args.output.write_text(json.dumps(fit(data), sort_keys=True) + "\n", encoding="utf-8")
