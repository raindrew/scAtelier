"""Fit the independent human DC2 review model from a local Pelka myeloid H5AD."""

import argparse
import hashlib
import json
from pathlib import Path

from anndata.io import read_elem
import h5py
import numpy as np
from sklearn.ensemble import GradientBoostingClassifier

from scatelier.engine.shared.dc2_audit import GENES, VERSION, score_bins
from scatelier.engine.shared.reference_labels import _symbols

SOURCE_SHA256 = "b8c1b1c7b444a2eeeeb75edc5d8d1e2576458a9740cc717c085845b2995bf680"


def load(path):
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != SOURCE_SHA256:
            raise ValueError("Unexpected Pelka source. Check the dataset version.")
    with h5py.File(path) as handle:
        obs = read_elem(handle["obs"])
        symbols = _symbols(read_elem(handle["raw/var"]))
        matrix = read_elem(handle["raw/X"]).tocsr()
    if not obs.index.is_unique or obs.donor_id.isna().any() or obs.ClusterFull.isna().any():
        raise ValueError("Incomplete reference metadata.")
    idx = symbols.get_indexer(GENES)
    if (idx < 0).any() or len(obs) != matrix.shape[0]:
        raise ValueError("Incomplete reference matrix.")
    groups = {d: i % 5 for i, d in enumerate(sorted(obs.donor_id.unique()))}
    split = obs.donor_id.map(groups).to_numpy()
    target = obs.ClusterFull.isin(["cM04 (DC2)", "cM05 (DC2 C1Q+)"]).to_numpy()
    depth = np.asarray(matrix.sum(axis=1, dtype=float)).ravel()
    if (depth <= 0).any() or (matrix.data < 0).any() or not np.isfinite(depth).all():
        raise ValueError("Invalid counts.")
    x = np.log1p(matrix[:, idx].toarray().astype(float) * (1e4 / depth)[:, None])
    return x, target, split


def fit(x, y, split):
    train, calibration = split < 3, split == 3
    clf = GradientBoostingClassifier(n_estimators=100, learning_rate=.1, max_depth=2,
                                     min_samples_leaf=50, random_state=42)
    clf.fit(x[train], y[train])
    # Export only fixed-depth numeric splits and additive leaf weights.
    trees = []
    for estimator in clf.estimators_[:, 0]:
        tree = estimator.tree_

        def encode(i):
            if tree.children_left[i] < 0:
                return round(float(tree.value[i, 0, 0] * clf.learning_rate), 10)
            return [int(tree.feature[i]), float(tree.threshold[i]),
                    encode(tree.children_left[i]), encode(tree.children_right[i])]

        trees.append(encode(0))
    prior = y[train].mean()
    model = dict(version=VERSION, genes=list(GENES), bias=float(np.log(prior / (1 - prior))),
                 trees=trees, source_sha256=SOURCE_SHA256)
    bins = score_bins(x[calibration], model)
    np.testing.assert_array_equal(bins, np.rint(100 * clf.decision_function(x[calibration])))
    for key, target in (("positive", True), ("negative", False)):
        scores = bins[y[calibration] == target]
        if len(scores) < 100:
            raise ValueError("Insufficient calibration cells.")
        levels, counts = np.unique(scores, return_counts=True)
        model[key] = [levels.tolist(), counts.tolist()]
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fitted = fit(*load(args.matrix))
    with args.output.open("x", encoding="utf-8") as out:
        json.dump(fitted, out, allow_nan=False, separators=(",", ":"))
        out.write("\n")
