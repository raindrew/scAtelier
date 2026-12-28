"""Independent, out-of-fold synthetic-pair review for a single capture."""

import numpy as np
from scipy import sparse


def cross_scores(counts, cell_ids):
    """Return relative pair evidence, not calibrated doublet probabilities."""
    from sklearn.decomposition import TruncatedSVD
    from sklearn.ensemble import ExtraTreesClassifier
    from sklearn.model_selection import KFold
    from sklearn.preprocessing import normalize
    from sklearn.utils.sparsefuncs import mean_variance_axis

    n, genes = counts.shape
    if n < 200 or genes < 50:
        return None
    order = np.argsort(np.asarray(cell_ids, dtype=str), kind="stable")
    x = sparse.csr_matrix(counts, dtype=np.float32)[order]
    x.eliminate_zeros()
    scores = np.empty(n)
    rng = np.random.default_rng(42)
    # Fit even the feature panel on training cells only. Cap training and
    # project held-out cells in chunks to bound extra memory on large runs.
    for train, test in KFold(3, shuffle=True, random_state=42).split(order):
        indices = rng.permutation(train)[:6000]
        real = x[indices]
        m = len(indices)
        left = rng.permutation(m)
        right = (left + rng.integers(1, m, m)) % m
        data = sparse.vstack([real, real[left] + real[right]], format="csr")
        normalized = normalize(data[:m], norm="l1") * 10000
        normalized.data = np.log1p(normalized.data)
        _, var = mean_variance_axis(normalized, axis=0)
        if np.count_nonzero(var > 0) < 30:
            return None
        panel = np.argsort(var, kind="stable")[-600:]

        def features(matrix, fit):
            depth = matrix.sum(axis=1).A1
            detected = np.diff(matrix.indptr)
            log = matrix[:, panel].multiply((10000 / np.maximum(depth, 1))[:, None]).tocsr()
            log.data = np.log1p(log.data)
            pcs = fit(log)
            return np.column_stack((pcs, np.log1p(depth), np.log1p(detected)))

        svd = TruncatedSVD(n_components=12, random_state=42)
        model = ExtraTreesClassifier(n_estimators=64, max_depth=12, min_samples_leaf=5,
                                     n_jobs=1, random_state=42)
        model.fit(features(data, svd.fit_transform), np.arange(2 * m) >= m)
        for start in range(0, len(test), 4096):
            batch = test[start:start + 4096]
            scores[order[batch]] = model.predict_proba(features(x[batch], svd.transform))[:, 1]
    return scores


def joint_candidates(observed, simulated, cross):
    """Require both models and useful simulation separation, never fill a quota."""
    from sklearn.metrics import roc_auc_score

    if len(simulated) < 100:
        return np.zeros_like(observed, dtype=bool), np.nan
    scores = np.concatenate([observed, simulated])
    auc = roc_auc_score(np.arange(len(scores)) >= len(observed), scores)
    cutoff = float(np.median(simulated))
    return (auc >= .70) & (observed >= cutoff) & (cross >= .5), float(auc)
