"""Independent, out-of-fold synthetic-pair review for a single capture."""

import numpy as np
from scipy import sparse


VERSION = "pair-trees-v3"


def cross_scores(counts, cell_ids, *, seed=42, queries=None):
    """Score training cells out of fold, optionally projecting disjoint QC exclusions."""
    from sklearn.decomposition import TruncatedSVD
    from sklearn.ensemble import ExtraTreesRegressor
    from sklearn.model_selection import KFold
    from sklearn.preprocessing import normalize
    from sklearn.utils.sparsefuncs import mean_variance_axis

    n, genes = counts.shape
    if n < 200 or genes < 50:
        return None
    ids = np.asarray(cell_ids, dtype=str)
    if ids.shape != (n,) or len(np.unique(ids)) != n:
        raise ValueError("Pair review requires unique cell IDs.")
    order = np.argsort(ids, kind="stable")
    x = sparse.csr_matrix(counts, dtype=np.float64)[order]
    x.sum_duplicates()
    x.sort_indices()
    x.eliminate_zeros()
    scores = np.empty(n)
    if queries is not None:
        queries = sparse.csr_matrix(queries, dtype=np.float64, copy=True)
        queries.sum_duplicates()
        queries.eliminate_zeros()
        query_max = np.zeros(queries.shape[0])
    rng = np.random.default_rng(seed)
    # Fit even the feature panel on training cells only. Cap training and
    # project held-out cells in chunks to bound extra memory on large runs.
    for train, test in KFold(3, shuffle=True, random_state=seed).split(order):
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
            # Keep machine-level projection noise out of tree split decisions.
            pcs = np.round(fit(log), 7)
            return np.column_stack((pcs, np.log1p(depth), np.log1p(detected)))

        svd = TruncatedSVD(n_components=12, random_state=seed)
        # For 0/1 targets, variance is half the binary Gini impurity and
        # the leaf mean is the pair fraction. The squared-error split proxy
        # avoids the platform-sensitive weighted Gini subtraction on ties.
        model = ExtraTreesRegressor(criterion="squared_error", max_features="sqrt",
                                    n_estimators=64, max_depth=12, min_samples_leaf=5,
                                    n_jobs=1, random_state=seed)
        model.fit(features(data, svd.fit_transform), np.arange(2 * m) >= m)
        for start in range(0, len(test), 4096):
            batch = test[start:start + 4096]
            scores[order[batch]] = model.predict(features(x[batch], svd.transform))
        if queries is not None:
            query_max = np.maximum(query_max, model.predict(features(queries, svd.transform)))
    if queries is not None:
        return scores, query_max
    return scores


def refit_candidates(counts, cell_ids, cross, joint, recovered, sim_pct, coex, fraction, auc, n_sim):
    """Recheck residual candidates under two new train/test and pairing draws."""
    empty = np.zeros(len(joint), dtype=bool)
    if not (len(joint) >= 1000 and n_sim >= 1000 and 0 <= fraction < .10 and .75 <= auc <= 1):
        return None, empty, "not_applicable"
    eligible = joint & ~recovered & (cross >= .85) & (coex >= 95) & (sim_pct >= 60)
    # Only perform extra fits when at least one of the two paths can use them.
    mixture = (fraction < .01 and auc >= .80
               and (joint & ~recovered & (cross >= .75) & (coex >= 95) & (sim_pct >= 75)).any())
    if not eligible.any() and not mixture:
        return None, empty, "no_candidates"
    floor = cross.copy()
    for seed in (73, 109):
        score = cross_scores(counts, cell_ids, seed=seed)
        if score is None or not np.isfinite(score).all() or np.ptp(score) == 0:
            return None, empty, "insufficient_panel"
        floor = np.minimum(floor, score)
    extra = eligible & (floor >= .85)
    # Do not pick an arbitrary subset to satisfy the library safety limits.
    if extra.mean() > .0025 or (extra | recovered).mean() > .01:
        return floor, empty, "over_limit"
    return floor, extra, "tested"


def joint_candidates(observed, simulated, cross):
    """Require both models and useful simulation separation, never fill a quota."""
    from sklearn.metrics import roc_auc_score

    if (len(simulated) < 100 or cross.shape != observed.shape
            or not all(a.ndim == 1 and np.isfinite(a).all() for a in (observed, simulated, cross))):
        return np.zeros_like(observed, dtype=bool), np.nan
    scores = np.concatenate([observed, simulated])
    auc = roc_auc_score(np.arange(len(scores)) >= len(observed), scores)
    cutoff = float(np.median(simulated))
    return (auc >= .70) & (observed >= cutoff) & (cross >= .5), float(auc)


def fallback_calls(observed, simulated, cross):
    """No primary cutoff: abstain unless both score distributions are usable."""
    if (cross is None or len(observed) < 1000 or len(simulated) < 1000
            or np.ptp(observed) == 0 or np.ptp(simulated) == 0 or np.ptp(cross) == 0):
        return None
    _, auc = joint_candidates(observed, simulated, cross)
    if not np.isfinite(auc) or auc < .80:
        return None
    hits = (observed >= np.quantile(simulated, .75)) & (cross >= .85)
    if not hits.any() or hits.mean() > .05:
        return None
    return hits


def review_tiers(observed, simulated, cross, primary, fraction):
    """Separate conservative recovery from sensitivity-only evidence."""
    joint, auc = joint_candidates(observed, simulated, cross)
    candidate = joint & ~primary
    rescue = np.zeros_like(primary, dtype=bool)
    watch = np.zeros_like(primary, dtype=bool)
    if not np.isfinite(auc) or auc < .70:
        return rescue, candidate, watch, auc
    # The weaker band cannot be filtered even by the old candidate option.
    watch = (~primary & ~candidate & (observed >= np.quantile(simulated, .25))
             & (cross >= .70) & (observed > np.median(observed)))
    # Only intervene when the automatic cutoff misses virtually all
    # simulations. An extended tie at the upper tail is not enough evidence.
    if (fraction < .01 and auc >= .75 and len(observed) >= 1000
            and all(np.ptp(a) > 0 for a in (observed, simulated, cross))):
        tail = (candidate & (observed >= np.quantile(observed, .98))
                & (observed >= np.quantile(simulated, .75)))
        strong = tail & (cross >= .90)
        if strong.sum() <= .01 * len(observed):
            rescue = strong
        # Relax pair support only in the extreme simulated tail. Keep the
        # stricter rule if a tied block would exceed the safety cap.
        if auc >= .80 and len(simulated) >= 1000:
            extended = strong | (tail & (cross >= .85) & (observed >= np.quantile(simulated, .95)))
            if extended.sum() <= .01 * len(observed):
                rescue = extended
    return rescue, candidate & ~rescue, watch, auc
