"""Compare a cell with single expression centroids and equal two-centroid mixtures."""

import numpy as np
from scipy import sparse
from scipy.stats import rankdata

VERSION = "profile-mix-v1"


def percentiles(counts, cell_ids):
    """Rank improvement over the closest single profile within one capture."""
    from sklearn.cluster import KMeans
    from sklearn.preprocessing import normalize
    from sklearn.utils.sparsefuncs import mean_variance_axis

    n, genes = counts.shape
    if n < 1000 or genes < 100:
        return None
    ids = np.asarray(cell_ids, dtype=str)
    if ids.shape != (n,) or np.unique(ids).size != n:
        raise ValueError("Mixture review requires one unique ID per cell.")
    order = np.argsort(ids, kind="stable")
    x = sparse.csr_matrix(counts, dtype=np.float64)[order]
    x.sum_duplicates()
    x.sort_indices()
    x.eliminate_zeros()
    if not np.isfinite(x.data).all() or (x.data < 0).any():
        raise ValueError("Invalid mixture counts.")
    x = normalize(x, norm="l1")
    x.data = np.sqrt(x.data)
    freq = np.bincount(x.indices, minlength=genes)
    _, var = mean_variance_axis(x, axis=0)
    usable = np.flatnonzero((freq >= max(15, n * .01)) & (freq <= n * .8) & (var > 0))
    if len(usable) < 80:
        return None
    panel = usable[np.argsort(np.round(var[usable], 10), kind="stable")[-256:]]
    x = normalize(x[:, panel])
    train = np.random.default_rng(41).choice(n, min(n, 6000), replace=False)
    model = KMeans(n_clusters=12, n_init=2, max_iter=60, random_state=41).fit(x[train])
    centers = normalize(model.cluster_centers_)
    similarity = centers @ centers.T
    valid = (np.bincount(model.labels_, minlength=len(centers)) >= 30) & (np.diag(similarity) > .99)
    i, j = np.where(np.triu((similarity <= .80) & valid[:, None] & valid, 1))
    if len(i) < 3:
        return None
    # Cosine with the normalized sum, without materializing pair profiles.
    weight = np.sqrt(2 + 2 * similarity[i, j])
    scores = np.zeros(n)
    for start in range(0, n, 2048):
        sl = slice(start, start + 2048)
        cos = x[sl] @ centers.T
        single = cos.max(axis=1)
        mix = ((cos[:, i] + cos[:, j]) / weight).max(axis=1)
        scores[order[sl]] = np.maximum(mix - single, 0)
    scores = scores.round(10)
    if np.count_nonzero(scores) < n * .01 or np.ptp(scores) == 0:
        return None
    return 100 * (rankdata(scores) - .5) / n


def confirm(counts, ids, joint, recovered, minimum, sim_pct, coex, fraction, auc, n_sim):
    empty = np.zeros_like(joint, dtype=bool)
    if not (len(joint) >= 1000 and n_sim >= 1000 and 0 <= fraction < .01 and .80 <= auc <= 1):
        return None, empty, "not_applicable"
    eligible = joint & ~recovered & (minimum >= .75) & (sim_pct >= 75) & (coex >= 95)
    if not eligible.any():
        return None, empty, "no_candidates"
    ranks = percentiles(counts, ids)
    if ranks is None:
        return None, empty, "insufficient_panel"
    extra = eligible & (ranks >= 95)
    if extra.mean() > .0025 or (extra | recovered).mean() > .01:
        return ranks, empty, "over_limit"
    return ranks, extra, "tested"
