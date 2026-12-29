"""Within-library unexpected co-detection, independent of simulated pairs."""

import numpy as np
from scipy import sparse
from scipy.stats import rankdata

VERSION = "coex-v1"


def percentiles(counts):
    """Rank rare co-detections, discounting gene prevalence and cell complexity."""
    from sklearn.utils.sparsefuncs import mean_variance_axis

    n, features = counts.shape
    if n < 1000 or features < 32:
        return None
    x = sparse.csr_matrix(counts, dtype=np.float64, copy=True)
    x.sum_duplicates()
    mean, var = mean_variance_axis(x, axis=0)
    x.data[:] = x.data > 1
    x.eliminate_zeros()
    freq = np.asarray(x.sum(axis=0)).ravel()
    usable = np.flatnonzero((freq >= max(.01 * n, 15)) & (freq < .75 * n))
    if len(usable) < 32:
        return None
    dispersion = np.round(var[usable] / mean[usable], 10)
    panel = usable[np.argsort(dispersion, kind="stable")[-512:]]
    binary = x[:, panel]
    del x
    p = freq[panel] / n
    expected = np.outer(p, p) * n
    observed = (binary.T @ binary).toarray()
    # Only pairs depleted relative to independence contribute when co-detected.
    scale = np.sqrt(expected * np.outer(1 - p, 1 - p))
    excess = np.maximum((expected - observed) / scale - 2, 0)
    weights = excess ** 2 / np.maximum(expected, 1)
    if np.count_nonzero(weights) < 30:
        return None
    scores = np.empty(n)
    for start in range(0, n, 2048):
        sl = slice(start, start + 2048)
        block = binary[sl]
        burden = block @ weights
        total = np.asarray(block.multiply(burden).sum(axis=1)).ravel()
        scores[sl] = total / np.maximum(burden @ p, 1) / np.maximum(np.diff(block.indptr), 10)
    scores = scores.round(12)
    if np.ptp(scores) == 0:
        return None
    return 100 * (rankdata(scores) - .5) / n


def corroborate(pct, observed, simulated, cross, sim_pct, primary, recovery, joint, fraction, auc):
    """Only upgrade existing candidates. A tied block must fit both limits."""
    extra = np.zeros_like(primary, dtype=bool)
    if (fraction < .10 and auc >= .80 and len(observed) >= 1000 and len(simulated) >= 1000
            and all(np.ptp(a) > 0 for a in (observed, simulated, cross, pct))):
        # Outside the extreme cutoff failure, require stronger support from
        # both score distributions. No action at ordinary simulated coverage.
        extreme = (fraction < .01) & (pct >= 99.75) & (cross >= .70) & (sim_pct >= 50)
        strong = (pct >= 98) & (cross >= .90) & (sim_pct >= 75)
        hits = joint & ~primary & ~recovery & (extreme | strong)
        if hits.mean() <= .0025 and (hits | recovery).mean() <= .01:
            extra = hits
    watch = (~primary & ~recovery & ~joint & (pct >= 99) & ((cross >= .5) | (sim_pct >= 25)))
    return extra, watch
