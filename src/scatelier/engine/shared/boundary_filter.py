"""Experimental paired sensitivity filter. Keep the original calls intact."""

import numpy as np
import pandas as pd

from .annotation_state import cluster_basis
from .lineage_qc import lineage_mask
from .qc import count_source
from .stable_review import review_mask

VERSION = "boundary-v2"


def _retest(counts, passed, query, rate, pcs, threshold):
    """Only read the boundary scores; the original capture decisions stay frozen."""
    import scrublet as scr

    combined = np.concatenate((passed, query))
    model = scr.Scrublet(counts[combined, :], expected_doublet_rate=rate)
    scores, _ = model.scrub_doublets(
        min_counts=2, min_cells=3, min_gene_variability_pctl=85,
        n_prin_comps=pcs, use_approx_neighbors=False)
    scores = np.asarray(scores)
    if (scores.shape != combined.shape or not np.isfinite(scores).all()
            or (scores < 0).any() or (scores > 1).any() or np.ptp(scores[:len(passed)]) == 0):
        raise ValueError("Invalid boundary retest scores.")
    limit = min(float(threshold), float(np.median(scores[:len(passed)])))
    return scores[len(passed):], limit


def _pairs(data, key, stats, keep):
    """Share exact eligibility between the control and the filter, without fitting."""
    obs = data.obs
    if "qc_pair_max" not in obs or "qc_mt_candidate" not in obs:
        return
    candidates = review_mask(data, key)
    candidates &= (obs.qc_mt_candidate & obs.qc_pair_max.ge(0)
                   & obs.qc_pair_max.lt(.05) & obs.doublet_status.eq("qc_excluded")
                   & obs.predicted_doublet.isna()).to_numpy(dtype=bool, na_value=False)
    peers = lineage_mask(data, key)
    peers &= (obs.qc_pair_max.ge(0) & obs.qc_pair_max.lt(.15)
              & obs.doublet_status.eq("qc_excluded") & obs.predicted_doublet.isna()
              ).to_numpy(dtype=bool, na_value=False)
    if not candidates.any() and not peers.any():
        return
    high = (obs.doublet_candidate.eq(True) & obs.predicted_doublet.eq(False)
            & obs.doublet_status.eq("tested") & obs.doublet_cross_score.between(.75, 1)
            & obs.doublet_sim_pct.between(50, 100) & obs.doublet_coex_pct.between(95, 100))
    high = high.to_numpy(dtype=bool, na_value=False) & keep
    libraries = obs[key].astype(str).to_numpy()
    passed = obs.qc_pass.to_numpy(dtype=bool, na_value=False)
    if not high.any():
        return
    for row in stats.itertuples():
        mask = libraries == str(row.sample)
        core = np.flatnonzero(mask & passed)
        if (len(core) != row.n_cells or not 1000 <= len(core) <= 50000 or row.call_source != "scrublet"
                or row.cross_status != "tested" or row.threshold_review
                or not .8 <= row.simulation_auc <= 1 or not 0 < row.threshold <= 1):
            continue
        # Skip a whole tail rather than breaking ties to fill a removal quota.
        genes = obs.n_genes_by_counts
        ceiling = 1.1 * obs.pct_counts_mt.iloc[core].max()
        original = candidates & obs.pct_counts_mt.le(ceiling).to_numpy()
        expanded = (mask & peers).any()
        query = np.flatnonzero(mask & (original | peers))
        if len(query) > min(250, .005 * len(core)):
            query = np.flatnonzero(mask & original)
            expanded = False
        if not 0 < len(query) <= min(250, .005 * len(core)):
            continue
        upper = genes.ge(genes.iloc[core].quantile(.95))
        if expanded:
            # Below the original tail require stronger support from both scores.
            upper |= (genes.ge(genes.iloc[core].quantile(.90))
                      & obs.doublet_cross_score.ge(.80) & obs.doublet_coex_pct.ge(98))
        tail = high & mask & upper.to_numpy(dtype=bool, na_value=False)
        if not 0 < tail.sum() <= (.005 if expanded else .0025) * len(core):
            continue
        yield core, query, tail, row.threshold


def has_boundary_pair(data, key, stats):
    return next(_pairs(data, key, stats, data.obs.qc_pass.to_numpy(dtype=bool, na_value=False)), None) is not None


def boundary_filter(data, keep):
    """Return disjoint admissions and exclusions, without changing the input."""
    obs = data.obs
    info = data.uns.get("scatelier_doublets", {})
    key = info.get("batch_key")
    qc = data.uns.get("scatelier_qc", {})
    stats = info.get("sample_summary")
    if (not isinstance(stats, pd.DataFrame) or not info.get("boundary_ready")
            or not isinstance(key, str) or "sample" not in stats
            or qc.get("method") != "adaptive" or key != qc.get("batch_key")
            or key not in obs or stats["sample"].astype(str).duplicated().any()
            or info.get("boundary_basis") != cluster_basis(data, key)["sha256"]):
        raise ValueError("Rerun adaptive QC and automatic doublet detection with matching libraries.")
    rate = float(info["expected_doublet_rate"])
    pcs = int(info["n_prin_comps"])
    if not .01 <= rate <= .3 or not 10 <= pcs <= 100:
        raise ValueError("Invalid doublet settings.")
    result = pd.DataFrame({"boundary_retained": False, "boundary_removed": False,
                           "boundary_score": np.nan, "boundary_limit": np.nan}, index=obs.index)
    counts = None
    for core, query, tail, threshold in _pairs(data, key, stats, keep):
        if counts is None:
            counts, _ = count_source(data)
        scores, limit = _retest(counts, core, query, rate, pcs, threshold)
        ids = obs.index[query]
        result.loc[ids, "boundary_score"] = scores
        result.loc[ids, "boundary_limit"] = limit
        # Abstain on both sides unless this same library supports both.
        if (scores < limit).any():
            result.loc[ids, "boundary_retained"] = scores < limit
            result.loc[tail, "boundary_removed"] = True
    return result
