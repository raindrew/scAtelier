"""Count validation and sample-aware, non-destructive QC recommendations."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.stats import binomtest, median_abs_deviation

from .samples import REFERENCE_COLUMNS


def count_source(adata):
    """Return aligned raw counts without densifying a sparse matrix."""
    if "counts" in adata.layers:
        matrix, layer = adata.layers["counts"], "counts"
    else:
        matrix, layer = adata.X, None
    values = matrix.data if issparse(matrix) else np.asarray(matrix).ravel()
    for start in range(0, len(values), 1_000_000):
        block = values[start:start + 1_000_000]
        if not np.isfinite(block).all() or (block < 0).any():
            raise ValueError("QC and doublet detection require finite, non-negative raw counts.")
        if not np.allclose(block, np.rint(block), rtol=0, atol=1e-6):
            raise ValueError(
                "The expression matrix is not raw integer counts. Load raw counts or "
                "provide them in layers['counts']; normalized data cannot be used for QC."
            )
    return matrix, layer


def gene_symbols(adata):
    """Prefer feature symbols when var_names contains stable gene identifiers."""
    names = adata.var_names.astype(str).to_numpy(dtype=object, copy=True)
    for column in ("name", "symbol", "feature_name", "gene_names", "gene_symbol", "gene_symbols"):
        if column in adata.var:
            values = adata.var[column].astype("string").fillna("").str.strip()
            valid = ~values.str.lower().isin(["", "nan", "none", "<na>"])
            names[valid.to_numpy()] = values[valid].to_numpy()
    return names.astype(str)


def validate_sample_column(adata, params):
    from scatelier.engine.shared.i18n import t
    from scatelier.engine.shared.samples import missing_labels

    key = str(params.get("qc_batch_key", "sample"))
    if "qc_batch_key" in params and key not in adata.obs:
        raise ValueError(t("QC sample column not found: {column}. Select an existing column.").format(column=key))
    if key in adata.obs and missing_labels(adata.obs[key]).any():
        raise ValueError(t("Missing library IDs in {column}. Choose a complete column.").format(column=key))
    return key


def retention_audit(obs, batch_key):
    """Describe QC selection within captures. Never use a downstream prediction."""
    from .label_agreement import comparable

    columns = [key for key in REFERENCE_COLUMNS if key in obs]
    if len(columns) != 1:
        return pd.DataFrame(), None
    label = obs[columns[0]]
    known = comparable(label)
    if not known.any():
        return pd.DataFrame(), None
    data = obs.loc[known, ["qc_pass", "qc_rna_review", "qc_adaptive_only"]].copy()
    data["boundary"] = obs.loc[known, "qc_boundary_review"] if "qc_boundary_review" in obs else False
    data["protected"] = obs.loc[known, "qc_low_rna_kept"] if "qc_low_rna_kept" in obs else False
    data["mt_limit"] = obs.loc[known, "qc_mt_limit"] if "qc_mt_limit" in obs else False
    data["mt_kept"] = obs.loc[known, "qc_mt_kept"] if "qc_mt_kept" in obs else False
    data["mt_candidate"] = obs.loc[known, "qc_mt_candidate"] if "qc_mt_candidate" in obs else False
    data["gene_floor_only"] = obs.loc[known, "qc_gene_floor_only"] if "qc_gene_floor_only" in obs else False
    data["sample"] = obs.loc[known, batch_key] if batch_key in obs else "all_cells"
    data["reference"] = label.loc[known].astype("string").str.strip()
    summary = data.groupby(["sample", "reference"], observed=True).agg(
        cells=("qc_pass", "size"), passing=("qc_pass", "sum"),
        high_rna_review=("qc_rna_review", "sum"), adaptive_only=("qc_adaptive_only", "sum"),
        boundary_retained=("boundary", "sum"),
        low_rna_kept=("protected", "sum"),
        above_mt_limit=("mt_limit", "sum"),
        mt_kept=("mt_kept", "sum"),
        mt_candidates=("mt_candidate", "sum"),
        gene_floor_only=("gene_floor_only", "sum"),
    ).reset_index()
    summary["pass_pct"] = 100 * summary.passing / summary.cells
    # Sampling uncertainty within a capture, not inference across donors.
    intervals = [binomtest(int(k), int(n)).proportion_ci(method="wilson")
                 for k, n in zip(summary.passing, summary.cells, strict=True)]
    summary[["pass_low_pct", "pass_high_pct"]] = 100 * np.asarray(intervals)
    summary["fixed_failed"] = summary.cells - summary.passing - summary.adaptive_only + summary.low_rna_kept
    summary["fixed_pass_pct"] = 100 * (summary.cells - summary.fixed_failed) / summary.cells
    # Small strata remain visible but are not used for the comparison banner.
    summary.insert(1, "reference_column", columns[0])
    return summary, retention_gap(summary, "pass_pct")


def retention_gap(summary, metric):
    grouped = summary.loc[summary.cells >= 20].groupby("sample", observed=True)[metric]
    gaps = (grouped.max() - grouped.min())[grouped.size() >= 2]
    return round(float(gaps.max()), 2) if not gaps.empty else None


def _protection_masks(obs, indices, limits, overrides, adaptive_lower, mt_review_cap):
    """A single default-floor miss, with independent complexity and MT checks."""
    frame = obs.iloc[indices]
    counts = frame["total_counts"].to_numpy(dtype=float)
    genes = frame["n_genes_by_counts"].to_numpy(dtype=float)
    mt = frame["pct_counts_mt"].to_numpy(dtype=float)
    low_counts = ((limits["total_counts"][0] == 500) & ("min_ncount" not in overrides)
                  & (counts >= 300) & (counts < 500) & (genes >= 200))
    low_genes = ((limits["n_genes_by_counts"][0] == 200) & ("min_nfeature" not in overrides)
                 & (genes >= 150) & (genes < 200) & (counts >= 500))
    supported = ((counts >= adaptive_lower["total_counts"]) & (genes >= adaptive_lower["n_genes_by_counts"])
                 & (genes >= .12 * counts) & (mt <= 10) & (mt >= 0))
    if "pct_counts_hb" in frame:
        supported &= frame["pct_counts_hb"].to_numpy(dtype=float) <= 20
    return supported & (low_counts | low_genes), supported & (mt <= mt_review_cap)


def rna_ceilings(params):
    """Hard RNA ceilings before any additional per-sample adaptation."""
    if not params.get("cap_high_rna", True):
        return None, None
    fixed = params.get("qc_method", "adaptive") in {"manual", "strict_adaptive"}
    return (float(params.get("max_ncount", 0)) or (50000 if fixed else None),
            float(params.get("max_nfeature", 0)) or (8100 if fixed else None))


def _mt_complexity(obs, indices, cap):
    """Check RNA support independently of cell type, including non-MT depth."""
    frame = obs.iloc[indices]
    counts = frame["total_counts"].to_numpy(dtype=float)
    genes = frame["n_genes_by_counts"].to_numpy(dtype=float)
    mt = frame["pct_counts_mt"].to_numpy(dtype=float)
    supported = ((mt <= cap) & (genes >= 500) & (genes >= .60 * counts)
                 & (counts * (1 - mt / 100) >= 750))
    if "pct_counts_hb" in frame:
        supported &= frame["pct_counts_hb"].to_numpy(dtype=float) <= 20
    return supported


def recommend_qc(adata, params):
    """Flag cells within each sample and retain the thresholds and reasons."""
    method = params.get("qc_method", "adaptive")
    if method not in {"adaptive", "adaptive_mt", "low_rna", "adaptive_raw", "strict_adaptive", "manual"}:
        raise ValueError(f"Unknown QC method: {method}")
    soft = method in {"adaptive", "adaptive_mt", "low_rna", "adaptive_raw"}
    # Normal-consistent MAD for exclusion bounds; preserve the more
    # sensitive raw MAD for non-destructive high-RNA flags.
    scale = 1.482602218505602 if method in {"adaptive", "adaptive_mt", "low_rna"} else 1.0
    n_mads = float(params.get("n_mads", 5))
    if not np.isfinite(n_mads) or n_mads <= 0:
        raise ValueError("MAD distance must be positive.")
    cap = params.get("cap_high_rna", True)
    if not isinstance(cap, (bool, np.bool_)):
        raise ValueError("cap_high_rna must be a boolean.")

    def limits(settings):
        counts_max, genes_max = rna_ceilings({**settings, "cap_high_rna": cap, "qc_method": method})
        bounds = {
            "total_counts": (float(settings.get("min_ncount", 500)), counts_max),
            "n_genes_by_counts": (float(settings.get("min_nfeature", 200)), genes_max),
            "pct_counts_mt": (0.0, float(settings.get("max_mt_percent", 22))),
        }
        if any(not np.isfinite(lo) or lo < 0 or (hi is not None and (not np.isfinite(hi) or lo >= hi))
               for lo, hi in bounds.values()):
            raise ValueError("Each QC lower threshold must be smaller than its upper threshold.")
        return bounds

    default_limits = limits(params)
    batch_key = validate_sample_column(adata, params)
    batches = (
        adata.obs[batch_key].astype("string").fillna("Unknown").astype(str).to_numpy()
        if batch_key in adata.obs else np.repeat("all_cells", adata.n_obs)
    )
    reason_bits = [[] for _ in range(adata.n_obs)]
    mt_available = "mt" not in adata.var or bool(adata.var["mt"].any())
    fixed_pass = adata.obs["total_counts"].to_numpy(dtype=float) > 0
    above_mt_limit = np.zeros(adata.n_obs, dtype=bool)
    mt_kept = np.zeros(adata.n_obs, dtype=bool)
    mt_candidate = np.zeros(adata.n_obs, dtype=bool)
    below_min_genes = np.zeros(adata.n_obs, dtype=bool)
    high_rna = np.zeros(adata.n_obs, dtype=bool)
    boundary = np.zeros(adata.n_obs, dtype=bool)
    protected_reason = np.full(adata.n_obs, "", dtype=object)
    explicit_high = np.zeros(adata.n_obs, dtype=bool)
    other_failure = ~fixed_pass
    thresholds = []
    small_samples = []
    zero_mt = 0
    for sample in pd.unique(batches):
        indices = np.flatnonzero(batches == sample)
        overrides = params.get("_sample_qc_params", {}).get(str(sample), {})
        settings = {**params, **overrides}
        sample_limits = limits(settings) if overrides else default_limits
        adaptive = method != "manual" and len(indices) >= 20
        if method != "manual" and not adaptive:
            small_samples.append(str(sample))
        adaptive_lower = {}
        mt_review_cap = np.nan
        # Feature names alone cannot establish that MT was measured.
        sample_mt = mt_available
        if mt_available and "total_counts_mt" in adata.obs:
            signal = adata.obs["total_counts_mt"].to_numpy()[indices]
            if np.all(signal == 0):
                sample_mt = False
                zero_mt += 1
        for metric, (low, high) in sample_limits.items():
            values = adata.obs[metric].to_numpy(dtype=float)[indices]
            is_log = metric != "pct_counts_mt"
            available = is_log or sample_mt
            review_only = soft and is_log and cap
            raw_bound = np.nan
            hard_upper = high
            if metric == "n_genes_by_counts":
                below_min_genes[indices] = values < low
            if available:
                fixed_pass[indices] &= np.isfinite(values) & (values >= low)
                if high is not None:
                    fixed_pass[indices] &= values <= high
                    if not is_log:
                        above_mt_limit[indices] = values > high
            if adaptive:
                transformed = np.log1p(values) if is_log else values
                finite = transformed[np.isfinite(transformed)]
                center = float(np.median(finite)) if finite.size else 0.0
                mad = float(median_abs_deviation(finite)) if finite.size else 0.0
                # Constant metrics carry no robust spread; retain hard limits.
                if mad > 0:
                    inv = np.expm1 if is_log else float
                    if is_log:
                        raw_bound = max(low, float(inv(max(0, center - n_mads * mad))))
                        adaptive_lower[metric] = float(inv(max(0, center - n_mads * mad * scale)))
                        low = max(low, adaptive_lower[metric])
                        boundary[indices] |= values < raw_bound
                    if high is not None or review_only:
                        if not is_log and available:
                            raw_bound = min(high, center + n_mads * mad)
                            boundary[indices] |= values > raw_bound
                        upper_value = center + n_mads * mad * (1 if review_only else scale)
                        estimate = float(np.expm1(min(upper_value, 709))) if is_log else float(upper_value)
                        high = estimate if review_only and hard_upper is None else min(high, estimate)
                        # A pile-up at zero can collapse a symmetric MT bound.
                        # The upper half can support review, never override a hard cap.
                        if (method in {"adaptive", "adaptive_mt"} and available and not is_log and len(finite) >= 500
                                and high < min(15, hard_upper)):
                            spread = np.quantile(finite, .75) - center
                            if spread >= 1.25 * mad:
                                mt_review_cap = min(15, hard_upper, center + n_mads * scale * spread)
                        if (method == "low_rna" and available and not is_log and len(finite) >= 100
                                and high < min(10, hard_upper) and np.mean(finite == 0) >= .25):
                            upper_mad = np.median(finite[finite >= center]) - center
                            if upper_mad > 2 * mad:
                                mt_review_cap = min(10, hard_upper, center + n_mads * scale * upper_mad)
            invalid = ~np.isfinite(values)
            below = ~invalid & (values < low)
            above = ~invalid & (values > high) if high is not None else np.zeros_like(invalid)
            thresholds.append({"sample": str(sample), "metric": metric, "lower": low,
                               "adaptive_lower": adaptive_lower.get(metric, np.nan),
                               "mt_review_cap": mt_review_cap if not is_log else np.nan,
                               "raw_exclusion_bound": raw_bound, "mad_scale": scale,
                               "review_only": review_only,
                               "exclusion_upper": (hard_upper if review_only else high) if available else np.nan,
                               "upper": high if high is not None else np.nan, "upper_enabled": high is not None,
                               "available": available, "below_lower": int(below.sum()) if available else 0,
                               "above_upper": int(above.sum()) if available else 0,
                               "nonfinite": int(invalid.sum()) if available else 0})
            if not available:
                continue
            if is_log:
                high_rna[indices] |= above
            if review_only:
                # A high count alone is not evidence of a doublet. Pass the
                # cell to the detector unless an explicit hard ceiling was set.
                above = ~invalid & (values > hard_upper) if hard_upper is not None else np.zeros_like(invalid)
                explicit_high[indices] |= above
            other_failure[indices] |= invalid | below | (above if not is_log else False)
            failed = invalid | below | above
            for local in np.flatnonzero(failed):
                reason_bits[indices[local]].append(metric)
        for index in indices[adata.obs["total_counts"].to_numpy()[indices] <= 0]:
            reason_bits[index].append("empty_cell")
        if method in {"adaptive", "adaptive_mt"} and np.isfinite(mt_review_cap):
            supported = _mt_complexity(adata.obs, indices, mt_review_cap)
            for index in indices[supported & fixed_pass[indices] & ~high_rna[indices]]:
                if reason_bits[index] != ["pct_counts_mt"]:
                    continue
                mt_candidate[index] = True
                if method == "adaptive_mt":
                    reason_bits[index].clear()
                    mt_kept[index] = True
                    other_failure[index] = False
        if method == "low_rna" and sample_mt and len(indices) >= 100 and len(adaptive_lower) == 2:
            floor, mt = _protection_masks(adata.obs, indices, sample_limits, overrides, adaptive_lower, mt_review_cap)
            for pos in np.flatnonzero((floor | mt) & ~high_rna[indices]):
                index = indices[pos]
                reasons = reason_bits[index]
                if len(reasons) != 1:
                    continue
                if floor[pos] and reasons[0] in adaptive_lower:
                    protected_reason[index] = reasons.pop()
                elif mt[pos] and reasons[0] == "pct_counts_mt" and fixed_pass[index]:
                    reasons.clear()
                    mt_kept[index] = True
                else:
                    continue
                other_failure[index] = False
    adata.obs.drop(columns=["qc_lineage_proxy", "qc_lineage_candidate"], errors="ignore", inplace=True)
    adata.obs["qc_pass"] = [not reasons for reasons in reason_bits]
    adata.obs["qc_adaptive_only"] = fixed_pass & ~adata.obs["qc_pass"].to_numpy()
    adata.obs["qc_low_rna_kept"] = protected_reason != ""
    adata.obs["qc_floor_reason"] = protected_reason
    adata.obs["qc_mt_limit"] = above_mt_limit
    adata.obs["qc_mt_kept"] = mt_kept
    adata.obs["qc_mt_candidate"] = mt_candidate
    adata.obs["qc_boundary_review"] = boundary & fixed_pass & ~mt_kept & adata.obs["qc_pass"].to_numpy()
    adata.obs["qc_high_rna_only"] = high_rna & ~other_failure
    adata.obs["qc_rna_review"] = high_rna & ~other_failure & ~explicit_high & adata.obs["qc_pass"].to_numpy()
    adata.obs["qc_reason"] = [";".join(reasons) for reasons in reason_bits]
    adata.obs["qc_gene_floor_only"] = below_min_genes & adata.obs.qc_reason.eq("n_genes_by_counts")
    adata.uns["scatelier_qc"] = {
        "method": method,
        "cap_high_rna": bool(cap),
        "mt_available": mt_available and zero_mt < len(pd.unique(batches)),
        "zero_mt_libraries": zero_mt,
        "batch_key": batch_key,
        "n_mads": n_mads,
        "mad_scale": scale,
        "thresholds": pd.DataFrame(thresholds),
        "min_cells_per_gene": int(params.get("min_gene_umi", 3)),
        "remove_mt_genes": bool(params.get("remove_mt_genes", False)),
    }
    summary = adata.obs.assign(_qc_sample=batches).groupby("_qc_sample", observed=True).agg(
        cells=("qc_pass", "size"), retained=("qc_pass", "sum"), adaptive_only=("qc_adaptive_only", "sum"),
        high_rna_only=("qc_high_rna_only", "sum"),
        rna_review=("qc_rna_review", "sum"),
        boundary_retained=("qc_boundary_review", "sum"),
        low_rna_kept=("qc_low_rna_kept", "sum"),
        mt_kept=("qc_mt_kept", "sum"),
        mt_candidates=("qc_mt_candidate", "sum"),
    ).reset_index(names="sample")
    summary["flagged"] = summary["cells"] - summary["retained"]
    from scatelier.engine.shared.i18n import t

    warnings = []
    if zero_mt:
        warnings.append(t("No MT counts in {n} libraries. MT filtering and low-RNA protection skipped there.").format(n=zero_mt))
    if batch_key not in adata.obs:
        warnings.append(t("No sample column was found. QC used one group for all cells."))
    if small_samples:
        warnings.append("Samples with fewer than 20 cells use only fixed limits: " + ", ".join(small_samples))
    return summary, warnings
