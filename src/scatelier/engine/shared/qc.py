"""Count validation and sample-aware, non-destructive QC recommendations."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.stats import median_abs_deviation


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
    for column in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol"):
        if column in adata.var and adata.var[column].notna().any():
            return adata.var[column].astype("string").fillna("").astype(str).to_numpy()
    return adata.var_names.astype(str).to_numpy()


def validate_sample_column(adata, params):
    from scatelier.engine.shared.i18n import t

    key = str(params.get("qc_batch_key", "sample"))
    if "qc_batch_key" in params and key not in adata.obs:
        raise ValueError(t("QC sample column not found: {column}. Select an existing column.").format(column=key))
    return key


def recommend_qc(adata, params):
    """Flag cells within each sample and retain the thresholds and reasons."""
    method = params.get("qc_method", "adaptive")
    if method not in {"adaptive", "manual"}:
        raise ValueError(f"Unknown QC method: {method}")
    n_mads = float(params.get("n_mads", 5))
    if not np.isfinite(n_mads) or n_mads <= 0:
        raise ValueError("MAD distance must be positive.")
    limits = {
        "total_counts": (float(params.get("min_ncount", 500)), float(params.get("max_ncount", 50000))),
        "n_genes_by_counts": (float(params.get("min_nfeature", 200)), float(params.get("max_nfeature", 8100))),
        "pct_counts_mt": (0.0, float(params.get("max_mt_percent", 22))),
    }
    if any(not np.isfinite([lo, hi]).all() or lo >= hi for lo, hi in limits.values()):
        raise ValueError("Each QC lower threshold must be smaller than its upper threshold.")
    batch_key = validate_sample_column(adata, params)
    batches = (
        adata.obs[batch_key].astype("string").fillna("Unknown").astype(str).to_numpy()
        if batch_key in adata.obs else np.repeat("all_cells", adata.n_obs)
    )
    reason_bits = [[] for _ in range(adata.n_obs)]
    mt_available = "mt" not in adata.var or bool(adata.var["mt"].any())
    fixed_pass = adata.obs["total_counts"].to_numpy(dtype=float) > 0
    thresholds = []
    small_samples = []
    for sample in pd.unique(batches):
        indices = np.flatnonzero(batches == sample)
        local_params = {**params, **params.get("_sample_qc_params", {}).get(str(sample), {})}
        sample_limits = {
            "total_counts": (float(local_params.get("min_ncount", 500)), float(local_params.get("max_ncount", 50000))),
            "n_genes_by_counts": (float(local_params.get("min_nfeature", 200)), float(local_params.get("max_nfeature", 8100))),
            "pct_counts_mt": (0.0, float(local_params.get("max_mt_percent", 22))),
        }
        if any(not np.isfinite([lo, hi]).all() or lo >= hi for lo, hi in sample_limits.values()):
            raise ValueError(f"Invalid QC limits for sample '{sample}'.")
        adaptive = method == "adaptive" and len(indices) >= 20
        if method == "adaptive" and not adaptive:
            small_samples.append(str(sample))
        for metric, (low, high) in sample_limits.items():
            values = adata.obs[metric].to_numpy(dtype=float)[indices]
            is_log = metric != "pct_counts_mt"
            available = is_log or mt_available
            if available:
                fixed_pass[indices] &= np.isfinite(values) & (values >= low) & (values <= high)
            if adaptive:
                transformed = np.log1p(values) if is_log else values
                finite = transformed[np.isfinite(transformed)]
                center = float(np.median(finite)) if finite.size else 0.0
                mad = float(median_abs_deviation(finite)) if finite.size else 0.0
                # Constant metrics carry no robust spread; retain hard limits.
                if mad > 0:
                    inv = np.expm1 if is_log else float
                    if is_log:
                        low = max(low, float(inv(max(0, center - n_mads * mad))))
                    high = min(high, float(inv(center + n_mads * mad)))
            invalid = ~np.isfinite(values)
            below = ~invalid & (values < low)
            above = ~invalid & (values > high)
            thresholds.append({"sample": str(sample), "metric": metric, "lower": low, "upper": high,
                               "available": available, "below_lower": int(below.sum()) if available else 0,
                               "above_upper": int(above.sum()) if available else 0,
                               "nonfinite": int(invalid.sum()) if available else 0})
            if not available:
                continue
            failed = invalid | below | above
            for local in np.flatnonzero(failed):
                reason_bits[indices[local]].append(metric)
        for index in indices:
            if adata.obs["total_counts"].iloc[index] <= 0:
                reason_bits[index].append("empty_cell")
    adata.obs["qc_pass"] = [not reasons for reasons in reason_bits]
    adata.obs["qc_adaptive_only"] = fixed_pass & ~adata.obs["qc_pass"].to_numpy()
    adata.obs["qc_reason"] = [";".join(reasons) for reasons in reason_bits]
    adata.uns["scatelier_qc"] = {
        "method": method,
        "mt_available": mt_available,
        "batch_key": batch_key,
        "n_mads": n_mads,
        "thresholds": pd.DataFrame(thresholds),
        "min_cells_per_gene": int(params.get("min_gene_umi", 3)),
        "remove_mt_genes": bool(params.get("remove_mt_genes", False)),
    }
    summary = adata.obs.assign(_qc_sample=batches).groupby("_qc_sample", observed=True).agg(
        cells=("qc_pass", "size"), retained=("qc_pass", "sum"), adaptive_only=("qc_adaptive_only", "sum")
    ).reset_index(names="sample")
    summary["flagged"] = summary["cells"] - summary["retained"]
    warnings = []
    if batch_key not in adata.obs:
        from scatelier.engine.shared.i18n import t
        warnings.append(t("No sample column was found. QC used one group for all cells."))
    if small_samples:
        warnings.append("Samples with fewer than 20 cells use manual limits: " + ", ".join(small_samples))
    return summary, warnings
