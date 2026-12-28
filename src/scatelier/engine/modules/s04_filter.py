"""S04: Apply reviewed QC recommendations and record every exclusion."""

from typing import Any

import anndata
import numpy as np
import pandas as pd

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.qc import count_source, gene_symbols
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.utils import ensure_dir


@register
class S04FilterCells(BaseModule):
    module_id = "s04_filter"
    name = "Filter Cells"
    description = "Apply QC recommendations once, with an auditable cell exclusion table"
    category = "preprocessing"
    dependencies = ["s02_qc"]
    optional_dependencies = ["s03_doublets", "s02_ambient"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "filter_mode": ParamDefinition("filter_mode", "Filtering Method", "choice", "qc_recommendations", choices=["qc_recommendations", "manual"]),
            "filter_doublets": ParamDefinition("filter_doublets", "Remove Doublets", "bool", True),
            "min_genes": ParamDefinition("min_genes", "Min Genes per Cell", "int", 500, 0, 5000, advanced=True),
            "min_counts": ParamDefinition("min_counts", "Min Counts per Cell", "int", 1000, 0, 50000, advanced=True),
            "max_counts": ParamDefinition("max_counts", "Max Counts per Cell", "int", 25000, 1, 200000, advanced=True),
            "max_pct_mt": ParamDefinition("max_pct_mt", "Max MT%", "float", 10.0, 0.1, 100.0, advanced=True),
        }

    def run(self, adata: anndata.AnnData, params: dict[str, Any] = None,
            output_dir: str = "", progress: ProgressTracker = None) -> StepResult:
        params = params or {}
        if adata is None or not adata.n_obs:
            return StepResult.fail(["Load cells and calculate QC metrics before filtering."])
        mode = params.get("filter_mode", "qc_recommendations")
        if mode not in {"qc_recommendations", "manual"}:
            return StepResult.fail([f"Unknown filtering method: {mode}"])
        warnings = []
        mt_available = adata.uns.get("scatelier_qc", {}).get("mt_available", True)
        manual_limits = {}
        if progress:
            progress.step_start(100, "Applying reviewed cell filters...")
        if mode == "qc_recommendations" and "qc_pass" in adata.obs:
            keep = adata.obs["qc_pass"].fillna(False).to_numpy(dtype=bool, copy=True)
            reasons = adata.obs["qc_reason"].astype("string").fillna("").astype(str).to_numpy(dtype=object, copy=True)
        else:
            required = {"n_genes_by_counts", "total_counts", "pct_counts_mt"}
            if not required.issubset(adata.obs):
                return StepResult.fail(["Calculate QC metrics before filtering cells."])
            if mode != "manual":
                warnings.append("No saved QC recommendations were found; manual thresholds were used.")
                mode = "manual"
            low, high = params.get("min_counts", 1000), params.get("max_counts", 25000)
            manual_limits = {"min_genes": params.get("min_genes", 500), "min_counts": low, "max_counts": high}
            if mt_available:
                manual_limits["max_pct_mt"] = params.get("max_pct_mt", 10.0)
            if low >= high:
                return StepResult.fail(["Minimum counts must be smaller than maximum counts."])
            keep = (
                (adata.obs["n_genes_by_counts"] >= params.get("min_genes", 500))
                & (adata.obs["total_counts"] >= low)
                & (adata.obs["total_counts"] <= high)
                & ((adata.obs["pct_counts_mt"] <= params.get("max_pct_mt", 10.0)) if mt_available else True)
            ).to_numpy(dtype=bool)
            if not mt_available:
                warnings.append(t("No mitochondrial genes matched. MT% is unavailable and was not used for filtering."))
            reasons = np.where(keep, "", "manual_qc").astype(object)

        excluded_qc = int((~keep).sum())
        label_col = next((name for name in ("predicted_doublet", "predicted_doublets") if name in adata.obs), None)
        missing = label_col is None or adata.obs.loc[keep, label_col].isna().any()
        if "doublet_status" in adata.obs:
            missing = missing or adata.obs.loc[keep, "doublet_status"].astype(str).ne("tested").any()
        if params.get("filter_doublets", True):
            if missing:
                return StepResult.fail([
                    "Doublet predictions are unavailable for some retained cells. Complete doublet detection, "
                    "or turn off Remove Doublets to continue without doublet filtering."
                ])
            doublets = adata.obs[label_col].to_numpy(dtype=bool, na_value=False)
            reasons[doublets] = [f"{reason};doublet".strip(";") for reason in reasons[doublets]]
            keep &= ~doublets
        elif missing or "doublet_status" not in adata.obs:
            warnings.append("Some cells have no doublet prediction and were retained without doublet filtering.")

        if not keep.any():
            return StepResult.fail(["All cells would be removed. Review the QC recommendations or relax the manual thresholds."])
        filtered = adata[keep, :].copy()
        config = dict(adata.uns.get("scatelier_qc", {}))
        min_cells = int(config.get("min_cells_per_gene", 0))
        try:
            matrix, _ = count_source(filtered)
        except ValueError as exc:
            return StepResult.fail([str(exc)])
        gene_keep = np.asarray((matrix > 0).sum(axis=0)).ravel() >= min_cells
        if config.get("remove_mt_genes", False) and "mt" in filtered.var:
            gene_keep &= ~filtered.var["mt"].to_numpy(dtype=bool)
        if not gene_keep.any():
            return StepResult.fail(["All genes would be removed. Reduce Min Cells per Gene in QC."])
        removed = filtered.var_names[~gene_keep].astype(str)
        removed_symbols = gene_symbols(filtered)[~gene_keep]
        filtered = filtered[:, gene_keep].copy()
        filtered.uns["scatelier_filter"] = {
            "method": mode, "n_before": adata.n_obs, "n_after": filtered.n_obs,
            "removed_features": np.unique(np.concatenate((removed, removed_symbols)).astype(str)),
            "filter_doublets": bool(params.get("filter_doublets", True)),
        }
        directory = ensure_dir(f"{output_dir}/01-qc")
        audit = pd.DataFrame({"retained": keep, "reason": reasons}, index=adata.obs_names)
        if "qc_rna_review" in adata.obs:
            audit["rna_review"] = adata.obs["qc_rna_review"].to_numpy()
        audit.to_csv(f"{directory}/cell_filter_decisions.csv")
        frequency = filtered.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].quantile(np.arange(0, 1.05, 0.05))
        frequency.to_csv(f"{directory}/QC-Quantiles.txt", sep="\t")
        pct = filtered.n_obs / adata.n_obs * 100
        if progress:
            progress.step_complete(f"Filtered: {adata.n_obs} -> {filtered.n_obs} cells ({pct:.1f}% retained)")
        return StepResult.ok(
            adata=filtered,
            messages=[f"Filtered {adata.n_obs:,} -> {filtered.n_obs:,} cells ({pct:.1f}% retained); every exclusion is recorded."],
            artifacts={
                "n_before": adata.n_obs, "n_after": filtered.n_obs,
                "filter_mode": mode, "filter_doublets": bool(params.get("filter_doublets", True)),
                "min_cells_per_gene": min_cells,
                "manual_limits": manual_limits,
                "remove_mt_genes": bool(config.get("remove_mt_genes", False) and "mt" in filtered.var),
                "excluded_qc": excluded_qc,
                "rna_review_retained": int(filtered.obs["qc_rna_review"].sum()) if "qc_rna_review" in filtered.obs else 0,
                "excluded_doublets": adata.n_obs - excluded_qc - filtered.n_obs,
                "pct_retained": round(pct, 1), "n_genes_after": filtered.n_vars,
                "tables": ["cell_filter_decisions.csv", "QC-Quantiles.txt"],
            },
            warnings=warnings,
        )
