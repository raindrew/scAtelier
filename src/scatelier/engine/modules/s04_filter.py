"""S04: Apply reviewed QC recommendations and record every exclusion."""

import json
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared import doublet_review, refilter_guard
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
            "boundary_review": ParamDefinition("boundary_review", "Boundary retest (experimental)", "bool", False, advanced=True),
            "filter_recovered": ParamDefinition("filter_recovered", "Remove joint calls", "bool", True, advanced=True),
            "filter_mixture": ParamDefinition("filter_mixture", "Remove mixture calls", "bool", False, advanced=True),
            "filter_candidates": ParamDefinition("filter_candidates", "Also remove review candidates", "bool", False, advanced=True),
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
        if not adata.obs_names.is_unique:
            return StepResult.fail([t("Filtering requires unique cell IDs.")])
        if any(not isinstance(params[k], (bool, np.bool_))
               for k in ("filter_doublets", "filter_recovered", "filter_candidates", "boundary_review") if k in params):
            return StepResult.fail([t("Invalid doublet filtering options.")])
        mode = params.get("filter_mode", "qc_recommendations")
        if mode not in {"qc_recommendations", "manual"}:
            return StepResult.fail([f"Unknown filtering method: {mode}"])
        warnings = []
        metrics = ("n_genes_by_counts", "total_counts", "pct_counts_mt")
        if any(k not in adata.obs or not pd.api.types.is_numeric_dtype(adata.obs[k]) for k in metrics):
            return StepResult.fail([t("QC metrics are incomplete. Run Quality Control before filtering cells.")])
        mt_available = adata.uns.get("scatelier_qc", {}).get("mt_available", True)
        manual_limits = {}
        if progress:
            progress.step_start(100, "Applying reviewed cell filters...")
        if mode == "qc_recommendations" and "qc_pass" in adata.obs:
            if ("qc_reason" not in adata.obs or not adata.obs.qc_pass.isin([True, False]).all()):
                return StepResult.fail([t("QC decisions are incomplete. Run Quality Control again before filtering.")])
            keep = adata.obs["qc_pass"].fillna(False).to_numpy(dtype=bool, copy=True)
            reasons = adata.obs["qc_reason"].astype("string").fillna("").astype(str).to_numpy(dtype=object, copy=True)
        else:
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
            zero_mt = adata.uns.get("scatelier_qc", {}).get("zero_mt_libraries", 0)
            if zero_mt:
                warnings.append(t("No MT counts in {n} libraries. MT filtering and low-RNA protection skipped there.").format(n=zero_mt))
            elif not mt_available:
                warnings.append(t("No mitochondrial genes matched. MT% is unavailable and was not used for filtering."))
            reasons = np.where(keep, "", "manual_qc").astype(object)

        qc_keep = keep.copy()
        excluded_qc = int((~keep).sum())
        untested_qc = (int((~keep & adata.obs["doublet_status"].eq("qc_excluded").to_numpy()).sum())
                       if "doublet_status" in adata.obs else 0)
        remove_candidates = params.get("filter_candidates", False)
        remove_joint = params.get("filter_recovered", True)
        remove_mix = bool(params.get("filter_doublets", True) and remove_joint
                          and params.get("filter_mixture") is True)
        mixture = np.zeros(adata.n_obs, dtype=bool)
        if remove_candidates and not params.get("filter_doublets", True):
            return StepResult.fail([t("Enable Remove Doublets before removing review candidates.")])
        extra = np.zeros(adata.n_obs, dtype=bool)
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
            record = adata.uns.get("scatelier_doublets", {})
            joint_review = record.get("review_version") in ("joint-v2", "joint-v3")
            fields = (label_col, "doublet_recovered", "doublet_mix_call", "doublet_candidate", "scrublet_call")
            if any(not adata.obs[k].dropna().isin([False, True]).all() for k in fields if k in adata.obs):
                return StepResult.fail([t("Invalid doublet flags. Run doublet detection again.")])
            if not joint_review and ("doublet_mix_call" in adata.obs or "mix_version" in record
                                     or "doublet_recovered" in adata.obs or "review_version" in record):
                return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
            doublets = adata.obs[label_col].to_numpy(dtype=bool, na_value=False, copy=True)
            recovered = np.zeros(adata.n_obs, dtype=bool)
            if joint_review:
                if "doublet_recovered" not in adata.obs:
                    return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                if record.get("cross_model") == doublet_review.VERSION and not {"scrublet_call", "doublet_candidate"}.issubset(adata.obs):
                    return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                recovered = adata.obs["doublet_recovered"].to_numpy(dtype=bool, na_value=False)
                if ((recovered & ~doublets).any()
                        or recovered.sum() != record.get("doublet_recovered", recovered.sum())):
                    return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                if "scrublet_call" in adata.obs:
                    primary = adata.obs["scrublet_call"].to_numpy(dtype=bool, na_value=False)
                    if (primary & recovered).any() or not np.array_equal(primary | recovered, doublets):
                        return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                if ("mix_version" in record or "doublet_mix_call" in adata.obs or "mix_recovered" in record
                        or record.get("cross_model") == doublet_review.VERSION):
                    if record.get("mix_version") != "profile-mix-v1" or "doublet_mix_call" not in adata.obs:
                        return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                    mixture = adata.obs["doublet_mix_call"].to_numpy(dtype=bool, na_value=False)
                    if mixture.sum() != record.get("mix_recovered") or (mixture & ~(doublets & recovered)).any():
                        return StepResult.fail([t("Missing joint call records. Run doublet detection again.")])
                    if not remove_mix:
                        doublets &= ~mixture
                if not remove_joint:
                    if remove_candidates and (keep & recovered).any():
                        return StepResult.fail([t("Enable joint call removal before removing review candidates.")])
                    doublets &= ~recovered
                    if "scrublet_call" in adata.obs and adata.obs.loc[keep, "scrublet_call"].isna().any():
                        warnings.append(t("Libraries without a primary cutoff had no doublet exclusions."))
            reasons[doublets] = [f"{reason};doublet".strip(";") for reason in reasons[doublets]]
            reasons[keep & doublets & recovered] = "doublet_recovered"
            keep &= ~doublets
            if remove_candidates:
                if ("doublet_candidate" not in adata.obs
                        or record.get("cross_model") not in ("pair-trees-v1", "pair-trees-v2", doublet_review.VERSION)
                        or adata.obs.loc[keep, "doublet_candidate"].isna().any()):
                    return StepResult.fail([t("Incomplete secondary review. Turn off candidate removal to continue.")])
                extra = keep & adata.obs["doublet_candidate"].to_numpy(dtype=bool, na_value=False)
                if (extra & mixture).any():
                    return StepResult.fail([t("Invalid doublet flags. Run doublet detection again.")])
                reasons[extra] = "doublet_candidate"
                keep &= ~extra
        else:
            if "doublet_mix_call" in adata.obs:
                mixture = adata.obs["doublet_mix_call"].eq(True).fillna(False).to_numpy(dtype=bool)
            if missing or "doublet_status" not in adata.obs:
                warnings.append("Some cells have no doublet prediction and were retained without doublet filtering.")

        boundary = None
        guard = None
        preview_cells = None
        changes = {}
        if params.get("boundary_review"):
            from scatelier.engine.shared.boundary_filter import boundary_filter, VERSION
            if (mode != "qc_recommendations" or not params.get("filter_doublets", True)
                    or not remove_joint or remove_candidates or remove_mix
                    or not isinstance(params.get("filter_mixture", False), bool)):
                return StepResult.fail([t("Boundary retesting requires default QC and doublet filtering.")])
            if record.get("boundary_ready") is not None and not record["boundary_ready"]:
                return StepResult.fail([t("No eligible boundary pair for these data and settings. Turn off boundary retesting to apply the standard filter.")])
            try:
                boundary = boundary_filter(adata, keep)
            except (ValueError, KeyError, TypeError, AttributeError, RuntimeError, ArithmeticError,
                    ImportError, np.linalg.LinAlgError):
                return StepResult.fail([t("Boundary retesting failed. Rerun adaptive QC and automatic doublet detection.")])
            admitted = boundary.boundary_retained.to_numpy()
            removed_tail = boundary.boundary_removed.to_numpy()
            if admitted.any():
                if progress:
                    progress.step_progress(35, t("Checking graph stability before applying the retest..."))
                guard, preview_cells = refilter_guard.assess(adata, keep, (keep | admitted) & ~removed_tail, progress)
                boundary["proposed_admission"] = admitted.copy()
                boundary["proposed_removal"] = removed_tail.copy()
                if guard["status"] != "accepted":
                    boundary["boundary_retained"] = False
                    boundary["boundary_removed"] = False
                    admitted = boundary.boundary_retained.to_numpy()
                    removed_tail = boundary.boundary_removed.to_numpy()
                    warnings.append(t("Graph preview unavailable. Default filtering retained.")
                                    if guard["status"] == "unavailable" else
                                    t("Graph stability criteria not met. Default filtering retained."))
            keep = (keep | admitted) & ~removed_tail
            reasons[admitted] = "boundary_retained"
            reasons[removed_tail] = "boundary_doublet"
            excluded_qc -= int(admitted.sum())
            untested_qc -= int(admitted.sum())
            changes = dict(boundary_version=VERSION, boundary_retained=int(admitted.sum()),
                           boundary_removed=int(removed_tail.sum()),
                           boundary_tested=int(boundary.boundary_score.notna().sum()))
            if guard is not None:
                changes.update(graph_guard=guard["version"], graph_guard_status=guard["status"],
                               proposed_admissions=guard["admissions"], proposed_removals=guard["removals"])
            if admitted.any():
                warnings.append(t("Experimental filter: compare a separate branch. A low retest score does not confirm a singlet."))
        if not keep.any():
            return StepResult.fail(["All cells would be removed. Review the QC recommendations or relax the manual thresholds."])
        filtered = adata[keep, :].copy()
        config = dict(adata.uns.get("scatelier_qc", {}))
        min_cells = int(config.get("min_cells_per_gene", 0))
        try:
            matrix, _ = count_source(filtered)
        except ValueError as exc:
            return StepResult.fail([str(exc)])
        gene_keep = refilter_guard.gene_mask(filtered, matrix, config)
        if not gene_keep.any():
            return StepResult.fail(["All genes would be removed. Reduce Min Cells per Gene in QC."])
        removed = filtered.var_names[~gene_keep].astype(str)
        removed_symbols = gene_symbols(filtered)[~gene_keep]
        filtered = filtered[:, gene_keep].copy()
        filtered.uns["scatelier_filter"] = {
            **changes,
            "method": mode, "n_before": adata.n_obs, "n_after": filtered.n_obs,
            "removed_features": np.unique(np.concatenate((removed, removed_symbols)).astype(str)),
            "filter_doublets": bool(params.get("filter_doublets", True)),
            "filter_recovered": bool(remove_joint),
            "filter_mixture": remove_mix,
            "filter_candidates": bool(remove_candidates),
        }
        stable = {}
        if mode == "qc_recommendations" and params.get("filter_doublets", True):
            from scatelier.engine.shared.stable_review import prepare_review
            try:
                stable = prepare_review(adata, filtered, gene_keep)
            except (KeyError, ValueError, RuntimeError, ArithmeticError, MemoryError, np.linalg.LinAlgError):
                warnings.append(t("MT projection unavailable; original analysis retained."))
        directory = ensure_dir(f"{output_dir}/01-qc")
        tables = ["cell_filter_decisions.csv", "QC-Quantiles.txt"]
        from scatelier.engine.shared.tag_audit import tag_audit
        tags, tag_counts = tag_audit(adata, qc_keep, keep, label_col)
        if not tags.empty:
            tags.to_csv(f"{directory}/doublet_tag_audit.csv", index=False)
            tables.append("doublet_tag_audit.csv")
        if guard is not None:
            (Path(directory) / "graph_guard.json").write_text(json.dumps(guard, indent=2), encoding="utf-8")
            tables.append("graph_guard.json")
            if preview_cells is not None:
                preview_cells.to_csv(Path(directory) / "graph_guard_cells.csv")
                tables.append("graph_guard_cells.csv")
        audit = pd.DataFrame({"retained": keep, "reason": reasons}, index=adata.obs_names.rename("cell_id"))
        if boundary is not None:
            for col in boundary:
                audit[col] = boundary[col].array
                if not col.startswith("proposed_"):
                    filtered.obs[col] = boundary.loc[filtered.obs_names, col].array
        if "doublet_status" in adata.obs:
            audit["doublet_status"] = adata.obs["doublet_status"].to_numpy()
        if label_col is not None:
            audit["predicted_doublet"] = adata.obs[label_col].array
        if "doublet_candidate" in adata.obs:
            audit["doublet_candidate"] = adata.obs["doublet_candidate"].array
        for key in ("doublet_watch", "doublet_priority", "doublet_recovered", "scrublet_call", "doublet_refit_call",
                    "doublet_mix_call", "doublet_coex_call", "qc_mt_kept", "qc_mt_limit", "qc_mt_candidate",
                    "qc_pair_max", "qc_lineage_proxy", "qc_lineage_candidate"):
            if key in adata.obs:
                audit[key] = adata.obs[key].array
        if "qc_rna_review" in adata.obs:
            audit["rna_review"] = adata.obs["qc_rna_review"].to_numpy()
        if "qc_boundary_review" in adata.obs:
            audit["boundary_retained_by_qc"] = adata.obs["qc_boundary_review"].to_numpy()
        if "qc_floor_reason" in adata.obs:
            audit["qc_floor_reason"] = adata.obs["qc_floor_reason"].to_numpy()
        audit.to_csv(f"{directory}/cell_filter_decisions.csv")
        frequency = filtered.obs[list(metrics)].quantile(np.arange(0, 1.05, 0.05))
        frequency.to_csv(f"{directory}/QC-Quantiles.txt", sep="\t")
        pct = filtered.n_obs / adata.n_obs * 100
        if progress:
            progress.step_complete(f"Filtered: {adata.n_obs} -> {filtered.n_obs} cells ({pct:.1f}% retained)")
        return StepResult.ok(
            adata=filtered,
            messages=[f"Filtered {adata.n_obs:,} -> {filtered.n_obs:,} cells ({pct:.1f}% retained); every exclusion is recorded."],
            artifacts={
                **stable,
                **changes,
                "n_before": adata.n_obs, "n_after": filtered.n_obs,
                "filter_mode": mode, "filter_doublets": bool(params.get("filter_doublets", True)),
                "doublet_tag_counts": tag_counts,
                "min_cells_per_gene": min_cells,
                "manual_limits": manual_limits,
                "remove_mt_genes": bool(config.get("remove_mt_genes", False) and "mt" in filtered.var),
                "excluded_qc": excluded_qc,
                "untested_qc": untested_qc,
                "low_rna_retained": int(filtered.obs["qc_low_rna_kept"].sum()) if "qc_low_rna_kept" in filtered.obs else 0,
                "mt_review_retained": int(filtered.obs["qc_mt_kept"].sum()) if "qc_mt_kept" in filtered.obs else 0,
                "excluded_recovered": int((reasons == "doublet_recovered").sum()),
                "filter_mixture": remove_mix,
                "excluded_mixture": int(((reasons == "doublet_recovered") & mixture).sum()),
                "retained_mixture": int((keep & mixture).sum()),
                "filter_recovered": bool(remove_joint),
                "retained_recovered": int(filtered.obs["doublet_recovered"].sum()) if "doublet_recovered" in filtered.obs else 0,
                "filter_candidates": bool(remove_candidates), "excluded_candidates": int(extra.sum()),
                "rna_review_retained": int(filtered.obs["qc_rna_review"].sum()) if "qc_rna_review" in filtered.obs else 0,
                "excluded_doublets": adata.n_obs - excluded_qc - filtered.n_obs,
                "pct_retained": round(pct, 1), "n_genes_after": filtered.n_vars,
                "tables": tables,
            },
            warnings=warnings,
        )
