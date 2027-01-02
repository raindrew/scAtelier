"""S03: Per-library Scrublet detection with explicit untested cells."""

from typing import Any

import anndata
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared import coexpression, doublet_review, profile_mixture
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.boundary_filter import has_boundary_pair
from scatelier.engine.shared.qc import count_source
from scatelier.engine.shared.doublet_review import cross_scores, fallback_calls, refit_candidates, review_tiers
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.plot_text import localize_figure


@register
class S03DoubletDetection(BaseModule):
    module_id = "s03_doublets"
    name = "Doublet Detection"
    description = "Scrublet doublet detection per sample with detection coverage"
    category = "preprocessing"
    dependencies = ["s02_qc"]
    optional_dependencies = ["s02_ambient"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "batch_key": ParamDefinition("batch_key", "Batch Key", "str", "sample", help="Library column for independent doublet detection."),
            "expected_doublet_rate": ParamDefinition("expected_doublet_rate", "Expected Doublet Rate", "float", 0.05, 0.01, 0.3),
            "min_cells": ParamDefinition("min_cells", "Min Cells for Detection", "int", 50, 10, 500, advanced=True),
            "n_prin_comps": ParamDefinition("n_prin_comps", "N Principal Components", "int", 30, 10, 100, advanced=True),
            "score_threshold": ParamDefinition("score_threshold", "Doublet Score Threshold", "float", 0.0, 0.0, 1.0, advanced=True),
        }

    def run(self, adata: anndata.AnnData, params: dict[str, Any] = None,
            output_dir: str = "", progress: ProgressTracker = None) -> StepResult:
        params = params or {}
        try:
            import scrublet as scr
        except ImportError:
            return StepResult.fail(["Scrublet is not installed. Install scrublet to detect doublets; no singlet labels were assigned."])
        if adata is None or adata.n_obs == 0:
            return StepResult.fail(["Load cells before doublet detection."])
        try:
            counts, _ = count_source(adata)
        except ValueError as exc:
            return StepResult.fail([str(exc)])
        batch_key = params.get("batch_key", "sample")
        if batch_key not in adata.obs:
            return StepResult.fail([f"Library column '{batch_key}' was not found. Select the column identifying capture libraries."])
        from scatelier.engine.shared.samples import missing_labels
        if missing_labels(adata.obs[batch_key]).any():
            return StepResult.fail([f"Library column '{batch_key}' contains missing values. Assign every cell to a library first."])
        expected_rate = float(params.get("expected_doublet_rate", 0.05))
        min_cells = int(params.get("min_cells", 50))
        n_pcs = int(params.get("n_prin_comps", 30))
        manual_threshold = float(params.get("score_threshold", 0))
        if not 0 <= manual_threshold <= 1:
            return StepResult.fail(["Doublet Score Threshold must be between 0 and 1."])
        if not 0 < expected_rate < 1:
            return StepResult.fail(["Expected Doublet Rate must be between 0 and 1."])
        batches = adata.obs[batch_key].astype(str).to_numpy()
        samples = pd.unique(batches)
        scores = np.full(adata.n_obs, np.nan)
        evidence = np.full(adata.n_obs, np.nan)
        simulated_rank = np.full(adata.n_obs, np.nan)
        coex = np.full(adata.n_obs, np.nan)
        refit = np.full(adata.n_obs, np.nan)
        confirmed = np.zeros(adata.n_obs, dtype=bool)
        mix_rank = np.full(adata.n_obs, np.nan)
        mixed = np.zeros(adata.n_obs, dtype=bool)
        coex_calls = np.zeros(adata.n_obs, dtype=bool)
        candidates = np.zeros(adata.n_obs, dtype=bool)
        priority = np.zeros(adata.n_obs, dtype=bool)
        rescued = np.zeros(adata.n_obs, dtype=bool)
        fallback = np.zeros(adata.n_obs, dtype=bool)
        watch = np.zeros(adata.n_obs, dtype=bool)
        cross_tested = np.zeros(adata.n_obs, dtype=bool)
        predictions = np.zeros(adata.n_obs, dtype=bool)
        statuses = np.full(adata.n_obs, "not_tested", dtype=object)
        if "qc_pass" in adata.obs and not adata.obs.qc_pass.isin([True, False]).all():
            return StepResult.fail([t("QC decisions are incomplete. Run Quality Control again before filtering.")])
        qc_candidates = adata.obs["qc_pass"].to_numpy(dtype=bool) if "qc_pass" in adata.obs else np.ones(adata.n_obs, dtype=bool)
        from scatelier.engine.shared.stable_review import review_mask, MAX_QUERIES
        from scatelier.engine.shared.lineage_qc import lineage_mask
        review = review_mask(adata, batch_key)
        lineage_queries = lineage_mask(adata, batch_key)
        pair_max = np.full(adata.n_obs, np.nan)
        statuses[~qc_candidates] = "qc_excluded"
        warnings, rows = [], []
        distributions = []
        eligible, successful = 0, 0
        if progress:
            progress.step_start(len(samples), "Detecting doublets per capture library...")
        for i, sample in enumerate(samples):
            indices = np.flatnonzero((batches == sample) & qc_candidates)
            query = np.flatnonzero((batches == sample) & (review | lineage_queries))
            if query.size > MAX_QUERIES:
                query = np.flatnonzero((batches == sample) & review)
            n_cells = len(indices)
            cross = None
            row = {"sample": str(sample), "n_input_cells": int((batches == sample).sum()), "n_cells": n_cells, "n_doublets": 0, "status": "not_tested", "threshold": np.nan, "neighbor_search": "sklearn_exact", "error": ""}
            if n_cells < min_cells:
                row["status"] = "too_small"
                statuses[indices] = "too_small"
                warnings.append(f"{sample}: {n_cells} cells; below the minimum of {min_cells}. No model was run.")
            else:
                eligible += 1
                try:
                    scrub = scr.Scrublet(counts[indices, :], expected_doublet_rate=expected_rate)
                    effective_pcs = min(n_pcs, max(2, n_cells - 2), max(2, adata.n_vars - 2))
                    dscores, dpred = scrub.scrub_doublets(
                        min_counts=2, min_cells=3,
                        min_gene_variability_pctl=85, n_prin_comps=effective_pcs,
                        use_approx_neighbors=False,
                    )
                    dscores = np.asarray(dscores)
                    if dscores.shape != (n_cells,) or not np.isfinite(dscores).all():
                        raise ValueError("Scrublet returned incomplete or invalid scores.")
                    scores[indices] = dscores
                    simulated = np.asarray(getattr(scrub, "doublet_scores_sim_", []))
                    if simulated.ndim != 1:
                        raise ValueError("Expected a vector of simulated scores.")
                    distributions.append((str(sample), dscores, simulated))
                    if simulated.size and (not np.isfinite(simulated).all() or
                                           (np.ptp(dscores) == 0 and np.ptp(simulated) == 0)):
                        raise ValueError("Observed and simulated scores are invalid or both constant. No reliable doublet classification can be made; inspect the input counts and model diagnostics.")
                    if manual_threshold > 0:
                        dpred = scrub.call_doublets(threshold=manual_threshold)
                    threshold = getattr(scrub, "threshold_", None)
                    if (manual_threshold == 0 and dpred is None and threshold is None
                            and n_cells >= 1000 and simulated.size >= 1000):
                        cross = cross_scores(counts[indices, :], adata.obs_names[indices])
                        dpred = fallback_calls(dscores, simulated, cross)
                        if dpred is not None:
                            fallback[indices] = True
                            threshold = float(np.quantile(simulated, .75))
                    if dpred is None or threshold is None or not np.isfinite(threshold):
                        statuses[indices] = "needs_threshold"
                        raise ValueError("Automatic doublet threshold unavailable. Review the score distributions and set Doublet Score Threshold in Advanced Options, or explicitly disable doublet filtering.")
                    dscores, dpred = np.asarray(dscores), np.asarray(dpred)
                    if dpred.shape != (n_cells,) or not np.isin(dpred, [True, False]).all():
                        raise ValueError("Scrublet returned incomplete or invalid predictions.")
                    scores[indices], predictions[indices] = dscores, dpred.astype(bool)
                    statuses[indices] = "tested"
                    row.update(status="tested", n_doublets=int(predictions[indices].sum()), threshold=float(threshold))
                    successful += 1
                except Exception as exc:
                    row.update(status="failed", error=str(exc)[:200])
                    if not np.any(statuses[indices] == "needs_threshold"):
                        statuses[indices] = "failed"
                    else:
                        row["status"] = "needs_threshold"
                    warnings.append(f"Doublet detection failed for {sample}: {exc}")
            used_fallback = bool(fallback[indices].any())
            row.update(cross_status="not_tested", coex_status="not_tested", n_coex=0,
                       low_coverage=False, priority_candidates=0,
                       refit_status="not_tested", n_refit=0,
                       mix_status="not_tested", n_mix=0,
                       additional_candidates=0, n_recovered=0,
                       call_source="joint_fallback" if used_fallback else "scrublet" if row["status"] == "tested" else "",
                       n_scrublet=0 if used_fallback else row["n_doublets"], n_watch=0,
                       simulation_auc=np.nan, simulation_median=np.nan, simulation_q25=np.nan,
                       simulation_q75=np.nan, observed_q98=np.nan)
            if row["status"] == "tested":
                # A threshold can be finite yet separate almost no simulated
                # doublets. Report the diagnostic, never force an expected quota.
                fraction = float(np.mean(simulated > threshold)) if simulated.size and not used_fallback else np.nan
                row["simulated_above_threshold"] = fraction
                row["threshold_review"] = bool(fraction < .01 or row["n_doublets"] > .30 * n_cells)
                if simulated.size >= 100 and np.ptp(simulated) > 0:
                    ordered = np.sort(simulated)
                    left = np.searchsorted(ordered, dscores, side="left")
                    right = np.searchsorted(ordered, dscores, side="right")
                    simulated_rank[indices] = 50 * (left + right) / simulated.size
                if manual_threshold > 0:
                    row["cross_status"] = "manual"
                elif simulated.size < 100:
                    row["cross_status"] = "insufficient_simulations"
                else:
                    try:
                        if cross is None:
                            if 0 < query.size <= MAX_QUERIES and not row["threshold_review"] and n_cells >= 500:
                                try:
                                    fit = cross_scores(counts[indices, :], adata.obs_names[indices],
                                                       queries=counts[query, :])
                                    if fit is not None:
                                        cross, pair_max[query] = fit
                                except (ValueError, RuntimeError, ArithmeticError, MemoryError, np.linalg.LinAlgError):
                                    # A failed projection must not disable the primary pair review.
                                    cross = cross_scores(counts[indices, :], adata.obs_names[indices])
                                    warnings.append(t("MT projection unavailable; original analysis retained."))
                            else:
                                cross = cross_scores(counts[indices, :], adata.obs_names[indices])
                        if cross is None:
                            row["cross_status"] = "insufficient_panel"
                        else:
                            recovery, joint, weak, auc = review_tiers(
                                dscores, simulated, cross, predictions[indices], fraction)
                            if auc >= .70 and not used_fallback and n_cells >= 1000:
                                try:
                                    pct = coexpression.percentiles(counts[indices, :])
                                    row["coex_status"] = "insufficient_panel"
                                    if pct is not None:
                                        extra, flagged = coexpression.corroborate(
                                            pct, dscores, simulated, cross, simulated_rank[indices],
                                            predictions[indices], recovery, joint, fraction, auc)
                                        coex[indices], coex_calls[indices] = pct, extra
                                        recovery |= extra
                                        joint &= ~extra
                                        weak |= flagged
                                        row.update(coex_status="tested", n_coex=int(extra.sum()))
                                except (ValueError, RuntimeError, ArithmeticError, MemoryError) as exc:
                                    row["coex_status"] = "failed"
                                    warnings.append(f"{sample}: co-expression review unavailable: {exc}")
                            if row["coex_status"] == "tested" and fraction < .10 and auc >= .75:
                                try:
                                    capture = counts[indices, :]
                                    floor, extra, status = refit_candidates(
                                        capture, adata.obs_names[indices], cross, joint, recovery,
                                        simulated_rank[indices], pct, fraction, auc, simulated.size)
                                    row.update(refit_status=status, n_refit=int(extra.sum()))
                                    if floor is not None:
                                        refit[indices], confirmed[indices] = floor, extra
                                        recovery |= extra
                                        joint &= ~extra
                                except (ValueError, RuntimeError, ArithmeticError, MemoryError, np.linalg.LinAlgError) as exc:
                                    row["refit_status"] = "failed"
                                    warnings.append(f"{sample}: pair refit unavailable: {exc}")
                                if row["refit_status"] == "tested":
                                    try:
                                        ranks, extra, status = profile_mixture.confirm(
                                            capture, adata.obs_names[indices], joint, recovery, floor,
                                            simulated_rank[indices], pct, fraction, auc, simulated.size)
                                        row.update(mix_status=status, n_mix=int(extra.sum()))
                                        if ranks is not None:
                                            mix_rank[indices], mixed[indices] = ranks, extra
                                            recovery |= extra
                                            joint &= ~extra
                                    except (ValueError, RuntimeError, ArithmeticError, MemoryError, np.linalg.LinAlgError) as exc:
                                        row["mix_status"] = "failed"
                                        warnings.append(f"{sample}: mixture review unavailable: {exc}")
                                capture = None
                            evidence[indices] = cross
                            cross_tested[indices] = auc >= .70
                            candidates[indices] = joint
                            rescued[indices] = predictions[indices] if used_fallback else recovery
                            watch[indices] = weak
                            predictions[indices] |= recovery
                            row.update(cross_status="tested" if auc >= .70 else "weak_separation",
                                       n_doublets=int(predictions[indices].sum()),
                                       n_recovered=int(rescued[indices].sum()), n_watch=int(weak.sum()),
                                       simulation_q25=float(np.quantile(simulated, .25)),
                                       simulation_q75=float(np.quantile(simulated, .75)),
                                       observed_q98=float(np.quantile(dscores, .98)),
                                       simulation_auc=auc, simulation_median=float(np.median(simulated)),
                                       additional_candidates=int(candidates[indices].sum()))
                    except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                        row["cross_status"] = "failed"
                        warnings.append(f"{sample}: secondary doublet review unavailable: {exc}")
                # This is a subset of review candidates, never a removal rule.
                if manual_threshold == 0 and not used_fallback and fraction < .10:
                    priority[indices] = (candidates[indices] & (evidence[indices] >= .75)
                                         & (simulated_rank[indices] >= 75))
                    row.update(low_coverage=True, priority_candidates=int(priority[indices].sum()))
            rows.append(row)
            if (row["cross_status"] != "tested" or used_fallback
                    or not np.isfinite(row["simulation_auc"]) or row["simulation_auc"] < .75):
                pair_max[query] = np.nan
            if progress:
                progress.step_progress(int((i + 1) / len(samples) * 100), f"{sample}: {row['status']}")

        table = pd.DataFrame(rows)
        n_fallback = sum(row["call_source"] == "joint_fallback" for row in rows)
        if n_fallback:
            warnings.append(t("No Scrublet cutoff in {n} libraries. Joint calls require both scores; review before filtering.").format(n=n_fallback))
        review_count = sum(bool(row.get("threshold_review")) for row in rows)
        low_coverage = int(table.low_coverage.sum())
        if any(row["low_coverage"] and not row["threshold_review"] for row in rows):
            warnings.append(t("Possible missed doublets in {n} libraries: under 10% of simulations exceeded the automatic cutoff. Check candidates before filtering.").format(n=low_coverage))
        if review_count:
            warnings.append(t("Review doublet thresholds in {n} libraries: <1% of simulated scores or >30% of observed scores above cutoff.").format(n=review_count))
        if "threshold_review" in table:
            table["threshold_review"] = table.threshold_review.eq(True)
        directory = ensure_dir(f"{output_dir}/03-doublets")
        table.to_csv(f"{directory}/doublet_sample_summary.csv", index=False)
        figures = []
        if distributions:
            fig = Figure(figsize=(9, max(3, 2.5 * min(8, len(distributions)))))
            FigureCanvasAgg(fig)
            axes = np.atleast_1d(fig.subplots(min(8, len(distributions)), 1)).ravel()
            for axis, (sample, observed, simulated) in zip(axes, distributions):
                axis.hist(observed, bins=40, alpha=0.65, density=True, label="Observed", color="#007aff")
                if simulated.size:
                    axis.hist(simulated[np.isfinite(simulated)], bins=40, alpha=0.4, density=True, label="Simulated doublets", color="#d63b30")
                threshold = table.loc[table["sample"] == sample, "threshold"].iloc[0]
                if np.isfinite(threshold):
                    joint_cut = table.loc[table["sample"] == sample, "call_source"].iloc[0] == "joint_fallback"
                    label = t("Joint score floor") if joint_cut else "Threshold"
                    axis.axvline(threshold, color="#1d1d1f", linestyle="--", label=f"{label}: {threshold:.3g}")
                axis.set_title(sample)
                axis.set_xlabel("Doublet score")
                axis.set_ylabel("Density")
                axis.legend()
            localize_figure(fig, legends=True, titles=False)
            fig.tight_layout()
            fig.savefig(f"{directory}/doublet_score_distributions.png", dpi=130)
            fig.clear()
            figures.append("doublet_score_distributions.png")
        # Use the same nullable calls in the checkpoint and in the audit table.
        calls = pd.array(predictions, dtype="boolean", copy=True)
        calls[statuses != "tested"] = pd.NA
        adata.obs["doublet_score"] = scores
        adata.obs.drop(columns=["qc_pair_max"], errors="ignore", inplace=True)
        if review.any() or lineage_queries.any():
            adata.obs["qc_pair_max"] = pair_max
        adata.obs["doublet_sim_pct"] = simulated_rank
        adata.obs["doublet_coex_pct"] = coex
        adata.obs["doublet_coex_call"] = pd.array(coex_calls, dtype="boolean", copy=True)
        adata.obs.loc[~np.isfinite(coex), "doublet_coex_call"] = pd.NA
        adata.obs["doublet_refit_min"] = refit
        adata.obs["doublet_refit_call"] = pd.array(confirmed, dtype="boolean", copy=True)
        adata.obs.loc[~np.isfinite(refit), "doublet_refit_call"] = pd.NA
        adata.obs["doublet_mix_pct"] = mix_rank
        adata.obs["doublet_mix_call"] = pd.array(mixed, dtype="boolean", copy=True)
        adata.obs.loc[~np.isfinite(mix_rank), "doublet_mix_call"] = pd.NA
        adata.obs["predicted_doublet"] = calls
        adata.obs["doublet_status"] = statuses
        reviewed = pd.array(candidates, dtype="boolean", copy=True)
        reviewed[~cross_tested] = pd.NA
        adata.obs["doublet_cross_score"] = evidence
        adata.obs["doublet_candidate"] = reviewed
        adata.obs["doublet_priority"] = pd.array(priority, dtype="boolean", copy=True)
        adata.obs.loc[~cross_tested, "doublet_priority"] = pd.NA
        adata.obs["scrublet_call"] = calls & ~rescued
        adata.obs.loc[fallback, "scrublet_call"] = pd.NA
        adata.obs["doublet_recovered"] = pd.array(rescued, dtype="boolean")
        adata.obs["doublet_watch"] = pd.array(watch, dtype="boolean")
        adata.obs.loc[~cross_tested, ["doublet_recovered", "doublet_watch"]] = pd.NA
        candidate_tables = []
        selected = rescued | candidates | watch
        if selected.any():
            tier = np.select([rescued[selected], candidates[selected]], ["recovered", "candidate"], "watch")
            frame = pd.DataFrame({"cell_id": adata.obs_names[selected], "sample": batches[selected],
                                  "tier": pd.Categorical(tier, ["recovered", "candidate", "watch"], ordered=True),
                                  "doublet_priority": priority[selected],
                                  "doublet_score": scores[selected], "doublet_cross_score": evidence[selected],
                                  "doublet_sim_pct": simulated_rank[selected], "doublet_coex_pct": coex[selected],
                                  "doublet_coex_call": adata.obs["doublet_coex_call"].array[selected],
                                  "doublet_refit_min": refit[selected],
                                  "doublet_refit_call": adata.obs["doublet_refit_call"].array[selected],
                                  "doublet_mix_pct": mix_rank[selected],
                                  "doublet_mix_call": adata.obs["doublet_mix_call"].array[selected]})
            frame.sort_values(["tier", "doublet_priority", "doublet_cross_score"], ascending=[True, False, False]).to_csv(
                f"{directory}/doublet_candidates.csv", index=False)
            candidate_tables.append("doublet_candidates.csv")
        pd.DataFrame({"cell_id": adata.obs_names, "sample": batches, "doublet_score": scores,
                      "doublet_sim_pct": simulated_rank,
                      "doublet_coex_pct": coex, "doublet_coex_call": adata.obs["doublet_coex_call"].array,
                      "doublet_refit_min": refit, "doublet_refit_call": adata.obs["doublet_refit_call"].array,
                      "doublet_mix_pct": mix_rank, "doublet_mix_call": adata.obs["doublet_mix_call"].array,
                      "doublet_cross_score": evidence, "doublet_candidate": reviewed,
                      "doublet_priority": adata.obs["doublet_priority"].array,
                      "scrublet_call": adata.obs["scrublet_call"].array,
                      "doublet_recovered": adata.obs["doublet_recovered"].array,
                      "doublet_watch": adata.obs["doublet_watch"].array,
                      "predicted_doublet": calls,
                      "doublet_status": statuses}).to_csv(f"{directory}/doublet_cell_scores.csv", index=False)
        if distributions:
            pd.concat([pd.DataFrame({"sample": sample, "doublet_score": simulated})
                       for sample, _, simulated in distributions], ignore_index=True).to_csv(
                           f"{directory}/doublet_simulated_scores.csv", index=False)
        tested = int((statuses == "tested").sum())
        total_doublets = int(predictions.sum())
        pct = total_doublets / tested * 100 if tested else 0.0
        cross_info = {"cross_model": doublet_review.VERSION, "cross_cells": int(cross_tested.sum()),
                      "stable_pair_scored": int(np.isfinite(pair_max).sum()),
                      "priority_candidates": int(priority.sum()), "low_coverage_libraries": low_coverage,
                      "coex_version": coexpression.VERSION, "coex_cells": int(np.isfinite(coex).sum()),
                      "coex_recovered": int(adata.obs["doublet_coex_call"].sum()),
                      "refit_version": "refit-v1", "refit_cells": int(np.isfinite(refit).sum()),
                      "refit_recovered": int(confirmed.sum()),
                      "mix_version": profile_mixture.VERSION, "mix_cells": int(np.isfinite(mix_rank).sum()),
                      "mix_recovered": int(mixed.sum()),
                      "review_version": "joint-v3", "scrublet_calls": total_doublets - int(rescued.sum()),
                      "fallback_libraries": n_fallback, "fallback_cells": int(fallback.sum()),
                      "fallback_calls": int((fallback & rescued).sum()),
                      "doublet_recovered": int(rescued.sum()), "doublet_watch": int(watch.sum()),
                      "doublet_candidates": int(candidates.sum())}
        ready = bool(manual_threshold == 0 and candidates.any() and np.isfinite(pair_max).any()
                     and adata.obs_names.is_unique and has_boundary_pair(adata, batch_key, table))
        adata.uns["scatelier_doublets"] = {
            **cross_info,
            "boundary_ready": ready,
            "boundary_basis": cluster_basis(adata, batch_key)["sha256"] if ready else "",
            "expected_doublet_rate": expected_rate,
            "n_prin_comps": n_pcs,
            "batch_key": batch_key, "tested_cells": tested,
            "untested_cells": int(adata.n_obs - tested),
            "sample_summary": table,
            "neighbor_search": "sklearn_exact",
        }
        artifacts = {
            **cross_info,
            "simulated_ranks": int(np.isfinite(simulated_rank).sum()),
            "threshold_review_libraries": review_count,
            "expected_doublet_rate": expected_rate,
            "total_doublets": total_doublets, "tested_cells": tested,
            "qc_excluded": int((statuses == "qc_excluded").sum()),
            "untested_cells": int(adata.n_obs - tested),
            "pct_doublets": pct, "sample_stats": table.set_index("sample").to_dict("index"),
            "neighbor_search": "sklearn_exact",
            "tables": ["doublet_sample_summary.csv", "doublet_cell_scores.csv"]
                      + candidate_tables
                      + (["doublet_simulated_scores.csv"] if distributions else []),
            "figures": figures, "output_dir": directory,
        }
        if eligible and not successful:
            result = StepResult.fail(["No eligible library completed Scrublet. Review the per-library errors.", *warnings])
            result.adata, result.artifacts = adata, artifacts
            return result
        if not tested:
            return StepResult(
                status="skipped", adata=adata, artifacts=artifacts,
                messages=["Doublet detection was not run: all libraries are below the minimum cell count."],
                warnings=warnings,
            )
        if progress:
            progress.step_complete(f"Doublets: {total_doublets}/{tested} tested cells; {adata.n_obs - tested} untested")
        return StepResult.ok(
            adata=adata, artifacts=artifacts,
            metrics={"total_doublets": total_doublets, "pct_doublets": pct, "tested_cells": tested},
            messages=[f"Detected {total_doublets} doublets among {tested} tested cells ({pct:.1f}%); {adata.n_obs - tested} cells remain untested."],
            warnings=warnings,
        )
