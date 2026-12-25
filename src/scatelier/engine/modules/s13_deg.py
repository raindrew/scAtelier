"""Replicate-aware PyDESeq2, Scanpy exploratory tests and donor-fraction comparisons."""

from __future__ import annotations

from itertools import combinations
import hashlib
from pathlib import Path
from typing import Any

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.utils import ensure_dir


@register
class S12DEG(BaseModule):
    """Differential expression analysis.

    Supports single comparison + cross-celltype comparison + multiple pairwise.
    """

    module_id = "s13_deg"
    name = "Differential Expression"
    description = "Wilcoxon or replicate-aware pseudobulk DESeq2 with volcano plots"
    category = "deg"
    dependencies = ["s10_annotation"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "test_method": ParamDefinition(
                "test_method", "Test Method",
                "choice", "pseudobulk", choices=["pseudobulk", "wilcoxon", "cell_proportions"],
            ),
            "celltype_col": ParamDefinition(
                "celltype_col", "Cell Type Column",
                "str", "cell_type", advanced=True,
            ),
            "group_col": ParamDefinition("group_col", "Condition Column", "str", "group", advanced=True),
            "replicate_col": ParamDefinition("replicate_col", "Biological Replicate Column", "str", ""),
            "paired_design": ParamDefinition("paired_design", "Paired Samples", "bool", False),
            "permutation_resamples": ParamDefinition("permutation_resamples", "Permutation Resamples", "int", 9999, 99, 100000, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483646, advanced=True),
            "covariates": ParamDefinition("covariates", "Adjustment Covariates", "str", "", advanced=True),
            "drop_incomplete_pairs": ParamDefinition("drop_incomplete_pairs", "Exclude Incomplete Pairs", "bool", False, advanced=True),
            "min_cells_per_replicate": ParamDefinition("min_cells_per_replicate", "Min Cells per Replicate", "int", 10, 3, 1000, advanced=True),
            "min_pseudobulk_counts": ParamDefinition("min_pseudobulk_counts", "Min Pseudobulk Counts", "int", 10, 1, 1000, advanced=True),
            "group_1": ParamDefinition("group_1", "Group 1", "str", ""),
            "celltype_1": ParamDefinition("celltype_1", "Cell Type 1", "str", ""),
            "group_2": ParamDefinition("group_2", "Group 2", "str", ""),
            "celltype_2": ParamDefinition("celltype_2", "Cell Type 2", "str", "", advanced=True),
            "comparison_mode": ParamDefinition(
                "comparison_mode", "Comparison Mode",
                "choice", "same_celltype",
                choices=["same_celltype", "cross_celltype", "all_vs_all"],
                advanced=True,
            ),
            "min_pct": ParamDefinition(
                "min_pct", "Min Fraction Expressing",
                "float", 0.1, 0.01, 0.9, advanced=True,
            ),
            "logfc_threshold": ParamDefinition(
                "logfc_threshold", "LogFC Threshold",
                "float", 0.6, 0.0, 5.0, advanced=True,
            ),
            "padj_cutoff": ParamDefinition(
                "padj_cutoff", "Adjusted p-value Cutoff",
                "float", 0.05, 0.000001, 1.0, advanced=True,
            ),
        }

    def run(
        self,
        adata: anndata.AnnData,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        from scatelier.engine.shared.comparison_state import (
            begin_comparison, fail_comparison, publish_comparison, publish_composition,
        )
        params = params or {}
        output_dir = str(Path(output_dir).resolve())
        kind = "cell_proportions" if params.get("test_method") == "cell_proportions" else "gene_expression"
        identifier = begin_comparison(output_dir, kind)
        try:
            result = self._run_analysis(adata, params, output_dir, progress, identifier)
            if not result.success:
                fail_comparison(output_dir, identifier, result.errors)
            elif kind == "cell_proportions":
                publish_composition(output_dir, identifier)
            else:
                result.artifacts.update(publish_comparison(output_dir, result.artifacts.get("tables", []),
                    params, result.artifacts.get("summaries", []), identifier, warnings=result.warnings))
            return result
        except Exception as exc:
            fail_comparison(output_dir, identifier, [str(exc)])
            raise

    def _run_analysis(self, adata, params, output_dir, progress, identifier):
        params = params or {}
        test_method = params.get("test_method", "pseudobulk")
        if test_method == "cell_proportions":
            from scatelier.engine.shared.composition import run_composition
            return run_composition(adata, params, output_dir, progress)
        group_col = params.get("group_col", "group")
        celltype_col = params.get("celltype_col", "cell_type")
        group_1 = params.get("group_1", "")
        ct_1 = params.get("celltype_1", "")
        group_2 = params.get("group_2", "")
        ct_2 = params.get("celltype_2", "")
        comparison_mode = params.get("comparison_mode", "same_celltype")
        min_pct = params.get("min_pct", 0.1)
        logfc_threshold = params.get("logfc_threshold", 0.6)
        padj_cutoff = params.get("padj_cutoff", 0.05)
        if not np.isfinite(padj_cutoff) or not 0 < padj_cutoff <= 1:
            return StepResult.fail(["Adjusted p-value cutoff must be greater than 0 and at most 1."])

        if celltype_col not in adata.obs.columns:
            return StepResult.fail([f"Cell type column not found: {celltype_col}"])
        if (group_1 or group_2) and group_col not in adata.obs.columns:
            return StepResult.fail([f"Condition column not found: {group_col}"])
        if test_method not in {"wilcoxon", "pseudobulk"}:
            return StepResult.fail([
                f"Unsupported DEG method: {test_method}. Choose Wilcoxon or pseudobulk."
            ])

        deg_dir = ensure_dir(f"{output_dir}/13-deg/run-{identifier}")
        all_figures = []
        all_tables = []

        if progress:
            progress.step_start(100, f"Running DEG via {test_method}...")

        # ---- Build comparisons ----
        comparisons = self._build_comparisons(
            group_1, ct_1, group_2, ct_2, comparison_mode, adata, celltype_col
        )
        if not comparisons:
            return StepResult.fail(["No valid comparisons to run"])

        comparison_summaries = []

        for idx, comp in enumerate(comparisons):
            comp_name = comp.get("comparison_name", f"comparison_{idx}")

            if progress:
                progress.step_progress(
                    int(idx / len(comparisons) * 100),
                    f"Running {comp_name}...",
                )

            # Filter cells
            cells_1 = self._filter_cells(adata, comp["group_1"], comp["ct_1"],
                                         celltype_col, group_col if comp["group_1"] else None)
            cells_2 = self._filter_cells(adata, comp["group_2"], comp["ct_2"],
                                         celltype_col, group_col if comp["group_2"] else None)

            if len(cells_1) < 3 or len(cells_2) < 3:
                comparison_summaries.append({
                    "comparison": comp_name,
                    "error": f"Too few cells: Set1={len(cells_1)}, Set2={len(cells_2)}",
                })
                continue

            overlap = set(cells_1) & set(cells_2)
            if overlap:
                comparison_summaries.append({"comparison": comp_name, "error": "The comparison groups overlap. Select distinct conditions or cell types."})
                continue

            # Subset
            # ---- Run DEG ----
            try:
                if test_method == "pseudobulk":
                    deg_result = self._run_pseudobulk(
                        adata, cells_1, cells_2, comp, padj_cutoff, params=params,
                        audit_prefix=f"{deg_dir}/{self._sanitize_name(comp_name)}",
                    )
                else:
                    indices = adata.obs_names.get_indexer(list(cells_1) + list(cells_2))
                    expression = adata.layers["lognorm"] if "lognorm" in adata.layers else adata.X
                    ad_sub = anndata.AnnData(X=expression[indices, :].copy(), obs=adata.obs.iloc[indices].copy(), var=adata.var.copy())
                    ad_sub.obs["deg_group"] = "Set1"
                    ad_sub.obs.loc[cells_2, "deg_group"] = "Set2"
                    deg_result = self._run_standard_de(ad_sub, min_pct)
            except (RuntimeError, ValueError) as exc:
                comparison_summaries.append({"comparison": comp_name, "error": str(exc)})
                continue

            if deg_result is None or deg_result.empty:
                comparison_summaries.append({"comparison": comp_name, "error": "The differential-expression backend returned no testable genes."})
                continue

            # Annotate significance
            fc_col = "avg_log2FC" if "avg_log2FC" in deg_result.columns else "logfoldchanges"
            if fc_col not in deg_result.columns:
                fc_col = [c for c in deg_result.columns if "FC" in c or "log" in c.lower()]
                fc_col = fc_col[0] if fc_col else None

            deg_result["gene"] = deg_result["names"] if "names" in deg_result.columns else deg_result.index
            for symbol_col in ("gene_symbols", "gene_symbol", "gene_names", "symbol"):
                if symbol_col in adata.var:
                    symbols = adata.var[symbol_col].astype("string")
                    deg_result["gene_symbol"] = deg_result["gene"].map(symbols).fillna(deg_result["gene"])
                    break

            # Classify
            deg_result["status"] = "Not sig"
            deg_result.loc[deg_result["pvals_adj"].isna(), "status"] = "Not tested"
            if fc_col and "pvals_adj" in deg_result.columns:
                sig = deg_result["pvals_adj"] < padj_cutoff
                deg_result.loc[sig & (deg_result[fc_col] >= logfc_threshold), "status"] = "UP"
                deg_result.loc[sig & (deg_result[fc_col] <= -logfc_threshold), "status"] = "DOWN"

            n_up = int((deg_result["status"] == "UP").sum())
            n_down = int((deg_result["status"] == "DOWN").sum())

            # Save tables
            stub = self._sanitize_name(comp_name)
            csv_path = f"{deg_dir}/deg_{stub}.csv"
            deg_result.to_csv(csv_path, index=False)
            all_tables.append(csv_path)
            for suffix in ("_pseudobulk_counts.csv.gz", "_replicate_metadata.csv", "_design_matrix.csv", "_study_design.json"):
                audit = Path(deg_dir) / (stub + suffix)
                if audit.is_file():
                    all_tables.append(str(audit))

            # Volcano plot
            fig = self._build_volcano(deg_result, fc_col, padj_cutoff, logfc_threshold,
                                      comp_name, n_up, n_down)
            fig.savefig(f"{deg_dir}/volcano_{stub}.pdf", bbox_inches="tight")
            plt.close(fig)
            all_figures.append(f"{deg_dir}/volcano_{stub}.pdf")

            comparison_summaries.append({
                "comparison": comp_name,
                "cells_set1": len(cells_1),
                "cells_set2": len(cells_2),
                "genes_tested": len(deg_result),
                "n_up": n_up,
                "n_down": n_down,
                "design": deg_result.attrs.get("design", {}),
                "result_file": csv_path,
            })

        if progress:
            progress.step_complete(
                f"DEG complete: {len(comparison_summaries)} comparison(s)"
            )

        total_up = sum(c.get("n_up", 0) for c in comparison_summaries)
        total_down = sum(c.get("n_down", 0) for c in comparison_summaries)
        successful = [c for c in comparison_summaries if "error" not in c]
        failed = [c for c in comparison_summaries if "error" in c]
        if not successful:
            details = [f"{c['comparison']}: {c['error']}" for c in failed[:5]]
            return StepResult.fail(["No DEG comparison completed.", *details])
        warnings = [f"{c['comparison']}: {c['error']}" for c in failed]
        for comparison in successful:
            warnings.extend(comparison.get("design", {}).get("warnings", []))
        if test_method == "wilcoxon" and (group_1 or group_2):
            warnings.append("Cell-level Wilcoxon is exploratory and does not model independent biological replicates; use pseudobulk for condition-level inference.")

        return StepResult.ok(
            adata=adata,
            data_changed=False,
            messages=[f"DEG: {total_up} up, {total_down} down across {len(successful)} comparisons"],
            artifacts={
                "n_comparisons": len(successful),
                "total_up": total_up,
                "total_down": total_down,
                "summaries": comparison_summaries,
                "figures": all_figures,
                "tables": all_tables,
            },
            warnings=warnings,
        )

    # ---- Internal helpers ----

    def _build_comparisons(self, g1, ct1, g2, ct2, mode, adata=None, celltype_col="cell_type"):
        comps = []
        if mode == "same_celltype":
            ct_use = ct1 or ct2
            if not ct_use or not g1 or not g2 or g1 == g2:
                return []
            comps.append({
                "group_1": g1, "ct_1": ct_use,
                "group_2": g2, "ct_2": ct_use,
                "comparison_name": f"{g1 or 'all'}_{ct_use}_vs_{g2 or 'all'}_{ct_use}",
            })
        elif mode == "cross_celltype":
            if not ct1 or not ct2 or (not g1 and not g2 and ct1 == ct2):
                return []
            comps.append({
                "group_1": g1, "ct_1": ct1,
                "group_2": g2, "ct_2": ct2,
                "comparison_name": f"{g1 or 'all'}_{ct1}_vs_{g2 or 'all'}_{ct2}",
            })
        elif mode == "all_vs_all" and adata is not None and celltype_col in adata.obs:
            labels = sorted(map(str, adata.obs[celltype_col].dropna().unique()))
            for left, right in list(combinations(labels, 2))[:50]:
                comps.append({
                    "group_1": g1,
                    "ct_1": left,
                    "group_2": g2,
                    "ct_2": right,
                    "comparison_name": f"{g1 or 'all'}_{left}_vs_{g2 or 'all'}_{right}",
                })
        return comps

    def _filter_cells(self, adata, group, celltype, ct_col, group_col):
        mask = np.ones(adata.n_obs, dtype=bool)
        if group and group_col in adata.obs.columns:
            mask &= adata.obs[group_col].astype(str) == str(group)
        if celltype and ct_col in adata.obs.columns:
            mask &= adata.obs[ct_col].astype(str) == str(celltype)
        return adata.obs_names[mask].tolist()

    def _run_standard_de(self, adata, min_pct):
        """Run scanpy DEG test."""
        try:
            sc.tl.rank_genes_groups(
                adata, groupby="deg_group", groups=["Set1"],
                reference="Set2", method="wilcoxon",
                tie_correct=True, pts=True, use_raw=False,
                layer="lognorm" if "lognorm" in adata.layers else None,
            )
            result = sc.get.rank_genes_groups_df(adata, group="Set1")
            pct_columns = [
                column for column in ("pct_nz_group", "pct_nz_reference")
                if column in result.columns
            ]
            if pct_columns:
                keep = np.zeros(len(result), dtype=bool)
                for column in pct_columns:
                    keep |= pd.to_numeric(result[column], errors="coerce").fillna(0).to_numpy() >= min_pct
                result = result.loc[keep].copy()
            return result
        except Exception as e:
            raise RuntimeError(f"Wilcoxon failed: {e}") from e

    def _run_pseudobulk(self, adata, cells_1, cells_2, comp, alpha=0.05, params=None, audit_prefix=""):
        """Fit an identifiable biological-replicate design and export its inputs."""
        import json
        from importlib.metadata import version
        from pathlib import Path

        from scatelier.engine.shared.design import prepare_pseudobulk

        try:
            from pydeseq2.dds import DeseqDataSet
            from pydeseq2.ds import DeseqStats
        except ImportError as exc:
            raise RuntimeError("pydeseq2 is not installed.") from exc
        design = prepare_pseudobulk(adata, cells_1, cells_2, params)
        summary = {
            "engine": "PyDESeq2", "version": version("pydeseq2"),
            "size_factor_method": "poscounts", "refit_cooks": True,
            "alpha": float(alpha),
            "min_cells_per_replicate": int((params or {}).get("min_cells_per_replicate", 10)),
            "min_total_gene_counts": int((params or {}).get("min_pseudobulk_counts", 10)),
            "formula": design.formula,
            "replicate_column": (params or {}).get("replicate_col", ""),
            "paired": bool((params or {}).get("paired_design", False)),
            "covariates": design.covariate_columns,
            "n_aggregates": len(design.metadata),
            "n_donors": int(design.metadata["donor"].nunique()),
            "rank": int(np.linalg.matrix_rank(design.matrix.to_numpy())),
            "residual_degrees_of_freedom": int(len(design.metadata) - design.matrix.shape[1]),
            "conditions": {"Set1": comp.get("group_1", "Set1"), "Set2": comp.get("group_2", "Set2")},
            "contrast": ["condition", "Set1", "Set2"],
            "warnings": design.warnings,
        }
        if audit_prefix:
            design.counts.to_csv(f"{audit_prefix}_pseudobulk_counts.csv.gz")
            design.metadata.to_csv(f"{audit_prefix}_replicate_metadata.csv")
            design.matrix.to_csv(f"{audit_prefix}_design_matrix.csv")
            Path(f"{audit_prefix}_study_design.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        try:
            dds = DeseqDataSet(
                counts=design.counts, metadata=design.metadata, design=design.formula,
                refit_cooks=True, n_cpus=1, quiet=True, low_memory=True,
                size_factors_fit_type="poscounts",
            )
            dds.deseq2()
            stats = DeseqStats(
                dds, contrast=["condition", "Set1", "Set2"], alpha=float(alpha),
                n_cpus=1, quiet=True,
            )
            stats.summary()
        except Exception as exc:
            raise RuntimeError(f"DESeq2 failed: {exc}") from exc
        result = stats.results_df.reset_index().rename(columns={
            "index": "names", "log2FoldChange": "log2FC", "pvalue": "pvals", "padj": "pvals_adj",
        })
        if "names" not in result:
            result = result.rename(columns={result.columns[0]: "names"})
        result.attrs["design"] = summary
        # Untestable genes retain missing p-values instead of becoming non-significant tests.
        return result

    def _build_volcano(self, deg, fc_col, padj_thr, fc_thr, title, n_up, n_down):
        """Plot signed expression effects against adjusted P values."""
        fig, ax = plt.subplots(figsize=(10, 8))

        deg["neg_log10_padj"] = -np.log10(np.clip(deg["pvals_adj"], 1e-300, None))

        # Non-significant
        ns = deg[deg["status"] == "Not sig"]
        ax.scatter(ns[fc_col], ns["neg_log10_padj"], s=6, c="#9AA5B1", alpha=0.3, rasterized=True)

        # UP
        up = deg[deg["status"] == "UP"]
        ax.scatter(up[fc_col], up["neg_log10_padj"], s=12, c="#d62728", alpha=0.7, rasterized=True)

        # DOWN
        down = deg[deg["status"] == "DOWN"]
        ax.scatter(down[fc_col], down["neg_log10_padj"], s=12, c="#4E79A7", alpha=0.7, rasterized=True)

        # Thresholds
        ax.axhline(-np.log10(padj_thr), ls="--", color="grey", lw=0.8)
        ax.axvline(-fc_thr, ls="--", color="grey", lw=0.8)
        ax.axvline(fc_thr, ls="--", color="grey", lw=0.8)

        # Labels
        label_df = deg[deg["status"].isin(["UP", "DOWN"])].nsmallest(15, "pvals_adj")
        for _, row in label_df.iterrows():
            ax.annotate(row.get("gene_symbol", row["gene"]), (row[fc_col], row["neg_log10_padj"]),
                        textcoords="offset points", xytext=(0, 5),
                        ha="center", fontsize=7)

        ax.set_xlabel(fc_col)
        ax.set_ylabel("-log10(p.adj)")
        ax.set_title(f"{title}\nUP={n_up}, DOWN={n_down}")

        fig.tight_layout()
        return fig

    def _sanitize_name(self, name):
        import re
        readable = re.sub(r"[^A-Za-z0-9._-]+", "_", name)
        return readable[:72] + "_" + hashlib.sha256(name.encode("utf-8")).hexdigest()[:8]
