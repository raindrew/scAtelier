"""S09: Wilcoxon marker gene detection per cluster."""

from typing import Any
import copy
import json
import hashlib
from importlib.metadata import version
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.scanpy_inputs import expression_input
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.expression import normalized_subset


def _marker_order(table, column, absolute):
    """Break ties in all exports independently of backend/CPU sort order."""
    score = table[column].abs() if absolute else table[column]
    return (table.assign(_rank_value=score, _feature_id=table["names"].astype(str))
            .sort_values(["group", "_rank_value", "_feature_id"], ascending=[True, False, True])
            .drop(columns=["_rank_value", "_feature_id"]))


@register
class S09MarkerGenes(BaseModule):
    module_id = "s09_markers"
    name = "Marker Gene Detection"
    description = "Find marker genes per cluster using Wilcoxon rank-sum test"
    category = "clustering"
    dependencies = ["s08_clustering"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "cluster_key": ParamDefinition(
                key="cluster_key", label="Cluster Key",
                type="str", default="leiden",
            ),
            "min_pct": ParamDefinition(
                key="min_pct", label="Min Fraction Expressing",
                type="float", default=0.25, min=0.05, max=0.9,
            ),
            "logfc_threshold": ParamDefinition(
                key="logfc_threshold", label="LogFC Threshold",
                type="float", default=0.25, min=0.0, max=2.0,
            ),
            "only_pos": ParamDefinition(
                key="only_pos", label="Only Positive Markers",
                type="bool", default=True,
            ),
            "padj_threshold": ParamDefinition(
                "padj_threshold", "Adjusted P-value Cutoff", "float", 0.05, 0.000001, 1.0,
                advanced=True, help="BH-adjusted Wilcoxon p-value within the tested gene universe, not donor-level condition inference.",
            ),
            "filter_genes": ParamDefinition(
                key="filter_genes", label="Filter LOC/Riken Genes",
                type="bool", default=True,
                help="Remove LOC/RGD/Gm prefixed genes",
            ),
            "gene_scope": ParamDefinition(
                key="gene_scope", label="Gene Scope",
                type="choice", default="auto_hvg",
                choices=["auto_hvg", "all_genes"],
                advanced=True,
                help="auto_hvg uses HVGs/candidate genes for speed on large datasets.",
            ),
            "max_marker_genes": ParamDefinition(
                key="max_marker_genes", label="Max Marker Genes",
                type="int", default=5000, min=500, max=50000,
                advanced=True,
            ),
        }

    def run(
        self,
        adata: anndata.AnnData,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        params = params or {}
        cluster_key = params.get("cluster_key", "leiden")
        min_pct = params.get("min_pct", 0.25)
        logfc_threshold = params.get("logfc_threshold", 0.25)
        only_pos = params.get("only_pos", True)
        filter_genes = params.get("filter_genes", True)
        gene_scope = params.get("gene_scope", "auto_hvg")
        max_marker_genes = int(params.get("max_marker_genes", 5000))
        if gene_scope != "all_genes" and max_marker_genes < 2:
            return StepResult.fail(["Max Marker Genes must be at least 2."])
        padj_threshold = float(params.get("padj_threshold", 0.05))
        if not 0 < padj_threshold <= 1:
            return StepResult.fail(["Adjusted p-value cutoff must be greater than zero and at most one."])

        if progress:
            progress.step_start(100, "Finding marker genes...")

        if cluster_key not in adata.obs:
            return StepResult.fail([f"Cluster key not found: {cluster_key}"])
        if adata.obs[cluster_key].isna().any() or not adata.obs_names.is_unique:
            return StepResult.fail(["Marker testing requires unique cell IDs and a nonmissing cluster assignment for every tested cell."])

        n_groups = adata.obs[cluster_key].astype(str).nunique()
        if n_groups < 2:
            import os
            os.makedirs(f"{output_dir}/09-markers", exist_ok=True)
            empty = pd.DataFrame(columns=["group", "names", "scores", "logfoldchanges", "pvals", "pvals_adj"])
            marker_csv = f"{output_dir}/09-markers/all_markers.csv"
            top_csv = f"{output_dir}/09-markers/top_markers.csv"
            ranked_csv = f"{output_dir}/09-markers/ranked_markers.csv"
            provenance_path = Path(output_dir) / "09-markers/marker_provenance.json"
            empty.to_csv(marker_csv, index=False)
            empty.to_csv(top_csv, index=False)
            empty.to_csv(ranked_csv, index=False)
            provenance_path.write_text(json.dumps({"status": "skipped_single_cluster",
                "basis": cluster_basis(adata, cluster_key), "tested_genes": 0}, indent=2), encoding="utf-8")
            for key in ("rank_genes_groups", "scatelier_marker_basis", "scatelier_marker_top", "scatelier_marker_settings"):
                adata.uns.pop(key, None)
            return StepResult.ok(
                adata=adata,
                messages=["Marker detection skipped: fewer than two clusters were found."],
                warnings=[
                    "Only one cluster is available. Increase Leiden resolution, inspect QC/filtering, or load a more heterogeneous dataset before marker testing."
                ],
                metrics={"n_markers": 0, "n_rank_genes": 0},
                artifacts={
                    "n_markers": 0,
                    "n_rank_genes": 0,
                    "gene_scope": "skipped_single_cluster",
                    "marker_csv": marker_csv,
                    "top_markers_csv": top_csv,
                    "ranked_markers_csv": ranked_csv,
                    "provenance_json": str(provenance_path),
                },
            )

        rank_adata, selected_gene_count, selected_scope = self._select_marker_genes(
            adata, gene_scope=gene_scope, max_marker_genes=max_marker_genes
        )
        expression_layer = "lognorm" if "lognorm" in rank_adata.layers else None
        if progress:
            progress.step_progress(20, f"Testing {selected_gene_count} genes ({selected_scope})...")
        sc.tl.rank_genes_groups(
            rank_adata,
            groupby=cluster_key,
            method="wilcoxon",
            tie_correct=True,
            corr_method="benjamini-hochberg",
            pts=True,
            rankby_abs=not only_pos,
            **expression_input(sc.tl.rank_genes_groups, expression_layer),
        )

        if progress:
            progress.step_progress(50, "Extracting marker table...")

        # Convert to DataFrame
        marker_df = sc.get.rank_genes_groups_df(rank_adata, group=None)
        marker_df = self._add_gene_symbols(rank_adata, marker_df)

        if "pct_nz_group" not in marker_df.columns:
            marker_df["pct_nz_group"] = self._fraction_expressing(
                rank_adata, marker_df, cluster_key, expression_layer
            )

        if "pvals_adj" not in marker_df:
            return StepResult.fail(["The marker backend did not return adjusted p-values; significance cannot be established."])
        ranked_csv = f"{output_dir}/09-markers/ranked_markers.csv"
        Path(ranked_csv).parent.mkdir(parents=True, exist_ok=True)
        marker_df = _marker_order(marker_df, "scores", not only_pos)
        marker_df.to_csv(ranked_csv, index=False)
        marker_df = marker_df[pd.to_numeric(marker_df["pvals_adj"], errors="coerce").between(0, padj_threshold)]

        # Filter unwanted genes
        if filter_genes:
            marker_df = marker_df[
                ~marker_df["names"].str.match(r"^(LOC|RGD|ENSRNOG|AABR|Gm[0-9])")
            ]

        # Filter by thresholds
        marker_df = marker_df[marker_df["pct_nz_group"] >= min_pct]
        if "logfoldchanges" in marker_df.columns:
            changes = pd.to_numeric(marker_df["logfoldchanges"], errors="coerce")
            marker_df = marker_df[(changes if only_pos else changes.abs()) >= logfc_threshold]

        # Save
        marker_csv = f"{output_dir}/09-markers/all_markers.csv"
        import os
        os.makedirs(f"{output_dir}/09-markers", exist_ok=True)
        marker_df.to_csv(marker_csv, index=False)

        # Top markers per cluster
        if marker_df.empty:
            top_markers = marker_df.copy()
        else:
            top_markers = (
                _marker_order(marker_df, "logfoldchanges", True)
                .groupby("group", as_index=False, group_keys=False)
                .head(10)
                .reset_index(drop=True)
            )
        top_csv = f"{output_dir}/09-markers/top_markers.csv"
        top_markers.to_csv(top_csv, index=False)

        n_markers = len(marker_df)
        basis = cluster_basis(adata, cluster_key)
        settings = {"cluster_key": cluster_key, "method": "wilcoxon", "corr_method": "benjamini-hochberg",
                    "all_markers_order": "score_desc" if only_pos else "absolute_score_desc",
                    "top_markers_order": "absolute_log2fc_desc", "top_per_group": 10,
                    "report_tie_break": "feature_id_asc",
                    "ranked_markers_order": "score_desc" if only_pos else "absolute_score_desc",
                    "backend": "scanpy", "backend_version": version("scanpy"),
                    "ranking_input": rank_adata.uns["scatelier_ranking_input"],
                    "tested_gene_sha256": hashlib.sha256(json.dumps(rank_adata.var_names.tolist()).encode("utf-8")).hexdigest(),
                    "expression_layer": expression_layer or "X", "gene_scope": selected_scope,
                    "tested_genes": int(selected_gene_count), "padj_threshold": padj_threshold,
                    "min_pct": min_pct, "logfc_threshold": logfc_threshold, "only_pos": only_pos,
                    "filter_genes": filter_genes}
        provenance_path = Path(output_dir) / "09-markers" / "marker_provenance.json"
        provenance_path.write_text(json.dumps({"basis": basis, "settings": settings}, indent=2), encoding="utf-8")
        adata.uns["rank_genes_groups"] = copy.deepcopy(rank_adata.uns["rank_genes_groups"])
        adata.uns["scatelier_marker_basis"] = basis
        adata.uns["scatelier_marker_top"] = top_markers.copy()
        adata.uns["scatelier_marker_settings"] = settings

        if progress:
            progress.step_complete(f"Found {n_markers} markers across all clusters")

        return StepResult.ok(
            adata=adata,
            messages=[f"Marker detection: {n_markers} significant markers",
                      "Adjusted p-values cover the tested gene set. Cluster markers are exploratory, not donor-level condition comparisons."],
            metrics={"n_markers": int(n_markers), "n_rank_genes": int(selected_gene_count)},
            artifacts={
                "n_markers": int(n_markers),
                "unique_markers": int(marker_df["names"].nunique()),
                "absolute_rank": not only_pos,
                "n_rank_genes": int(selected_gene_count),
                "marker_settings": settings,
                "gene_scope": selected_scope,
                "marker_csv": marker_csv,
                "top_markers_csv": top_csv,
                "ranked_markers_csv": ranked_csv,
                "provenance_json": str(provenance_path),
            },
        )

    def _select_marker_genes(self, adata: anndata.AnnData, gene_scope: str, max_marker_genes: int):
        """Return an AnnData view/copy for marker testing with a safe default gene scope."""
        if gene_scope == "all_genes" or adata.n_vars <= max_marker_genes:
            return self._working_data(adata, slice(None)), adata.n_vars, "all_genes"

        if "highly_variable" in adata.var.columns and bool(adata.var["highly_variable"].sum()):
            mask = adata.var["highly_variable"].fillna(False).to_numpy(dtype=bool, copy=True)
            if mask.sum() > max_marker_genes:
                candidates = np.flatnonzero(mask)
                for column in ("highly_variable_rank", "highly_variable_score", "dispersions_norm", "variances_norm"):
                    if column in adata.var:
                        values = pd.to_numeric(adata.var[column].iloc[candidates], errors="coerce")
                        if values.notna().any():
                            scores = values.to_numpy(dtype=float, na_value=np.nan)
                            if column != "highly_variable_rank":
                                scores = -scores
                            candidates = candidates[np.argsort(scores, kind="stable")]
                            break
                # Preserve input order for ties and boolean-only HVG annotations.
                mask[candidates[max_marker_genes:]] = False
            selected = int(mask.sum())
            if selected >= 2:
                return self._working_data(adata, mask), selected, "highly_variable"

        # Fallback for datasets without HVG flags: use genes detected in the most cells.
        X = adata.layers["counts"] if "counts" in adata.layers else adata.X
        if sparse.issparse(X):
            detected = np.asarray((X > 0).getnnz(axis=0)).ravel()
        else:
            detected = np.asarray(X > 0).sum(axis=0)
        top_idx = np.argsort(detected)[::-1][:max_marker_genes]
        mask = np.zeros(adata.n_vars, dtype=bool)
        mask[top_idx] = True
        return self._working_data(adata, mask), int(mask.sum()), "top_detected"

    @staticmethod
    def _working_data(adata, columns):
        matrix, mode = normalized_subset(adata, columns)
        work = anndata.AnnData(X=matrix, obs=adata.obs.copy(), var=adata.var.iloc[columns].copy())
        work.uns["scatelier_ranking_input"] = mode
        if "lognorm" in adata.layers:
            work.layers["lognorm"] = matrix
        if "log1p" in adata.uns:
            work.uns["log1p"] = copy.deepcopy(adata.uns["log1p"])
        return work


    def _add_gene_symbols(self, adata: anndata.AnnData, marker_df: pd.DataFrame) -> pd.DataFrame:
        """Attach human-readable gene symbols when var metadata provides them."""
        if "gene_symbol" in marker_df.columns:
            return marker_df
        for column in ("gene_symbols", "gene_symbol", "gene_names", "name", "symbol"):
            if column not in adata.var.columns:
                continue
            mapping = adata.var[column].astype(str).to_dict()
            marker_df["gene_symbol"] = marker_df["names"].astype(str).map(mapping)
            marker_df["display_name"] = marker_df["gene_symbol"].where(
                marker_df["gene_symbol"].notna() & (marker_df["gene_symbol"] != "nan"),
                marker_df["names"],
            )
            return marker_df
        marker_df["display_name"] = marker_df["names"]
        return marker_df

    def _fraction_expressing(self, adata: anndata.AnnData, marker_df: pd.DataFrame, cluster_key: str, layer: str | None = None) -> pd.Series:
        """Return fraction of cells expressing each marker within its cluster."""
        genes = marker_df["names"].astype(str).unique().tolist()
        genes = [gene for gene in genes if gene in adata.var_names]
        if not genes:
            return pd.Series(np.zeros(len(marker_df)), index=marker_df.index)

        gene_index = {gene: i for i, gene in enumerate(genes)}
        expr = adata[:, genes].layers[layer] if layer else adata[:, genes].X
        clusters = adata.obs[cluster_key].astype(str)
        fractions = {}

        for cluster in marker_df["group"].astype(str).unique():
            mask = (clusters == cluster).to_numpy()
            n_cells = int(mask.sum())
            if n_cells == 0:
                continue
            sub = expr[mask, :]
            if sparse.issparse(sub):
                vals = np.asarray((sub > 0).getnnz(axis=0)).ravel() / n_cells
            else:
                vals = np.asarray(sub > 0).mean(axis=0)
            for gene, idx in gene_index.items():
                fractions[(cluster, gene)] = float(vals[idx])

        return marker_df.apply(
            lambda row: fractions.get((str(row["group"]), str(row["names"])), 0.0),
            axis=1,
        )
