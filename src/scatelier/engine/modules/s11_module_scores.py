"""Audited gene-program scoring using Scanpy controls or decoupler AUCell."""

from __future__ import annotations

from typing import Any
import hashlib
from importlib.metadata import version
import json
from pathlib import Path

import anndata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import scanpy as sc
from scipy import sparse

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.plot_text import localize_figure
from scatelier.engine.shared.markers import module_sets, resource_provenance
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.gene_sets import read_gene_sets, resolve_gene_sets


@register
class S11ModuleScores(BaseModule):
    """Functional module scoring for all cells.

    Computes per-cell scores for 14 curated gene modules and visualizes
    their distribution across cell types.
    """

    module_id = "s11_modules"
    name = "Module Scoring"
    description = "Score built-in or custom GMT gene programs with matching evidence"
    category = "annotation"
    dependencies = ["s10_annotation"]

    def required_steps(self, adata=None):
        # Imported normalized objects can be scored before cell-type annotation.
        if adata is not None and ("lognorm" in adata.layers or "log1p" in adata.uns):
            return []
        return list(self.dependencies)

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "score_method": ParamDefinition("score_method", "Scoring Method", "choice", "scanpy", choices=["scanpy", "aucell"]),
            "gene_sets_gmt": ParamDefinition("gene_sets_gmt", "Custom Gene Sets (GMT)", "str", ""),
            "modules": ParamDefinition(
                "modules", "Modules to Score",
                "str", default="all",
                help="Comma-separated module names or 'all'",
            ),
            "celltype_col": ParamDefinition(
                "celltype_col", "Cell Type Column",
                "str", default="cell_type",
                advanced=True,
            ),
            "aucell_top_fraction": ParamDefinition("aucell_top_fraction", "Top Ranked Gene Fraction", "float", .05, .001, .5, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483646, advanced=True),
            "n_bins": ParamDefinition(
                "n_bins", "Control Gene Bins",
                "int", default=25, min=5, max=100,
                help="Number of expression bins for control gene selection",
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
        method = params.get("score_method", "scanpy")
        if getattr(adata, "isbacked", False):
            return StepResult.fail(["Gene-program scoring currently requires in-memory normalized expression; on-demand matrices remain read-only."])
        if method not in {"scanpy", "aucell"}:
            return StepResult.fail([f"Unknown scoring method: {method}"])
        expression_layer = "lognorm" if "lognorm" in adata.layers else "X"
        expression = adata.layers[expression_layer] if expression_layer != "X" else adata.X
        if expression is None or adata.n_obs == 0 or adata.n_vars == 0:
            return StepResult.fail(["Gene-program scoring requires cells and expression features."])
        values = expression.data if sparse.issparse(expression) else np.asarray(expression)
        if not np.isfinite(values).all():
            return StepResult.fail(["Gene-program expression contains non-finite values."])
        gmt = str(params.get("gene_sets_gmt", "") or "").strip()
        try:
            sets = read_gene_sets(gmt) if gmt else module_sets
            requested = str(params.get("modules", "all")).strip()
            names = list(sets) if requested.lower() == "all" else list(dict.fromkeys(name.strip() for name in requested.split(",") if name.strip()))
            if not names or any(name not in sets for name in names):
                raise ValueError("Select existing gene-set names, or 'all'.")
            removed = adata.uns.get("scatelier_filter", {}).get("removed_features")
            selected, coverage = resolve_gene_sets(adata.var, {name: sets[name] for name in names},
                                                   preset=not gmt, removed=removed)
            if not selected:
                directory = Path(ensure_dir(f"{output_dir}/11-module-scores"))
                audit = directory / "gene_set_matching_failure.json"
                audit.write_text(json.dumps({"method": method, "coverage": coverage,
                    "feature_universe": adata.n_vars}, indent=2), encoding="utf-8")
                failure = StepResult.fail(["No gene set has at least three unambiguous matching features. Review gene symbols/IDs and the GMT file."])
                failure.artifacts = {"tables": [str(audit)], "matching_evidence": str(audit)}
                return failure
            work = anndata.AnnData(X=expression, obs=pd.DataFrame(index=adata.obs_names.copy()), var=adata.var.copy())
            scores = self._score(work, selected, method, params, progress)
            scores = scores.reindex(index=adata.obs_names, columns=list(selected))
            if not np.isfinite(scores.to_numpy()).all():
                raise ValueError("Scoring returned missing/non-finite values or changed the cell identity order.")
        except (OSError, ValueError, RuntimeError, KeyError, ImportError, AssertionError) as exc:
            return StepResult.fail([str(exc)])
        directory = Path(ensure_dir(f"{output_dir}/11-module-scores"))
        score_path = directory / "module_scores.csv.gz"
        scores.to_csv(score_path, compression="gzip")
        warnings = []
        for record in coverage:
            if record["scored"] and not record["missing_symbols"] and not record["ambiguous_symbols"]:
                continue
            label = t("Partial match") if record["scored"] else t("Not scored")
            warnings.append(t("{name}: {status} ({matched}/{total} matched; {ambiguous} ambiguous).").format(
                name=record["gene_set"], status=label, matched=record["matched_features"],
                total=record["requested_genes"], ambiguous=len(record["ambiguous_symbols"])))
        if expression_layer == "X":
            warnings.append("Using X because no lognorm layer is available. Verify that X contains normalized, non-regressed expression; scoring does not normalize or change it.")
        if adata.n_vars < 1000:
            warnings.append("This is a small gene panel; AUCell ranks and control-gene scores are conditional on this restricted feature universe.")
        columns = [f"score_{name}" if method == "scanpy" and name in module_sets and not gmt else
                   f"score_{method}_{hashlib.sha256(name.encode()).hexdigest()[:12]}" for name in scores.columns]
        provenance = {"method": method, "expression_layer": expression_layer, "cells": adata.n_obs,
            "feature_universe": adata.n_vars, "parameters": params, "coverage": coverage,
            "score_columns": dict(zip(scores.columns, columns)), "scanpy_version": version("scanpy"),
            "gmt_sha256": hashlib.sha256(Path(gmt).read_bytes()).hexdigest() if gmt else None}
        provenance["resource"] = {"type": "user_GMT", "rights": "not_verified_by_scatelier"} if gmt else resource_provenance("module_sets")
        if not gmt:
            warnings.append(t("Built-in gene sets are exploratory. Review the matching evidence before interpreting scores."))
        if method == "aucell":
            provenance["decoupler_version"] = version("decoupler")
            provenance["n_up"] = max(2, min(adata.n_vars, int(np.ceil(float(params.get("aucell_top_fraction", .05)) * adata.n_vars))))
            provenance["ties"] = "decoupler AUCell implementation; source feature order retained"
        audit = directory / "gene_set_evidence.json"
        audit.write_text(json.dumps(provenance, indent=2), encoding="utf-8")
        tables = [str(score_path), str(audit)]
        figures = self._figures(adata, scores, directory, params.get("celltype_col", "cell_type"), method, tables)
        if not figures:
            warnings.append("No embedding or cell-type summary was available; per-cell scores and matching evidence were saved.")
        if len(selected) > 12:
            warnings.append("Embedding figures are limited to the first 12 gene sets; all scores are retained in the table.")
        for name, column in zip(scores.columns, columns):
            adata.obs[column] = scores[name].to_numpy()
        adata.uns["scatelier_module_scoring"] = {"method": method, "feature_universe": adata.n_vars,
            "set_names": np.asarray(list(selected), dtype=str), "score_columns": np.asarray(columns, dtype=str),
            "evidence_file": str(audit)}
        summary = t("{method}: scored {count}/{total} gene sets. Scores are not probabilities or significance tests.").format(
            method=method, count=len(selected), total=len(names))
        unscored = [record["gene_set"] for record in coverage if not record["scored"]]
        if unscored:
            summary += " " + t("Fewer than three matching features: {names}.").format(names=", ".join(unscored))
        return StepResult.ok(adata=adata, messages=[summary],
            artifacts={"n_modules": len(selected), "modules": list(selected), "figures": figures, "tables": tables,
                       "score_method": method, "set_count": len(names), "unscored_sets": unscored,
                       "filtered_symbols": sorted({g for r in coverage for g in r["removed_by_filter"]}),
                       "absent_symbols": sorted({g for r in coverage for g in r["not_found_before_filter"] or []}),
                       "symbol_updates": {k: v for r in coverage for k, v in r["symbol_updates"].items()},
                       "matching_evidence": str(audit)}, warnings=warnings)

    @staticmethod
    def _score(work, selected, method, params, progress):
        if method == "scanpy":
            scores = pd.DataFrame(index=work.obs_names)
            for i, (name, genes) in enumerate(selected.items()):
                # This scratch AnnData contains only the chosen X and no raw matrix.
                # Both Scanpy APIs write to obs["score"] by default.
                sc.tl.score_genes(work, genes, ctrl_size=min(len(genes), 50),
                    n_bins=int(params.get("n_bins", 25)), random_state=int(params.get("random_seed", 0)))
                scores[name] = work.obs.pop("score").to_numpy()
                if progress:
                    progress.step_progress(int(80 * (i + 1) / len(selected)), f"Scored {name}")
            return scores
        try:
            import decoupler as dc
        except ImportError as exc:
            raise ImportError("AUCell requires decoupler. Install the optional scatelier[programs] dependencies; the method is never silently replaced.") from exc
        fraction = float(params.get("aucell_top_fraction", .05))
        if not np.isfinite(fraction) or not .001 <= fraction <= .5:
            raise ValueError("AUCell top-ranked fraction must be between 0.001 and 0.5.")
        ids = {name: f"set_{i:04d}" for i, name in enumerate(selected)}
        network = pd.DataFrame([(ids[name], gene) for name, genes in selected.items() for gene in genes], columns=["source", "target"])
        from numba import get_num_threads, set_num_threads
        previous_threads = get_num_threads()
        try:
            set_num_threads(min(4, previous_threads))
            dc.mt.aucell(work, network, tmin=3, raw=False, empty=False, bsize=128,
                n_up=max(2, min(work.n_vars, int(np.ceil(fraction * work.n_vars)))))
        finally:
            set_num_threads(previous_threads)
        return work.obsm["score_aucell"].rename(columns={value: key for key, value in ids.items()})

    @staticmethod
    def _figures(adata, scores, directory, celltype_col, method, tables):
        figures = []
        embedding = next((key for key in ("X_umap", "X_umap_harmony", "X_umap_reference", "X_tsne") if key in adata.obsm), None)
        if embedding:
            coords = adata.obsm[embedding]
            for i, name in enumerate(scores.columns[:12]):
                figure, axis = plt.subplots(figsize=(7, 6))
                points = axis.scatter(coords[:, 0], coords[:, 1], c=scores[name], s=3, cmap="viridis", rasterized=True)
                figure.colorbar(points, ax=axis, label=f"{method} score")
                axis.set_title(name)
                axis.set_axis_off()
                localize_figure(figure, titles=False)
                figure.tight_layout()
                path = directory / f"program_{i:03d}.pdf"
                figure.savefig(path)
                plt.close(figure)
                figures.append(str(path))
        if celltype_col in adata.obs:
            means = scores.groupby(adata.obs[celltype_col], observed=True).mean()
            path = directory / "module_scores_by_celltype.csv"
            means.to_csv(path)
            tables.append(str(path))
            if not means.empty:
                display = means.iloc[:50, :20]
                figure, axis = plt.subplots(figsize=(max(7, .5 * len(display.columns) + 3), max(3.5, .3 * len(display) + 1.5)))
                image = axis.imshow(display.to_numpy(), aspect="auto", cmap="viridis")
                axis.set_xticks(range(len(display.columns)), display.columns, rotation=45, ha="right", fontsize=8)
                axis.set_yticks(range(len(display)), display.index, fontsize=8)
                figure.colorbar(image, ax=axis, label=f"Mean {method} score")
                axis.set_title("Gene-program scores by cell type")
                localize_figure(figure)
                figure.tight_layout()
                path = directory / "heatmap_modules.pdf"
                figure.savefig(path)
                plt.close(figure)
                figures.insert(0, str(path))
        return figures
