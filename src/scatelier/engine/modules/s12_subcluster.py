"""S12: Subset-specific clustering and exploratory subtype evidence."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import re
from typing import Any
from uuid import uuid4

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.annotation import score_cell_level, score_cluster_level
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.gene_sets import resolve_gene_sets
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.markers import canonical_markers, sc_subtype_markers, t_cell_markers, myeloid_markers, resource_provenance
from scatelier.engine.shared.scanpy_inputs import compute_neighbors


SUBCLUSTERS_UNS = "scatelier_subclusters"


def _label(value):
    return re.sub(r"[\s_-]+", "", str(value)).casefold()


def _expression_subset(adata, mask):
    selected = adata[mask, :]
    if "counts" in selected.layers:
        matrix, var, source, counts = selected.layers["counts"], selected.var, "counts", True
    elif "lognorm" in selected.layers:
        matrix, var, source, counts = selected.layers["lognorm"], selected.var, "lognorm", False
    elif selected.raw is not None:
        matrix, var, source, counts = selected.raw.X, selected.raw.var, "raw", None
    else:
        matrix, var, source, counts = selected.X, selected.var, "X", None
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix).ravel()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Subclustering requires finite nonnegative counts or log-normalized expression, not scaled residuals.")
    integer_like = np.allclose(values, np.rint(values), rtol=0, atol=1e-6)
    if counts is True and not integer_like:
        raise ValueError("The counts layer contains noninteger values. Check the expression layer before subclustering.")
    if counts is None:
        counts = bool(integer_like)
    data = anndata.AnnData(X=matrix.astype(np.float32, copy=True), obs=selected.obs.copy(), var=var.copy())
    if (np.asarray(data.X.sum(axis=1)).ravel() <= 0).any():
        raise ValueError("Some selected cells have no expression. Review QC/filtering before subclustering.")
    if counts:
        sc.pp.normalize_total(data, target_sum=10000)
        sc.pp.log1p(data)
    data.uns["scatelier_subcluster_preprocessing"] = {"source": source, "normalized_from_counts": counts,
        "expression_scale": "CP10K+log1p" if counts else "preserved nonnegative input scale"}
    return data


def run_subcluster_pipeline(
    adata: anndata.AnnData, subset_mask: np.ndarray, fine_markers: dict[str, list[str]],
    leiden_resolution: float = 0.4, n_hvg: int = 2000, n_pcs: int = 30, n_neighbors: int = 15,
    cluster_key: str = "leiden_sub", output_dir: str = "", random_seed: int = 0,
) -> tuple[anndata.AnnData, dict[str, str]]:
    """Normalize once; fit PCA on subset HVGs, then compute a new graph and UMAP."""
    ad_sub = _expression_subset(adata, subset_mask)
    if ad_sub.n_obs < 30 or ad_sub.n_vars < 3:
        raise ValueError("Subclustering requires at least 30 cells and three features.")
    sc.pp.highly_variable_genes(ad_sub, n_top_genes=min(n_hvg, ad_sub.n_vars), flavor="seurat")
    selected = ad_sub.var["highly_variable"].to_numpy()
    if selected.sum() < 3:
        raise ValueError("Fewer than three variable genes are available for subclustering.")
    # Only the HVG working matrix is scaled/densified; expression and markers stay log-normalized.
    work = anndata.AnnData(X=ad_sub.X[:, selected].copy(), var=ad_sub.var.loc[selected].copy())
    sc.pp.scale(work, max_value=10)
    n_comps = min(n_pcs, work.n_vars - 1, ad_sub.n_obs - 1)
    sc.tl.pca(work, svd_solver="arpack", n_comps=n_comps, random_state=random_seed)
    if not np.isfinite(work.uns["pca"]["variance_ratio"]).all() or np.sum(work.uns["pca"]["variance"]) <= 0:
        raise ValueError("The selected population has no usable expression variation for PCA.")
    ad_sub.obsm["X_pca"] = work.obsm["X_pca"]
    compute_neighbors(ad_sub, n_neighbors=min(n_neighbors, ad_sub.n_obs - 1), n_pcs=n_comps,
                    use_rep="X_pca", random_state=random_seed)
    sc.tl.leiden(ad_sub, resolution=leiden_resolution, flavor="igraph", n_iterations=2,
                 directed=False, random_state=random_seed, key_added=cluster_key)
    sc.tl.umap(ad_sub, min_dist=.3, random_state=random_seed)
    if fine_markers:
        _, evidence = resolve_gene_sets(ad_sub.var, fine_markers, minimum=2)
        ad_sub.uns["scatelier_subtype_coverage"] = json.dumps(evidence)
        mapping, scores = score_cell_level(ad_sub, fine_markers, cluster_key=cluster_key, auto_threshold=False)
        ad_sub.uns["scatelier_subtype_scores"] = scores
    else:
        mapping = {str(label): "Unknown" for label in ad_sub.obs[cluster_key].unique()}
    ad_sub.obs[cluster_key.replace("leiden", "subtype")] = ad_sub.obs[cluster_key].astype(str).map(mapping).fillna("Unknown")
    ad_sub.uns["scatelier_subcluster_preprocessing"].update(n_hvg=int(selected.sum()), n_pcs=n_comps,
        n_neighbors=min(n_neighbors, ad_sub.n_obs - 1), random_seed=random_seed, leiden_resolution=leiden_resolution)
    return ad_sub, mapping


@register
class S16Subcluster(BaseModule):
    module_id = "s12_subcluster"
    name = "Subcluster Analysis"
    description = "Re-cluster a reviewed population with its own HVGs, graph, UMAP and marker evidence"
    category = "subcluster"
    dependencies = ["s10_annotation"]

    LINEAGE_CONFIGS = {
        "SC": {"broad_aliases": ["Schwann Cells", "Schwann", "SC"], "markers": sc_subtype_markers},
        "T_cell": {"broad_aliases": ["T Cells CD4+", "T Cells CD8+", "T Cells", "T/NK", "NK/T", "T_NK"], "markers": t_cell_markers},
        "Myeloid": {"broad_aliases": ["Myeloid", "Monocytes", "Macrophages", "Macrophage_Myeloid", "DCs", "Dendritic", "Neutrophil"], "markers": myeloid_markers},
    }

    def required_steps(self, adata=None):
        if adata is not None and any(column in adata.obs for column in ("cell_type", "scatelier_cell_type", "lineage_final", "annotation")):
            return []
        return self.dependencies

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "annotation_col": ParamDefinition("annotation_col", "Cell Type Column", "str", "cell_type"),
            "lineages": ParamDefinition("lineages", "Population", "str", "SC,T_cell,Myeloid",
                help="Select an exact label or a supported SC/T_cell/Myeloid preset; comma-separated lists and all remain available to scripts."),
            "broad_method": ParamDefinition("broad_method", "Broad Annotation Method", "choice", "existing_annotation",
                choices=["existing_annotation", "score_cell", "score_cluster"], advanced=True),
            "leiden_resolution": ParamDefinition("leiden_resolution", "Leiden Resolution", "float", .4, .05, 3, advanced=True),
            "n_hvg": ParamDefinition("n_hvg", "Number of HVGs", "int", 2000, 500, 10000, advanced=True),
            "n_pcs": ParamDefinition("n_pcs", "Number of PCs", "int", 30, 2, 100, advanced=True),
            "n_neighbors": ParamDefinition("n_neighbors", "Number of Neighbors", "int", 15, 2, 100, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483647, advanced=True),
        }

    def run(self, adata, params: dict[str, Any] = None, output_dir: str = "", progress: ProgressTracker = None) -> StepResult:
        import matplotlib.pyplot as plt
        from scatelier.engine.modules.s09_markers import S09MarkerGenes

        params = params or {}
        if adata is None or getattr(adata, "isbacked", False):
            return StepResult.fail(["Subclustering requires an in-memory dataset; on-demand projects must be loaded in memory first."])
        column = params.get("annotation_col", "cell_type")
        method = params.get("broad_method", "existing_annotation")
        if method not in {"existing_annotation", "score_cell", "score_cluster"}:
            return StepResult.fail([f"Unknown broad annotation method: {method}"])
        if method == "existing_annotation":
            if column not in adata.obs:
                return StepResult.fail([f"Annotation column not found: {column}. Select reviewed labels; no automatic relabeling was performed."])
            labels = adata.obs[column].astype("string").fillna("")
        else:
            if "leiden" not in adata.obs:
                return StepResult.fail(["Broad marker scoring requires a leiden column."])
            if method == "score_cluster":
                mapping = score_cluster_level(adata, canonical_markers)
            else:
                mapping, _ = score_cell_level(adata, canonical_markers, auto_threshold=False)
            labels = adata.obs["leiden"].astype(str).map(mapping).fillna("Unknown")
        requested = params.get("lineages", "SC,T_cell,Myeloid")
        requested = requested if isinstance(requested, list) else [requested] if str(requested) in set(labels) else str(requested).split(",")
        requested = list(dict.fromkeys(str(value).strip() for value in requested if str(value).strip()))
        if requested == ["all"]:
            requested = [value for value in labels.unique() if value and value not in {"Unknown", "Not_in_population"}]
        if not requested:
            return StepResult.fail(["Select a population before subclustering."])
        options = {key: params.get(key, definition.default) for key, definition in self.parameters().items()
                   if key in {"leiden_resolution", "n_hvg", "n_pcs", "n_neighbors", "random_seed"}}
        for key, value in options.items():
            error = self.parameters()[key].validate(value)
            if error:
                return StepResult.fail([error])
        directory = Path(output_dir) / "12-subcluster" / ("run-" + uuid4().hex[:12])
        if progress:
            progress.step_start(100, "Re-clustering selected populations...")
        results, warnings, failures, used = [], [], [], set()
        normalized = labels.map(_label)
        for index, population in enumerate(requested):
            config = self.LINEAGE_CONFIGS.get(population)
            # Presets explicitly group known aliases; exact label requests never use substring matching.
            exact = labels.eq(population)
            accepted = config["broad_aliases"] if config else [population]
            mask = exact.to_numpy(dtype=bool) if exact.any() else normalized.isin({_label(value) for value in accepted}).to_numpy()
            count = int(mask.sum())
            if count < 30:
                warnings.append(f"{population}: only {count} matching cells (minimum 30); not analyzed.")
                continue
            selected_ids = set(adata.obs_names[mask])
            if selected_ids & used:
                return StepResult.fail(["Selected populations overlap. Choose each cell population only once."])
            used.update(selected_ids)
            key = "leiden_sub_" + hashlib.sha256((column + "\n" + population).encode()).hexdigest()[:12]
            folder = directory / key
            folder.mkdir(parents=True, exist_ok=True)
            fine_markers = config["markers"] if config else next((item["markers"] for item in self.LINEAGE_CONFIGS.values()
                if _label(population) in {_label(value) for value in item["broad_aliases"]}), {})
            if progress:
                progress.step_progress(int(index / len(requested) * 85), population)
            try:
                subset, mapping = run_subcluster_pipeline(adata, mask, fine_markers,
                    cluster_key=key, output_dir=str(folder), **options)
                if "X_umap" not in subset.obsm or not np.isfinite(subset.obsm["X_umap"]).all():
                    raise ValueError("The subset analysis did not produce a finite UMAP embedding.")
                marker_result = S09MarkerGenes().run(subset, {"cluster_key": key, "max_marker_genes": int(options["n_hvg"])}, str(folder))
                if not marker_result.success:
                    raise ValueError("Subset marker testing failed: " + "; ".join(marker_result.errors))
                warnings.extend(f"{population}: {warning}" for warning in marker_result.warnings)
                if not fine_markers:
                    warnings.append(f"{population}: no built-in subtype signature; labels remain Unknown for manual review.")
                coverage = json.loads(subset.uns.get("scatelier_subtype_coverage", "[]"))
                (folder / "subtype_gene_coverage.json").write_text(json.dumps(coverage, indent=2), encoding="utf-8")
                (folder / "subtype_resource_provenance.json").write_text(json.dumps({
                    "resource_provenance": resource_provenance(
                        *({"SC": ["sc_subtype_markers"], "T_cell": ["t_cell_markers"], "Myeloid": ["myeloid_markers"]}.get(population, []))
                    ) if config else {"type": "no_builtin_subtype_preset"},
                }, indent=2), encoding="utf-8")
                if fine_markers and coverage and not any(item["scored"] for item in coverage):
                    warnings.append(f"{population}: insufficient unambiguous marker coverage; subtype labels remain Unknown.")
                subtype = key.replace("leiden", "subtype")
                if "scatelier_subtype_scores" in subset.uns:
                    subset.uns["scatelier_subtype_scores"].to_csv(folder / "subtype_scores.csv", index_label="cell_id")
                subset.obs[[key, subtype]].to_csv(folder / "cell_assignments.csv", index_label="cell_id")
                composition = subset.obs[subtype].value_counts().rename_axis("subtype").reset_index(name="n_cells")
                composition["pct"] = composition.n_cells / subset.n_obs * 100
                composition.to_csv(folder / "composition.csv", index=False)
                pd.DataFrame(subset.obsm["X_umap"], index=subset.obs_names, columns=["UMAP1", "UMAP2"]).to_csv(folder / "umap.csv", index_label="cell_id")
                sc.pl.umap(subset, color=key, title=f"{population}: subclusters", show=False)
                figure = plt.gcf()
                try:
                    figure.savefig(folder / "umap_subclusters.pdf", bbox_inches="tight")
                finally:
                    plt.close(figure)
                results.append({"population": population, "key": key, "subset": subset, "mapping": mapping,
                    "mask": mask, "folder": folder, "markers": marker_result})
            except Exception as exc:
                failures.append(f"{population}: {exc}")
        if not results:
            if failures:
                return StepResult.fail(["No population completed subclustering.", *failures], warnings=warnings)
            return StepResult(success=True, status="skipped", adata=adata, data_changed=False,
                              warnings=warnings, messages=["No population met the subclustering requirements."])
        if any(self.LINEAGE_CONFIGS.get(item["population"]) for item in results):
            warnings.append(t("Built-in marker presets are exploratory, not validated reference labels; review marker evidence before scientific use."))
        # Copy mutable metadata, sharing unchanged expression/raw matrices with the input.
        result_data = anndata.AnnData(X=adata.X, obs=adata.obs.copy(), var=adata.var.copy(),
            layers=dict(adata.layers), raw=adata.raw, obsm=dict(adata.obsm), varm=dict(adata.varm),
            obsp=dict(adata.obsp), varp=dict(adata.varp), uns=copy.deepcopy(adata.uns))
        old = result_data.uns.pop(SUBCLUSTERS_UNS, {})
        for key, record in old.items():
            for field in (key, key.replace("leiden", "subtype"), "scatelier_cell_type__" + key):
                result_data.obs.drop(columns=field, inplace=True, errors="ignore")
            result_data.obsm.pop(record.get("embedding_key", ""), None)
            result_data.uns.pop("scatelier_interactive_annotation__" + key, None)
        result_data.obs["cell_type_fine"] = labels.astype(str).to_numpy()
        records, tables, figures = {}, [], []
        for result in results:
            key, subset, folder = result["key"], result["subset"], result["folder"]
            subtype, embedding = key.replace("leiden", "subtype"), "X_umap_" + key
            result_data.obs[key] = pd.Series(index=result_data.obs_names, dtype=object)
            result_data.obs[subtype] = "Not_in_population"
            result_data.obs.loc[subset.obs_names, key] = subset.obs[key].astype(str).to_numpy()
            result_data.obs.loc[subset.obs_names, subtype] = subset.obs[subtype].astype(str).to_numpy()
            result_data.obs.loc[subset.obs_names, "cell_type_fine"] = subset.obs[subtype].astype(str).to_numpy()
            coords = np.full((result_data.n_obs, 2), np.nan, dtype=np.float32)
            coords[result["mask"]] = subset.obsm["X_umap"][:, :2]
            result_data.obsm[embedding] = coords
            record = {"population": result["population"], "annotation_col": column, "broad_method": method,
                "cluster_key": key, "embedding_key": embedding, "cells": subset.n_obs,
                "basis": cluster_basis(result_data, key), "parameters": options,
                "preprocessing": subset.uns.get("scatelier_subcluster_preprocessing", {}),
                "marker_basis": subset.uns.get("scatelier_marker_basis", {}),
                "marker_top": subset.uns.get("scatelier_marker_top", pd.DataFrame()),
                "label_scope": "Exploratory marker scores, not validated biological identities"}
            records[key] = record
            (folder / "provenance.json").write_text(json.dumps({field: value for field, value in record.items() if field != "marker_top"}, indent=2), encoding="utf-8")
            tables.extend(str(path) for path in sorted(folder.glob("*.csv")))
            tables.append(str(folder / "provenance.json"))
            tables.append(str(folder / "subtype_gene_coverage.json"))
            tables.append(str(folder / "subtype_resource_provenance.json"))
            tables.extend(str(path) for path in sorted((folder / "09-markers").glob("*")) if path.is_file())
            figures.append(str(folder / "umap_subclusters.pdf"))
        result_data.uns[SUBCLUSTERS_UNS] = records
        warnings.extend(failures)
        if progress:
            progress.step_complete(f"Subclustered {len(records)} population(s)")
        return StepResult.ok(adata=result_data, warnings=warnings,
            messages=[t("Subclustered {count} population(s).").format(count=len(records)),
                      t("Candidate subtype labels require marker review. Global labels and embedding were preserved.")],
            artifacts={"lineages": [item["population"] for item in records.values()], "figures": figures, "tables": tables,
                       "population_keys": {key: item["population"] for key, item in records.items()}},
            metrics={"populations_completed": len(records), "populations_failed": len(failures), "cells_subclustered": sum(item["cells"] for item in records.values())})
