"""S08: Leiden clustering and UMAP embedding."""

import hashlib
from importlib.metadata import version
import json
from pathlib import Path
from typing import Any

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from scipy import sparse
from sklearn import config_context

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.scanpy_inputs import compute_neighbors
from scatelier.engine.shared.expression import normalized_subset
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.plot_text import localize_figure
from scatelier.engine.shared.samples import missing_labels
from scatelier.engine.shared.utils import ensure_dir, validate_fuzzy_graph


_EXACT_MAX_CELLS = 20_000


def _single_capture(data):
    """Do not infer a single library just because one file was loaded."""
    keys = {"sample", data.uns.get("scatelier_doublets", {}).get("batch_key", "sample"),
            data.uns.get("scatelier_qc", {}).get("batch_key", "sample")}
    keys.update(k for k in ("library", "library_id", "capture", "batch") if k in data.obs)
    return all(k in data.obs and data.obs[k].nunique() == 1 and not missing_labels(data.obs[k]).any()
               for k in keys)


def _fit_pca(adata, selected, n_comps, seed):
    """Keep precision through the solver, without copying unrelated layers or raw."""
    matrix, source = normalized_subset(adata, selected, current=True)
    work = anndata.AnnData(matrix.astype(np.float64, copy=False))
    sc.tl.pca(work, n_comps=n_comps, random_state=seed, svd_solver="arpack", dtype="float64")
    adata.obsm["X_pca"] = work.obsm["X_pca"]
    loadings = np.zeros((adata.n_vars, n_comps), dtype=work.varm["PCs"].dtype)
    loadings[selected] = work.varm["PCs"]
    adata.varm["PCs"] = loadings
    adata.uns["pca"] = work.uns["pca"]
    if "highly_variable" in adata.var:
        params = adata.uns["pca"]["params"]
        params["mask_var"] = "highly_variable"
        if "use_highly_variable" in params:
            params["use_highly_variable"] = True
    return source


def _graph_digests(graph):
    """Differentiate changes in edges from changes only in their weights."""
    matrix = sparse.csr_matrix(graph, copy=True)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    digest = hashlib.sha256()
    for values in (matrix.shape, matrix.indptr, matrix.indices):
        digest.update(np.asarray(values, dtype="<i8").tobytes())
    edges = digest.hexdigest()
    digest.update(matrix.data.astype("<f8", copy=False).tobytes())
    return {"edges_sha256": edges, "weighted_graph_sha256": digest.hexdigest()}


def _partition_digest(labels):
    # Use first occurrence rather than arbitrary Leiden numbers for a fixed cell order.
    _, first, inverse = np.unique(np.asarray(labels, dtype=str), return_index=True, return_inverse=True)
    return hashlib.sha256(first[inverse].astype("<i8").tobytes()).hexdigest()


@register
class S08ClusteringUMAP(BaseModule):
    module_id = "s08_clustering"
    name = "Clustering + UMAP"
    description = "Neighborhood graph, Leiden clustering, and UMAP embedding"
    category = "clustering"
    dependencies = ["s07_batch"]

    def required_steps(self, adata=None):
        if getattr(adata, "isbacked", False):
            return ["s01_load"]
        if adata is not None:
            info = adata.uns.get("scatelier_batch", {})
            if "correction_performed" in info and not bool(info["correction_performed"]):
                return ["s05_normalize"]
            if not info and _single_capture(adata):
                return ["s05_normalize"]
        return list(self.dependencies)

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "reference_cells": ParamDefinition("reference_cells", "Reference Cells", "int", 30000, min=1000, max=100000, advanced=True),
            "reference_hvgs": ParamDefinition("reference_hvgs", "Reference Variable Genes", "int", 2000, min=200, max=4000, advanced=True),
            "reference_min_genes": ParamDefinition("reference_min_genes", "Reference Min Genes", "int", 200, min=0, max=10000, advanced=True),
            "reference_max_mt": ParamDefinition("reference_max_mt", "Reference Max MT Percent", "float", 20., min=0., max=100., advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, min=0, max=2147483647, advanced=True),
            "n_neighbors": ParamDefinition(
                key="n_neighbors", label="N Neighbors",
                type="int", default=15, min=5, max=100,
            ),
            "n_pcs": ParamDefinition(
                key="n_pcs", label="N PCs for Graph",
                type="int", default=30, min=10, max=100,
            ),
            "leiden_resolution": ParamDefinition(
                key="leiden_resolution", label="Leiden Resolution",
                type="float", default=0.5, min=0.1, max=3.0,
                help="Higher values → more clusters",
            ),
            "umap_min_dist": ParamDefinition(
                key="umap_min_dist", label="UMAP Min Distance",
                type="float", default=0.3, min=0.0, max=1.0,
                advanced=True,
            ),
            "umap_spread": ParamDefinition(
                key="umap_spread", label="UMAP Spread",
                type="float", default=1.0, min=0.5, max=5.0,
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
        if getattr(adata, "isbacked", False):
            from scatelier.engine.scalable import run_scalable
            return run_scalable(adata, params, output_dir, progress)
        n_neighbors = params.get("n_neighbors", 15)
        n_pcs = params.get("n_pcs", 30)
        leiden_res = params.get("leiden_resolution", 0.5)
        umap_min_dist = params.get("umap_min_dist", 0.3)
        umap_spread = params.get("umap_spread", 1.0)
        random_seed = int(params.get("random_seed", 0))
        warnings = []

        if progress:
            progress.step_start(100, "Building neighborhood graph...")

        batch_info = dict(adata.uns.get("scatelier_batch", {}) or {})
        corrected = bool(batch_info.get("correction_performed", False))
        method = str(batch_info.get("batch_method", ""))
        reuse_bbknn = (
            corrected
            and "BBKNN" in method
            and "neighbors" in adata.uns
            and "connectivities" in adata.obsp
        )
        if reuse_bbknn:
            try:
                validate_fuzzy_graph(adata.obsp["connectivities"], adata.n_obs, "Stored BBKNN graph")
            except ValueError as exc:
                return StepResult.fail([f"{exc} Rerun Batch Correction with the validated search backend before clustering; do not reuse old Annoy results."])

        # Harmony exposes a corrected embedding. BBKNN instead supplies the
        # graph itself, so rebuilding neighbors here would discard correction.
        reuse_harmony = (
            corrected
            and "Harmony" in method
            and "X_harmony" in adata.obsm
        )
        if corrected and not (reuse_bbknn or reuse_harmony):
            return StepResult.fail([t("The saved batch-corrected representation or graph is missing. Rerun Batch Correction; uncorrected PCA was not substituted.")])
        use_rep = "X_harmony" if reuse_harmony else "X_pca"
        provenance = {
            "seed": random_seed, "resolution": float(leiden_res), "iterations": 2,
            "umap_min_dist": float(umap_min_dist), "umap_spread": float(umap_spread),
            "representation": "BBKNN" if reuse_bbknn else use_rep,
            "search": "reused" if reuse_bbknn else "scanpy_auto",
            "cell_order_sha256": hashlib.sha256(json.dumps(adata.obs_names.tolist()).encode()).hexdigest(),
            "versions": {k: version(k) for k in ("scanpy", "numpy", "scipy", "scikit-learn", "igraph", "pynndescent")},
        }
        if not batch_info and _single_capture(adata):
            provenance["single_capture"] = True
        if corrected and batch_info.get("features_sha256"):
            provenance["features_sha256"] = str(batch_info["features_sha256"])
        if not reuse_bbknn:
            if not reuse_harmony:
                # Uncorrected PCA must reflect the current expression/HVGs,
                # including a changed PC count or cell-cycle regression.
                selected = (adata.var["highly_variable"].to_numpy(dtype=bool) if "highly_variable" in adata.var
                            else np.ones(adata.n_vars, dtype=bool))
                n_comps = min(int(n_pcs), adata.n_obs - 1, int(selected.sum()) - 1)
                if n_comps < 1:
                    return StepResult.fail([t("Clustering requires at least two cells and two selected variable genes.")])
                provenance["pca_input"] = _fit_pca(adata, selected, n_comps, random_seed)
                genes = adata.var_names[selected].tolist()
                provenance["features_sha256"] = hashlib.sha256(json.dumps(genes).encode()).hexdigest()
            rep_dims = adata.obsm[use_rep].shape[1]
            if not np.isfinite(np.asarray(adata.obsm[use_rep])).all():
                return StepResult.fail([t("{representation} contains non-finite values. Rerun preprocessing or batch correction.").format(representation=use_rep)])
            if int(n_pcs) > rep_dims:
                warnings.append(t("Requested {requested} PCs; using {available} available dimensions from {representation}.").format(requested=n_pcs, available=rep_dims, representation=use_rep))
            # Exact Euclidean search avoids approximate index sensitivity for
            # moderate libraries. Retain Scanpy's scalable backend for large ones.
            options = {}
            if adata.n_obs <= _EXACT_MAX_CELLS:
                options["transformer"] = "sklearn"
                provenance["search"] = "sklearn_exact"
            dims = min(int(n_pcs), rep_dims)
            neighbors = min(int(n_neighbors), max(2, adata.n_obs - 1))
            coordinates = adata.obsm[use_rep][:, :dims]
            provenance.update(n_pcs=dims, n_neighbors=neighbors, jobs=1, dtype=str(coordinates.dtype),
                              coordinates_sha256=hashlib.sha256(coordinates.tobytes()).hexdigest())
            with config_context(working_memory=128):
                compute_neighbors(adata, n_neighbors=neighbors, n_pcs=dims, random_state=random_seed,
                                  use_rep=use_rep, **options)
        if progress:
            graph_label = "BBKNN graph reused" if reuse_bbknn else f"Graph built from {use_rep}"
            progress.step_progress(30, graph_label)

        # Leiden clustering
        sc.tl.leiden(
            adata,
            resolution=leiden_res,
            flavor="igraph",
            n_iterations=2,
            directed=False,
            random_state=random_seed,
        )
        n_clusters = adata.obs["leiden"].nunique()
        if "connectivities" in adata.obsp:
            provenance.update(_graph_digests(adata.obsp["connectivities"]))
            adata.uns.setdefault("leiden", {})["scatelier_basis"] = {
                "cells": cluster_basis(adata, "leiden")["sha256"],
                "graph": provenance["weighted_graph_sha256"], "resolution": float(leiden_res),
                **{k: provenance[k] for k in ("representation", "n_pcs", "coordinates_sha256") if k in provenance},
            }
        provenance["partition_sha256"] = _partition_digest(adata.obs["leiden"])
        if progress:
            progress.step_progress(50, f"Leiden: {n_clusters} clusters")

        # UMAP
        sc.tl.umap(adata, min_dist=umap_min_dist, spread=umap_spread, random_state=random_seed)
        if progress:
            progress.step_progress(80, "UMAP computed")

        # UMAP plot by cluster
        integration_dir = ensure_dir(f"{output_dir}/02-integration")
        audit = Path(integration_dir) / "clustering_provenance.json"
        audit.write_text(json.dumps(provenance, indent=2), encoding="utf-8")
        figures = []
        sc.pl.umap(adata, color="leiden", title=f"Leiden (r={leiden_res})", show=False)
        plt.savefig(f"{integration_dir}/UMAP_Clusters.pdf", bbox_inches="tight")
        plt.close()
        figures.append("UMAP_Clusters.pdf")

        # UMAP by sample
        if "sample" in adata.obs.columns and adata.obs["sample"].nunique() <= 12:
            sc.pl.umap(adata, color="sample", title="UMAP by Sample", show=False)
            localize_figure(plt.gcf())
            plt.savefig(f"{integration_dir}/UMAP_Sample.pdf", bbox_inches="tight")
            plt.close()
            figures.append("UMAP_Sample.pdf")

        cluster_sizes = dict(adata.obs["leiden"].value_counts())

        if progress:
            progress.step_complete(
                f"Clustering: {n_clusters} clusters, "
                f"range {min(cluster_sizes.values())}-{max(cluster_sizes.values())} cells"
            )

        return StepResult.ok(
            adata=adata,
            warnings=warnings,
            messages=[f"Leiden (r={leiden_res}): {n_clusters} clusters"],
            artifacts={
                "n_clusters": n_clusters,
                "resolution": leiden_res,
                "neighbor_graph": "BBKNN" if reuse_bbknn else use_rep,
                "clustering_json": str(audit),
                "clustering": provenance,
                "neighbor_search": provenance["search"],
                "cluster_sizes": {str(k): int(v) for k, v in cluster_sizes.items()},
                "figures": figures,
            },
        )
