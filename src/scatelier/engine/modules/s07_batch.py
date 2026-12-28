"""Scanpy preprocessing with installed Harmony or BBKNN integration backends."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any
from importlib.metadata import version

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.utils import ensure_dir, validate_fuzzy_graph
from scatelier.engine.shared.scanpy_inputs import compute_neighbors


def _pca_working_view(adata, hvg_number: int, n_pcs: int, random_seed=0):
    """Build PCA/UMAP on HVGs while preserving the full expression matrix."""
    expression = adata.layers["lognorm"] if "lognorm" in adata.layers else adata.X
    work = anndata.AnnData(X=expression, obs=adata.obs.copy(), var=adata.var.copy())
    if "lognorm" not in adata.layers and "log1p" not in adata.uns:
        work.X = work.X.copy()
        sc.pp.normalize_total(work, target_sum=1e4)
        sc.pp.log1p(work)

    sc.pp.highly_variable_genes(work, n_top_genes=hvg_number, flavor="seurat")
    if "highly_variable" in work.var:
        adata.var["highly_variable"] = work.var["highly_variable"].values
        if "highly_variable_score" in work.var:
            adata.var["highly_variable_score"] = work.var["highly_variable_score"].values
        if "highly_variable_rank" in work.var:
            adata.var["highly_variable_rank"] = work.var["highly_variable_rank"].values

    hvg_mask = np.asarray(work.var.get("highly_variable", np.ones(work.n_vars, dtype=bool))).astype(bool)
    if hvg_mask.sum() == 0:
        hvg_mask = np.ones(work.n_vars, dtype=bool)
    work = work[:, hvg_mask].copy()
    if "regressed" in adata.layers:
        work.X = adata.layers["regressed"][:, hvg_mask].copy()
    sc.pp.scale(work, max_value=10)
    n_comps = min(n_pcs, max(1, work.n_vars - 1), max(1, work.n_obs - 1))
    sc.tl.pca(work, n_comps=n_comps, svd_solver="arpack", random_state=random_seed)
    adata.obsm["X_pca"] = work.obsm["X_pca"].copy()
    if "pca" in work.uns:
        adata.uns["pca"] = work.uns["pca"]
    return work, n_comps


@register
class S07BatchCorrection(BaseModule):
    """Batch correction via Harmony or BBKNN integration.

    """

    module_id = "s07_batch"
    name = "Batch Correction"
    description = "Remove batch effects via Harmony or BBKNN integration"
    category = "integration"
    dependencies = ["s05_normalize"]
    optional_dependencies = ["s06_cell_cycle"]

    def required_steps(self, adata=None):
        if adata is not None and ("lognorm" in adata.layers or "log1p" in adata.uns):
            return []
        return list(self.dependencies)

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "batch_method": ParamDefinition(
                "batch_method", "Batch Correction Method",
                "choice", "Harmony",
                choices=["Harmony", "BBKNN"],
            ),
            "batch_key": ParamDefinition(
                "batch_key", "Batch Key",
                "str", "sample",
                help="Column in obs to correct (e.g. 'sample', 'patient')",
            ),
            "batch_enabled": ParamDefinition(
                "batch_enabled", "Enable Batch Correction",
                "bool", True,
                help="Disable for single-batch datasets",
            ),
            "hvg_number": ParamDefinition(
                "hvg_number", "Number of HVGs",
                "int", 3000, 500, 10000,
                help="HVGs for integration feature selection",
                advanced=True,
            ),
            "n_pcs": ParamDefinition(
                "n_pcs", "Number of PCs",
                "int", 30, 10, 100,
                advanced=True,
            ),
            "dims": ParamDefinition(
                "dims", "Dimensions to use",
                "str", "1:30",
                help="R-style range: '1:30'",
                advanced=True,
            ),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483646, advanced=True),
        }

    def run(
        self,
        adata: anndata.AnnData,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        params = params or {}
        batch_method = params.get("batch_method", "Harmony")
        batch_key = params.get("batch_key", "sample")
        batch_enabled = params.get("batch_enabled", True)
        hvg_number = params.get("hvg_number", 3000)
        n_pcs = params.get("n_pcs", 30)
        dims_str = params.get("dims", "1:30")
        random_seed = int(params.get("random_seed", 0))

        if adata is None or adata.n_obs < 3 or adata.n_vars < 3:
            return StepResult.fail(["Batch correction needs at least 3 cells and 3 genes."])

        try:
            start, stop = (int(part) for part in str(dims_str).split(":"))
            if not 1 <= start <= stop:
                raise ValueError
        except (ValueError, TypeError):
            return StepResult.fail(["Dimensions must be an ascending one-based range, such as 1:30."])

        batch_dir = ensure_dir(f"{output_dir}/07-batch")
        all_figures = []

        warnings = []

        if progress:
            progress.step_start(100, "Running batch correction...")

        # ---- Determine if batch correction is needed ----
        if batch_enabled and batch_key not in adata.obs.columns:
            available = ", ".join(map(str, adata.obs.columns[:20])) or "none"
            return StepResult.fail([
                f"Batch column '{batch_key}' was not found. Available metadata columns: {available}"
            ])
        if batch_enabled and (adata.obs[batch_key].isna().any() or adata.obs[batch_key].astype(str).str.strip().eq("").any()):
            return StepResult.fail(["Every cell needs a nonempty batch label before correction."])
        if batch_method not in {"Harmony", "BBKNN"}:
            return StepResult.fail([f"Unknown batch method: {batch_method}"])

        from scatelier.engine.shared.samples import missing_labels
        if batch_enabled and batch_key in adata.obs and missing_labels(adata.obs[batch_key]).any():
            return StepResult.fail([t("Missing library IDs in {column}. Choose a complete column.").format(column=batch_key)])
        n_batches = adata.obs[batch_key].nunique() if batch_key in adata.obs.columns else 1
        if not batch_enabled:
            status = "skipped"
            message = t("Batch correction is turned off.")
            correction_performed = False
        elif n_batches <= 1:
            status = "pass_through"
            message = t("Only one batch. No batch correction is needed.")
            correction_performed = False
        else:
            status = "enabled"
            message = f"Running {batch_method} on {n_batches} batches ({batch_key})"
            correction_performed = True

        if not correction_performed:
            work = adata.copy()
            for key in ("X_harmony", "X_pca_batch", "X_umap", "X_tsne"):
                work.obsm.pop(key, None)
            work.uns.pop("neighbors", None)
            for key in ("connectivities", "distances", "scatelier_uncorrected_connectivities"):
                work.obsp.pop(key, None)
            config = {"batch_enabled": batch_enabled, "batch_status": status,
                      "correction_performed": False, "batch_key": batch_key,
                      "batch_method": batch_method, "batch_message": message,
                      "n_batches": int(n_batches), "random_seed": random_seed,
                      "backend_version": "", "neighbor_search_backend": "not_run"}
            work.uns["scatelier_batch"] = config
            filename = str(Path(batch_dir) / "batch_config.json")
            with open(filename, "w") as handle:
                json.dump(config, handle, indent=2)
            if progress:
                progress.step_complete(message)
            return StepResult(status="skipped", adata=work,
                              messages=[message, t("Continue with Cluster & Embed.")],
                              artifacts={**config, "figures": [], "tables": [filename]})

        print(f"  Batch status: {status} — {message}")

        # ---- Before correction UMAP ----
        if progress and correction_performed:
            progress.step_progress(10, "Generating pre-correction preview...")

        # HVG + PCA + UMAP for "before" visualization. Keep the full matrix in
        # adata and run dense operations only on HVGs.
        adata_before = adata.copy()
        adata_before.obsm.pop("X_harmony", None)
        plot_before, n_comps = _pca_working_view(adata_before, hvg_number, n_pcs, random_seed)
        dims_range = list(range(start - 1, min(stop, n_comps)))
        if not dims_range:
            return StepResult.fail([f"The requested dimensions start at {start}, but only {n_comps} PCs are available."])
        if stop > n_comps:
            warnings.append(f"Requested dimension {stop} was clamped to {n_comps} available PCs.")
        adata_before.obsm["X_pca_batch"] = adata_before.obsm["X_pca"][:, dims_range].copy()
        plot_before.obsm["X_pca_batch"] = adata_before.obsm["X_pca_batch"]
        compute_neighbors(plot_before, use_rep="X_pca_batch", n_pcs=len(dims_range), random_state=random_seed)
        sc.tl.umap(plot_before, random_state=random_seed)
        adata_before.obsm["X_umap"] = plot_before.obsm["X_umap"].copy()
        adata_before.uns["neighbors"] = plot_before.uns.get("neighbors", {})
        if "connectivities" in plot_before.obsp:
            adata_before.obsp["connectivities"] = plot_before.obsp["connectivities"].copy()
            adata_before.obsp["scatelier_uncorrected_connectivities"] = plot_before.obsp["connectivities"].copy()
        if "distances" in plot_before.obsp:
            adata_before.obsp["distances"] = plot_before.obsp["distances"].copy()

        # Plot "before"
        for i, color_by in enumerate(dict.fromkeys(c for c in [batch_key, "group"] if c in adata_before.obs.columns)):
            sc.pl.umap(plot_before, color=color_by,
                       title=f"Before Batch Correction ({color_by})", show=False)
            fig = plt.gcf()
            filename = str(Path(batch_dir) / f"batch_before_{i:02d}.pdf")
            fig.savefig(filename, bbox_inches="tight")
            plt.close()
            all_figures.append(filename)

        # ---- Run batch correction ----
        if correction_performed:
            if progress:
                progress.step_progress(50, f"Running {batch_method}...")

            try:
                if "Harmony" in batch_method:
                    adata = self._run_harmony(adata_before, batch_key, hvg_number, n_pcs, dims_range, random_seed)
                elif "BBKNN" in batch_method:
                    adata = self._run_bbknn(adata_before, batch_key, hvg_number, n_pcs, dims_range, random_seed)
                else:
                    return StepResult.fail([f"Unknown batch method: {batch_method}"])
            except RuntimeError as e:
                warnings.append(str(e))
                status = "correction_failed"
                correction_performed = False
                message = f"{batch_method} skipped: {e}"
                adata = adata_before
            except (ValueError, TypeError) as exc:
                return StepResult.fail([f"{batch_method} failed: {exc}"])

            # Plot "after" only when correction actually completed.
            if correction_performed:
                plot_method = batch_method.replace(" (推荐)", "")
                for i, color_by in enumerate(dict.fromkeys(c for c in [batch_key, "group"] if c in adata.obs.columns)):
                    sc.pl.umap(adata, color=color_by,
                               title=f"After {plot_method} ({color_by})", show=False)
                    fig = plt.gcf()
                    filename = str(Path(batch_dir) / f"batch_after_{i:02d}.pdf")
                    fig.savefig(filename, bbox_inches="tight")
                    plt.close()
                    all_figures.append(filename)
        else:
            # Pass-through: use before adata as-is
            adata = adata_before

        # ---- Save config ----
        config = {
            "batch_enabled": batch_enabled,
            "batch_status": status,
            "correction_performed": correction_performed,
            "batch_key": batch_key,
            "batch_method": batch_method,
            "batch_message": message,
            "n_batches": int(n_batches),
            "before_rep": "X_pca_batch",
            "before_graph": "scatelier_uncorrected_connectivities",
            "dimensions_used": dims_range,
            "integration_features": int(plot_before.n_vars),
            "features_sha256": hashlib.sha256(json.dumps(plot_before.var_names.tolist()).encode()).hexdigest(),
            "random_seed": random_seed,
            "backend_version": version("harmonypy" if batch_method == "Harmony" else "bbknn") if correction_performed else "",
            "neighbor_search_backend": adata.uns.get("neighbors", {}).get("params", {}).get("bbknn", {}).get("computation", "scanpy"),
        }
        adata.uns["scatelier_batch"] = config
        with open(f"{batch_dir}/batch_config.json", "w") as f:
            json.dump(config, f, indent=2)
        import pandas as pd
        tables = [str(Path(batch_dir) / "batch_config.json")]
        for phase, coordinates in (("before", plot_before.obsm["X_umap"]), ("after", adata.obsm["X_umap"])):
            filename = str(Path(batch_dir) / f"umap_{phase}.csv")
            pd.DataFrame(coordinates, index=adata.obs_names, columns=["UMAP1", "UMAP2"]).to_csv(filename)
            tables.append(filename)

        if progress:
            progress.step_complete(message)

        return StepResult.ok(
            adata=adata,
            messages=[message],
            warnings=warnings,
            artifacts={**config, "figures": all_figures, "tables": tables},
        )

    # ---- Harmony ----
    def _run_harmony(
        self, adata, batch_key: str, hvg_number: int, n_pcs: int, dims_range: list, random_seed=0
    ):
        """Run the installed Harmony backend on the selected PCA dimensions."""
        try:
            import harmonypy
        except ImportError as exc:
            raise RuntimeError("Harmony requires harmonypy. Install with: pip install harmonypy") from exc

        # Run Harmony
        import inspect
        options = {"ncores": 4} if "ncores" in inspect.signature(harmonypy.run_harmony).parameters else {}
        ho = harmonypy.run_harmony(
            adata.obsm["X_pca_batch"],
            adata.obs,
            batch_key,
            max_iter_harmony=10,
            random_state=random_seed,
            **options,
        )
        z_corr = np.asarray(ho.Z_corr)
        if z_corr.shape[0] == adata.n_obs:
            x_harmony = z_corr
        elif z_corr.ndim == 2 and z_corr.shape[1] == adata.n_obs:
            x_harmony = z_corr.T
        else:
            raise RuntimeError(
                f"Harmony returned unexpected shape {z_corr.shape}; expected cells x PCs for {adata.n_obs} cells."
            )
        adata.obsm["X_harmony"] = x_harmony

        # UMAP on harmony
        compute_neighbors(adata, n_pcs=len(dims_range), use_rep="X_harmony", random_state=random_seed)
        sc.tl.umap(adata, random_state=random_seed)

        return adata

    # ---- BBKNN ----
    def _run_bbknn(
        self, adata, batch_key: str, hvg_number: int, n_pcs: int, dims_range: list, random_seed=0
    ):
        """Build a batch-balanced neighborhood graph with BBKNN."""
        try:
            import bbknn
        except ImportError as exc:
            raise RuntimeError("BBKNN requires bbknn. Install with: pip install bbknn") from exc

        # Annoy can silently return one neighbor on some macOS/Python builds.
        # Use established BBKNN alternatives, not a replacement graph algorithm.
        computation = "cKDTree" if adata.n_obs <= 50000 else "pynndescent"
        bbknn.bbknn(adata, batch_key=batch_key, n_pcs=len(dims_range), use_rep="X_pca_batch",
                    computation=computation, pynndescent_random_state=random_seed)
        graph = adata.obsp.get("connectivities")
        validate_fuzzy_graph(graph, adata.n_obs, "BBKNN")
        sc.tl.umap(adata, random_state=random_seed)

        return adata
