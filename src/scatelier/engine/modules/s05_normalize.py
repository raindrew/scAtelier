"""S05: Normalization and HVG selection."""

from typing import Any

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.plot_text import localize_figure


@register
class S05NormalizeHVG(BaseModule):
    module_id = "s05_normalize"
    name = "Normalization + HVG"
    description = "Library-size normalization, log1p, and highly variable gene selection"
    category = "preprocessing"
    dependencies = ["s04_filter"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "target_sum": ParamDefinition(
                key="target_sum", label="Target Sum (CP10K)",
                type="float", default=1e4, min=1000, max=1e6,
                help="Normalize each cell to this total count",
            ),
            "n_hvg": ParamDefinition(
                key="n_hvg", label="Number of HVGs",
                type="int", default=2000, min=500, max=10000,
                help="Number of highly variable genes to select",
            ),
            "hvg_flavor": ParamDefinition(
                key="hvg_flavor", label="HVG Method",
                type="choice", default="seurat", choices=["seurat", "seurat_v3", "cell_ranger"],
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
        target_sum = params.get("target_sum", 1e4)
        n_hvg = params.get("n_hvg", 2000)
        hvg_flavor = params.get("hvg_flavor", "seurat")

        if progress:
            progress.step_start(100, "Normalizing and selecting HVGs...")

        # Restore the immutable count layer when this step is rerun.
        if "counts" in adata.layers:
            adata.X = adata.layers["counts"].copy()
        elif adata.raw is not None and list(adata.raw.var_names) == list(adata.var_names):
            adata.X = adata.raw.X.copy()
        if "regressed" in adata.layers:
            del adata.layers["regressed"]

        # Save raw counts in both standard AnnData locations.
        adata.layers["counts"] = adata.X.copy()
        adata.raw = anndata.AnnData(X=adata.X.copy(), var=adata.var.copy(), obs=adata.obs.iloc[:, :0].copy())

        # Normalize
        sc.pp.normalize_total(adata, target_sum=target_sum)
        if progress:
            progress.step_progress(33, "Normalized")

        # Log-transform
        adata.uns.pop("log1p", None)
        sc.pp.log1p(adata)
        adata.layers["lognorm"] = adata.X.copy()
        if progress:
            progress.step_progress(50, "Log-transformed")

        # HVG selection
        hvg_kwargs = {
            "n_top_genes": min(int(n_hvg), adata.n_vars),
            "flavor": hvg_flavor,
        }
        if hvg_flavor == "seurat_v3":
            hvg_kwargs["layer"] = "counts"
        sc.pp.highly_variable_genes(adata, **hvg_kwargs)
        adata.uns["scatelier_normalization"] = {"target_sum": target_sum, "hvg_flavor": hvg_flavor}

        n_hvg_selected = adata.var.highly_variable.sum()

        # HVG plot
        sc.pl.highly_variable_genes(adata, show=False)
        fig_path = f"{ensure_dir(f'{output_dir}/01-qc')}/HVG_Selection.pdf"
        localize_figure(plt.gcf(), legends=True)
        plt.savefig(fig_path, bbox_inches="tight")
        plt.close()

        if progress:
            progress.step_complete(
                f"Normalized (CP{target_sum:.0f}) + {n_hvg_selected} HVGs selected"
            )

        return StepResult.ok(
            adata=adata,
            messages=[f"Normalized to CP{target_sum:.0f}, {n_hvg_selected} HVGs ({hvg_flavor})"],
            artifacts={
                "n_hvg": int(n_hvg_selected),
                "target_sum": target_sum,
                "hvg_flavor": hvg_flavor,
                "figures": ["HVG_Selection.pdf"],
            },
        )
