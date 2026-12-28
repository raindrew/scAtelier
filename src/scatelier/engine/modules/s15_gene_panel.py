"""Gene expression panels rendered through Scanpy plotting APIs."""

from __future__ import annotations

import re
from typing import Any

import anndata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.utils import ensure_dir, parse_gene_input
from scatelier.engine.shared.plot_text import figure_label


def _safe_slug(value: str, fallback: str = "panel") -> str:
    """Return a short filename component without path separators."""
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("._")
    return (slug or fallback)[:80]


@register
class S15GenePanel(BaseModule):
    """Multi-gene expression visualization panel.

    Generates UMAP, violin, and dotplot for user-specified gene sets.
    Useful for validating marker genes, checking expression patterns,
    and generating publication figures.
    """

    module_id = "s15_genepanel"
    name = "Gene Expression Panel"
    description = "UMAP + violin + dotplot for gene sets"
    category = "annotation"
    dependencies = ["s08_clustering"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "genes": ParamDefinition(
                "genes", "Gene List",
                "str", default="",
                help="Comma or newline separated gene symbols. Max 30 for violin.",
            ),
            "celltype_col": ParamDefinition(
                "celltype_col", "Cell Type Column",
                "str", default="cell_type",
            ),
            "output_type": ParamDefinition(
                "output_type", "Output Type",
                "choice", default="umap+violin",
                choices=["umap", "violin", "dotplot", "umap+violin"],
            ),
            "max_genes_per_figure": ParamDefinition(
                "max_genes_per_figure", "Max Genes per Figure",
                "int", default=12, min=4, max=30,
                help="Split into multiple figures if more genes",
                advanced=True,
            ),
            "gene_sets_json": ParamDefinition(
                "gene_sets_json", "Gene Sets (JSON)",
                "str", default="",
                help='{"Panel Name": ["GENE1","GENE2"], ...} for dotplot',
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
        import json

        params = params or {}
        genes_text = params.get("genes", "")
        celltype_col = params.get("celltype_col", "cell_type")
        output_type = params.get("output_type", "umap+violin")
        max_per_fig = params.get("max_genes_per_figure", 12)

        if celltype_col not in adata.obs.columns and "leiden" in adata.obs.columns:
            celltype_col = "leiden"

        requested_genes = list(dict.fromkeys(parse_gene_input(genes_text)))
        from scatelier.engine.shared.gene_sets import resolve_gene_sets
        resolved, records = resolve_gene_sets(adata.var, {"panel": requested_genes}, minimum=1)
        genes = resolved.get("panel", [])
        missing_genes = records[0]["missing_symbols"]
        warnings = []
        if records[0]["ambiguous_symbols"]:
            warnings.append("Ambiguous gene symbols skipped; use feature IDs: " + ", ".join(records[0]["ambiguous_symbols"][:10]))

        if len(genes) > 100:
            warnings.append("Only the first 100 valid genes were plotted to keep the result responsive.")
            genes = genes[:100]
        if missing_genes:
            preview = ", ".join(missing_genes[:10])
            suffix = "..." if len(missing_genes) > 10 else ""
            warnings.append(f"Genes not found and skipped ({len(missing_genes)}): {preview}{suffix}")

        if not genes:
            if records[0]["ambiguous_symbols"]:
                return StepResult.fail(warnings)
            return StepResult.fail(["No valid genes found in dataset"])

        panel_dir = ensure_dir(f"{output_dir}/15-gene-panel")
        all_figures = []
        expression_layer = "lognorm" if "lognorm" in adata.layers else None
        from scatelier.engine.shared.qc import gene_symbols
        display = dict(zip(adata.var_names, gene_symbols(adata)))

        if progress:
            progress.step_start(len(genes), f"Generating {output_type}...")

        # ================================================================
        # UMAP per gene
        # ================================================================
        if "umap" in output_type:
            for i, gene in enumerate(genes):
                sc.pl.umap(adata, color=gene, title=display[gene], color_map='Reds',
                          layer=expression_layer, use_raw=False, show=False)
                fig = plt.gcf()
                gene_file = _safe_slug(gene, "gene")
                fig.savefig(f"{panel_dir}/umap_{gene_file}.pdf",
                           bbox_inches='tight')
                plt.close()
                all_figures.append(f"umap_{gene_file}.pdf")

                if progress:
                    progress.step_progress(
                        int((i+1) / len(genes) * 50),
                        f"UMAP: {gene}"
                    )

        # ================================================================
        # Violin per gene (split by cell type)
        # ================================================================
        if "violin" in output_type and celltype_col in adata.obs.columns:
            for batch_start in range(0, len(genes), max_per_fig):
                batch = genes[batch_start:batch_start+max_per_fig]
                if not batch:
                    continue

                groups = adata.obs[celltype_col].nunique()
                sc.pl.stacked_violin(
                    adata, batch, groupby=celltype_col,
                    figsize=(max(7, 3 + len(batch) * 1.05), min(32, max(4, 1.6 + groups * .54))),
                    layer=expression_layer, use_raw=False, show=False,
                )
                fig = plt.gcf()
                figure_label(fig.suptitle(" ", y=1.02), "Expression by group", " · " + (expression_layer or "X"))
                group = "Cell Types" if celltype_col == "cell_type" else celltype_col
                figure_label(fig.supylabel(" ", x=-.22), group)
                for ax in fig.axes:
                    if ax.get_title().replace("\n", " ") == "Median expression in group":
                        figure_label(ax.title, "Median expression in group")
                    for label in ax.get_xticklabels():
                        label.set_rotation(45)
                        label.set_ha("right")
                fig.savefig(
                    f"{panel_dir}/violin_panel_{batch_start//max_per_fig+1}.pdf",
                    bbox_inches='tight',
                )
                plt.close()
                all_figures.append(
                    f"violin_panel_{batch_start//max_per_fig+1}.pdf"
                )

            if progress:
                progress.step_progress(75, "Violin panels done")

        # ================================================================
        # Dotplot per gene set
        # ================================================================
        if "dotplot" in output_type:
            gene_sets_json = params.get("gene_sets_json", "")
            if gene_sets_json:
                try:
                    gene_sets = json.loads(gene_sets_json)
                except json.JSONDecodeError:
                    warnings.append("Gene Sets JSON was invalid; the requested gene list was used instead.")
                    gene_sets = {"Genes": genes}
            else:
                gene_sets = {"Genes": genes[:20]}

            if not isinstance(gene_sets, dict):
                warnings.append("Gene Sets JSON must be an object; the requested gene list was used instead.")
                gene_sets = {"Genes": genes[:20]}

            for panel_name, panel_genes in gene_sets.items():
                if not isinstance(panel_genes, list):
                    warnings.append(f"Panel '{panel_name}' was skipped because its value is not a gene list.")
                    continue
                panel_genes = [g for g in panel_genes if isinstance(g, str)]
                mapped, _ = resolve_gene_sets(adata.var, {"panel": panel_genes}, minimum=1)
                panel_genes = mapped.get("panel", [])
                if not panel_genes:
                    warnings.append(f"Panel '{panel_name}' contained no genes present in the dataset.")
                    continue

                sc.pl.dotplot(adata, panel_genes, groupby=celltype_col,
                             layer=expression_layer, use_raw=False, show=False)
                fig = plt.gcf()
                panel_file = _safe_slug(panel_name)
                fig.savefig(
                    f"{panel_dir}/dotplot_{panel_file}.pdf",
                    bbox_inches='tight',
                )
                plt.close()
                all_figures.append(f"dotplot_{panel_file}.pdf")

                if progress:
                    progress.step_progress(95, f"Dotplot: {panel_name}")

        if progress:
            progress.step_complete(f"Gene panel: {len(genes)} genes")

        return StepResult.ok(
            adata=adata,
            messages=[f"Generated {len(all_figures)} figures for {len(genes)} genes"],
            warnings=warnings,
            artifacts={
                "n_genes": len(genes),
                "feature_ids": genes,
                "n_figures": len(all_figures),
                "group_column": celltype_col if output_type != "umap" else "",
                "figures": all_figures,
                "output_type": output_type,
            },
        )
