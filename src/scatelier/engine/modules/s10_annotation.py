"""Marker scoring, actual CellTypist classification and reviewed cluster mappings.

Open-source methods and resource scope are recorded separately from cell labels.
These marker heuristics are not implementations of SCINA, SingleR or CellAssign.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional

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
from scatelier.engine.shared.markers import (
    canonical_markers,
    immune_markers,
    sc_subtype_markers,
    schwannoma_major_markers,
    schwannoma_primary_labels,
)
from scatelier.engine.shared.reference_labels import (
    EVIDENCE_COLUMNS, IMMUNE_MODELS, MODEL_NAMES, cluster_summary, predict, subtype_review,
)
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.plot_text import localize_figure


# ===================================================================
# Cell type composition plot
# ===================================================================

def build_composition_plot(
    adata: anndata.AnnData,
    label_col: str = "cell_type",
    group_col: str = "group",
    group_order: Optional[list[str]] = None,
) -> tuple[plt.Figure, pd.DataFrame]:
    """Summarize explicit group/label counts with pandas and render a stacked bar."""
    meta = pd.DataFrame({
        "group": adata.obs[group_col].astype("string"),
        "label": adata.obs[label_col].astype("string").fillna("Unknown"),
    })
    meta = meta[meta.group.notna() & meta.group.ne("")]
    table = pd.crosstab(meta.group, meta.label)
    preferred = list(dict.fromkeys(group_order or []))
    order = [name for name in preferred if name in table.index] + [name for name in table.index if name not in preferred]
    table = table.reindex(index=order, columns=sorted(table.columns), fill_value=0)
    counts = table.rename_axis(index="group", columns="label").stack().rename("count").reset_index()
    proportions = table.div(table.sum(axis=1).replace(0, 1), axis=0)
    counts["proportion"] = proportions.rename_axis(index="group", columns="label").stack().to_numpy()
    fig, ax = plt.subplots(figsize=(max(5, min(12, 3 + len(order))), 5))
    if not table.empty:
        proportions.plot.bar(stacked=True, ax=ax, colormap="tab20", width=.7, rot=45)
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, frameon=False)
    else:
        ax.text(.5, .5, "No labeled groups", ha="center", va="center", transform=ax.transAxes)
    ax.set_xlabel("")
    ax.set_ylabel("Proportion")
    ax.set_title("Cell Type Composition")
    fig.tight_layout()
    return fig, counts


# ===================================================================
# Installed CellTypist classifier
# ===================================================================

def run_celltypist_annotation(
    adata: anndata.AnnData,
    model: str = "Immune_All_High.pkl",
    majority_voting: bool = True,
    cluster_key: str = "leiden",
    min_confidence: float = 0.5,
    include_subtypes: bool = False,
) -> dict[str, str]:
    """Use the installed reference, preserving individual labels and optional subtypes."""
    if cluster_key not in adata.obs:
        raise RuntimeError(f"Cluster key not found for CellTypist: {cluster_key}")
    try:
        calls, info = predict(adata, model, min_confidence, majority_voting)
        if include_subtypes:
            fine, subtype_info = predict(adata, IMMUNE_MODELS[1], min_confidence)
            calls["subtype_prediction"] = fine.prediction
            calls["subtype_score"] = fine.confidence
            calls["subtype"] = fine.label.where(calls.label.ne("Unknown"), "Unknown")
            info["subtype_model"] = subtype_info
    except Exception as exc:
        raise RuntimeError(t("CellTypist could not annotate this data: {reason}").format(reason=exc)) from exc
    mapping, agreement, _ = cluster_summary(adata.obs[cluster_key], calls.label)
    calls["cluster_agreement"] = agreement
    for col in calls:
        adata.obs["celltypist_" + col] = calls[col]
    adata.uns["scatelier_annotation"] = {
        "method": "pbmc_reference" if include_subtypes else "celltypist",
        "cluster_key": cluster_key, **info,
    }
    return mapping


# ===================================================================
# Main annotation module
# ===================================================================

@register
class S10Annotation(BaseModule):
    """Cell Type Annotation with reference, marker, and reviewed mapping methods.

    Methods:
      - 'score_cluster': Cluster-level curated marker scoring
      - 'score_cell': Per-cell marker scoring followed by cluster voting
      - 'celltypist': One trained classifier, retaining per-cell calls
      - 'pbmc_reference': Human immune broad and fine classifiers
      - 'apply': Directly apply user-provided cluster→celltype mapping

    Outputs:
      - UMAP or t-SNE by cell type when available (+ split by group)
      - Cell type composition bar plots
      - Marker scores or per-cell reference evidence
      - Annotation mapping CSV
    """

    module_id = "s10_annotation"
    name = "Cell Type Annotation"
    description = "CellTypist, curated marker scoring, or reviewed manual mapping"
    category = "annotation"
    dependencies = ["s09_markers"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "method": ParamDefinition(
                "method", "Annotation Method",
                "choice", "score_cluster",
                choices=["score_cluster", "pbmc_reference", "celltypist", "score_cell", "apply"],
                help="For human PBMC use both immune references. CellTypist uses one selected model. Marker scoring is exploratory.",
            ),
            "cluster_key": ParamDefinition("cluster_key", "Cluster Key", "str", "leiden"),
            "marker_set": ParamDefinition(
                "marker_set", "Marker Set",
                "choice", "canonical",
                choices=["canonical", "schwannoma_major", "sc_subtype", "immune_focused", "custom"],
                help="Cluster scoring requires two markers detected in at least 5% of cells each. Custom panels allow one.",
            ),
            "custom_markers_json": ParamDefinition(
                "custom_markers_json", "Custom Markers (JSON)",
                "str", "",
                help='{"CellType": ["GENE1","GENE2"]}',
                advanced=True,
            ),
            "celltypist_model": ParamDefinition(
                "celltypist_model", "Celltypist Model",
                "choice", "Immune_All_Low.pkl",
                choices=list(MODEL_NAMES),
                help="Pre-trained CellTypist model. Immune_All_Low = fine subtypes; Immune_All_High = broad types.",
            ),
            "min_confidence": ParamDefinition(
                "min_confidence", "Minimum Annotation Confidence", "float", 0.5, 0.0, 1.0,
                help="Cells below the model score for their assigned label remain Unknown; scores are not calibrated certainty.",
                advanced=True,
            ),
            "cluster_mapping_json": ParamDefinition(
                "cluster_mapping_json", "Cluster Mapping JSON (for 'apply' method)",
                "str", "{}",
                help='{"0":"Schwann Cells","1":"T Cells"}',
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
        method = params.get("method", "score_cluster")
        reference = method in {"celltypist", "pbmc_reference"}
        if not reference and method not in {"score_cluster", "score_cell", "apply"}:
            return StepResult.fail(["Choose marker scoring, CellTypist or a reviewed mapping. Unsupported methods are not replaced by another algorithm."])
        cluster_key = params.get("cluster_key", "leiden")
        marker_set = params.get("marker_set", "canonical")

        if cluster_key not in adata.obs or adata.obs[cluster_key].isna().any():
            return StepResult.fail([t("Choose a complete cluster column before annotating.")])
        if reference or method == "apply":
            marker_set = "none"
        ann_dir = ensure_dir(f"{output_dir}/10-annotation")
        all_figures = []
        all_tables = []

        if progress:
            progress.step_start(100, f"Annotating via {method}...")

        # ---- Select marker dictionary ----
        if marker_set == "custom":
            try:
                markers_dict = json.loads(params.get("custom_markers_json", "{}"))
            except (TypeError, json.JSONDecodeError):
                return StepResult.fail(["Invalid custom markers JSON"])
            if not isinstance(markers_dict, dict) or not markers_dict or not all(
                name.strip() and isinstance(genes, list) and genes
                and all(isinstance(g, str) and g.strip() for g in genes)
                for name, genes in markers_dict.items()
            ):
                return StepResult.fail([t("Use a nonempty list of gene names for each cell type.")])
        elif marker_set == "sc_subtype":
            markers_dict = sc_subtype_markers
        elif marker_set == "schwannoma_major":
            markers_dict = schwannoma_major_markers
        elif marker_set == "immune_focused":
            markers_dict = immune_markers
        elif marker_set == "canonical" or reference or method == "apply":
            markers_dict = canonical_markers
        else:
            return StepResult.fail([t("Choose a supported marker set.")])

        annotation_details = None
        min_detected = 1 if marker_set == "custom" else 2
        warnings = []
        if method in {"score_cell", "score_cluster"}:
            from scatelier.engine.shared.markers import resource_provenance
            resource_name = {"immune_focused": "immune_markers", "sc_subtype": "sc_subtype_markers", "schwannoma_major": "schwannoma_major_markers"}.get(marker_set, "canonical_markers")
            evidence = {"type": "user_markers", "genes": markers_dict, "rights": "not_verified_by_scatelier"} if marker_set == "custom" else resource_provenance(resource_name)
            if method == "score_cluster":
                evidence["cluster_support"] = {"minimum_detected_markers": min_detected,
                                               "minimum_cell_fraction": 0.05}
            (Path(ann_dir) / "marker_resource_provenance.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
            all_tables.append("marker_resource_provenance.json")
            if marker_set != "custom":
                warnings.append(t("Built-in marker presets are exploratory, not validated reference labels; review marker evidence before scientific use."))

        # ---- Run annotation ----
        if method == "apply":
            try:
                cluster_mapping = json.loads(params.get("cluster_mapping_json", "{}"))
            except (TypeError, json.JSONDecodeError):
                return StepResult.fail(["Invalid cluster mapping JSON"])
            if not isinstance(cluster_mapping, dict) or not all(
                isinstance(label, str) and label.strip() for label in cluster_mapping.values()
            ):
                return StepResult.fail([t("Cell type labels must be nonempty text.")])
            if not cluster_mapping:
                return StepResult.fail(["Empty cluster mapping — provide cluster_mapping_json"])

        elif reference:
            # Use the requested trained classifier, not a substitute method.
            model_name = IMMUNE_MODELS[0] if method == "pbmc_reference" else params.get("celltypist_model", "Immune_All_Low.pkl")
            try:
                cluster_mapping = run_celltypist_annotation(
                    adata,
                    model=model_name,
                    majority_voting=False,
                    include_subtypes=method == "pbmc_reference",
                    cluster_key=cluster_key,
                    min_confidence=float(params.get("min_confidence", 0.5)),
                )
            except (TypeError, ValueError, RuntimeError) as e:
                return StepResult.fail([str(e)])

        elif method == "score_cell":
            # Per-cell marker z-scores followed by cluster voting.
            from scatelier.engine.shared.annotation import score_cell_level
            cluster_mapping, _ = score_cell_level(adata, markers_dict, cluster_key)

        elif method == "score_cluster":
            # Cluster-level curated marker scoring (fast, sparse-friendly)
            from scatelier.engine.shared.annotation import score_cluster_level
            primary_labels = schwannoma_primary_labels if marker_set == "schwannoma_major" else None
            cluster_mapping, score_matrix, label_df, support_df = score_cluster_level(
                adata,
                markers_dict,
                cluster_key,
                primary_labels=primary_labels,
                return_details=True,
                min_detected=min_detected,
            )
            annotation_details = {
                "score_matrix": score_matrix,
                "cluster_labels": label_df,
                "marker_support": support_df,
            }

        if progress:
            progress.step_progress(60, "Applying labels...")

        review = {}
        if reference:
            labels = adata.obs["celltypist_label"]
            _, _, breakdown = cluster_summary(adata.obs[cluster_key], labels)
            mixed = breakdown.loc[breakdown.mixed, "cluster"].unique().tolist()
            unknown = int(labels.eq("Unknown").sum())
            review = {"mixed_clusters": mixed, "unassigned_cells": unknown,
                      "model": model_name, "mapping_scope": "summary_only"}
            if method == "pbmc_reference":
                review["unassigned_subtypes"] = int(adata.obs["celltypist_subtype"].eq("Unknown").sum())
                subtype = adata.obs["celltypist_subtype"].astype(str).value_counts()
                subtype.rename_axis("cell_type").to_frame("n_cells").assign(
                    pct=(100 * subtype / adata.n_obs).round(1)).to_csv(f"{ann_dir}/subtype_summary.csv")
                all_tables.append("subtype_summary.csv")
                atypical, pairs = subtype_review(labels, adata.obs["celltypist_subtype"], include_counts=True)
                if not pairs.empty:
                    pairs.to_csv(f"{ann_dir}/subtype_pairs.csv", index=False)
                    all_tables.append("subtype_pairs.csv")
                review["atypical_pairs"] = len(atypical)
                # Review cue only. Reference names do not identify the source tissue.
                ambiguous = labels.astype(str).str.contains(r"lineage|progenitor|precursor|^ILC$", case=False)
                review["lineage_review_cells"] = int(ambiguous.sum())
                review["lineage_review_pct"] = round(100 * float(ambiguous.mean()), 2)
                lineage_count = int(labels.eq("B-cell lineage").sum())
                if lineage_count:
                    review["b_lineage_cells"] = lineage_count
                    warnings.append(t("{n:,} cells were labeled B-cell lineage, not B cells. Check subtypes and tissue-specific markers before combining labels.").format(n=lineage_count))
            frequencies = labels.astype(str).value_counts()
            review["rare_labels"] = {str(k): int(n) for k, n in frequencies.items() if k != "Unknown" and 0 < n <= 3}
            breakdown.to_csv(f"{ann_dir}/cluster_composition.csv", index=False)
            info = dict(adata.uns["scatelier_annotation"])
            review["reference_models"] = [
                {k: m[k] for k in ("model", "model_sha256", "celltypist_version", "min_confidence",
                                   "sklearn_training", "sklearn_runtime") if k in m}
                for m in (info, info.get("subtype_model")) if m
            ]
            versions = sorted({m["sklearn_training"] for m in (info, info.get("subtype_model", {}))
                               if "sklearn_training" in m})
            if versions:
                review["sklearn_training"] = ", ".join(versions)
                review["sklearn_runtime"] = info["sklearn_runtime"]
            info["rare_labels"] = review["rare_labels"]
            if method == "pbmc_reference":
                info["atypical_pairs"] = review["atypical_pairs"]
                info["b_lineage_cells"] = review.get("b_lineage_cells", 0)
                info["pair_review_rule"] = (
                    "Among known calls of the same subtype, a different broad label has >50% "
                    "support and at least 3 cells. Review only; no labels changed."
                )
            info["mixed_rule"] = "At least two known labels with >=3 cells and >=5% of the cluster each."
            (Path(ann_dir) / "reference_model.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
            all_tables.extend(["cluster_composition.csv", "reference_model.json"])
            if unknown:
                warnings.append(t("{n} cells lacked sufficient model support and remain Unknown.").format(n=unknown))
        else:
            clusters = adata.obs[cluster_key].astype(str)
            labels = clusters.map(cluster_mapping).fillna("Unknown")
            adata.uns["scatelier_annotation"] = {"method": method, "marker_set": marker_set, "cluster_key": cluster_key}
        if method != "pbmc_reference":
            obsolete = [key for key in EVIDENCE_COLUMNS if not reference or key.startswith("celltypist_subtype")]
            adata.obs.drop(columns=obsolete, errors="ignore", inplace=True)
        adata.obs["cell_type"] = labels.astype(str)
        adata.obs["celltype_curated"] = adata.obs["cell_type"]
        if reference:
            columns = [cluster_key, *[k for k in EVIDENCE_COLUMNS if k in adata.obs], "cell_type"]
            evidence = adata.obs[list(dict.fromkeys(columns))]
            evidence.to_csv(f"{ann_dir}/celltypist_evidence.csv", index_label="cell_id")
            all_tables.append("celltypist_evidence.csv")
            if method == "pbmc_reference" and not atypical.empty:
                evidence.loc[atypical.index].assign(usual_broad_label=atypical).to_csv(
                    f"{ann_dir}/atypical_pairs.csv", index_label="cell_id")
                all_tables.append("atypical_pairs.csv")

        cell_types = sorted(adata.obs["cell_type"].unique().tolist())

        # ---- Save mapping ----
        mapping_df = pd.DataFrame(
            [(cl, ct) for cl, ct in cluster_mapping.items()],
            columns=["cluster", "cell_type"],
        )
        mapping_csv = f"{ann_dir}/cluster_to_celltype.csv"
        mapping_df.to_csv(mapping_csv, index=False)
        all_tables.append("cluster_to_celltype.csv")
        if annotation_details:
            annotation_details["score_matrix"].to_csv(f"{ann_dir}/cluster_marker_scores.csv", index=False)
            annotation_details["cluster_labels"].to_csv(f"{ann_dir}/cluster_annotation_labels.csv", index=False)
            annotation_details["marker_support"].to_csv(f"{ann_dir}/cluster_marker_support.csv", index=False)
            all_tables.extend([
                "cluster_marker_scores.csv",
                "cluster_annotation_labels.csv",
                "cluster_marker_support.csv",
            ])

        basis = next((key for key in ("umap", "tsne") if f"X_{key}" in adata.obsm), None)
        if basis:
            sc.pl.embedding(adata, basis=basis, color="cell_type", title="Cell Type Annotation",
                       legend_loc="right margin", show=False)
            fig = plt.gcf()
            localize_figure(fig)
            fig.savefig(f"{ann_dir}/{basis.upper()}_CellTypes.pdf", bbox_inches="tight")
            plt.close()
            all_figures.append(f"{basis.upper()}_CellTypes.pdf")
            if method == "pbmc_reference":
                sc.pl.embedding(adata, basis=basis, color="celltypist_subtype", title="CellTypist subtypes",
                                legend_loc="right margin", show=False)
                filename = f"{basis.upper()}_Subtypes.pdf"
                localize_figure(plt.gcf())
                plt.gcf().savefig(Path(ann_dir) / filename, bbox_inches="tight")
                plt.close()
                all_figures.append(filename)

            # ---- Embedding split by group ----
            if "group" in adata.obs.columns:
                n_groups = adata.obs["group"].nunique()
                if 2 <= n_groups <= 6:
                    groups = sorted(map(str, adata.obs["group"].dropna().unique()))
                    fig, axes = plt.subplots(1, len(groups), figsize=(6 * len(groups), 5))
                    axes = np.atleast_1d(axes)
                    for axis, group in zip(axes, groups):
                        subset = adata[adata.obs["group"].astype(str) == group]
                        sc.pl.embedding(
                            subset, basis=basis,
                            color="cell_type",
                            title=group,
                            legend_loc="right margin" if axis is axes[-1] else "none",
                            ax=axis,
                            show=False,
                        )
                    fig.suptitle("Cell Types by Group")
                    fig.tight_layout()
                    fig.savefig(f"{ann_dir}/{basis.upper()}_CellTypes_Split.pdf", bbox_inches="tight")
                    plt.close(fig)
                    all_figures.append(f"{basis.upper()}_CellTypes_Split.pdf")

        # ---- Composition plot ----
        if "group" in adata.obs.columns and adata.obs["group"].nunique() > 1:
            comp_fig, comp_df = build_composition_plot(
                adata, label_col="cell_type", group_col="group"
            )
            comp_fig.savefig(f"{ann_dir}/Composition_Bar.pdf", bbox_inches="tight")
            plt.close(comp_fig)
            comp_df.to_csv(f"{ann_dir}/composition.csv", index=False)
            all_figures.append("Composition_Bar.pdf")
            all_tables.append("composition.csv")

        # ---- Composition summary ----
        comp = adata.obs["cell_type"].value_counts()
        comp_summary = pd.DataFrame({
            "cell_type": comp.index,
            "n_cells": comp.values,
            "pct": (comp.values / adata.n_obs * 100).round(1),
        })
        comp_summary.to_csv(f"{ann_dir}/cell_type_summary.csv", index=False)
        all_tables.append("cell_type_summary.csv")

        n_types = len(set(cell_types) - {"Unknown"})
        if progress:
            progress.step_complete(f"Annotated: {n_types} cell types")

        messages = [f"Annotated {n_types} cell types via {method}"]
        if reference:
            messages = [t("{n} cell types · {unknown} unassigned").format(
                n=n_types, unknown=unknown)]
            if method == "pbmc_reference":
                messages = [t("{n} broad types · Unassigned: {unknown} broad, {fine} subtype").format(
                    n=n_types, unknown=unknown, fine=review["unassigned_subtypes"])]
            if mixed:
                messages.append(t("Mixed clusters: {count} (IDs: {groups}). Per-cell labels retained.").format(
                    count=len(mixed), groups=", ".join(map(str, mixed))))
        if "sklearn_training" in review:
            messages.append(t("Compatibility: scikit-learn {trained} (model) / {runtime} (local). Review predictions.").format(
                trained=review["sklearn_training"], runtime=review["sklearn_runtime"]))
        return StepResult.ok(
            adata=adata,
            messages=messages,
            artifacts={
                "method": method,
                **review,
                "n_cell_types": n_types,
                "cell_types": cell_types,
                "mapping": cluster_mapping,
                "composition": {str(k): int(v) for k, v in comp.items()},
                "marker_set": marker_set,
                "figures": all_figures,
                "tables": all_tables,
            },
            warnings=warnings,
        )
