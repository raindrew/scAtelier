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
    multi_tissue_markers,
    immune_markers,
    sc_subtype_markers,
    schwannoma_major_markers,
    schwannoma_primary_labels,
)
from scatelier.engine.shared import (
    annotation_reliability, assay_panels, dc2_audit, embedding_atlas, granulocyte_reference, immune_transfer, lineage_scope,
    myeloid, myeloid_consensus, myeloid_state,
    state_mapping,
)
from scatelier.engine.shared.rare_immune import REVIEW_COLUMNS, refine
from scatelier.engine.shared.reference_labels import (
    EVIDENCE_COLUMNS, IMMUNE_MODELS, MODEL_NAMES, _symbols, cluster_summary, predict, subtype_review,
)
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.i18n import get_language, t
from scatelier.engine.shared.plot_text import localize_figure
from scatelier.engine.shared.label_agreement import annotation_audit, agreement_note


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
    rare_immune: bool = False,
    tissue: str = "general",
    map_states: bool = False,
    transfer: bool = False,
    deep_reference: bool = False,
) -> dict[str, str]:
    """Use the installed reference, preserving individual labels and optional subtypes."""
    if cluster_key not in adata.obs:
        raise RuntimeError(f"Cluster key not found for CellTypist: {cluster_key}")
    if tissue not in myeloid.REVIEW_MODES or (tissue != "general" and not rare_immune):
        raise ValueError(t("Choose a supported tissue reference."))
    if rare_immune and (not include_subtypes or majority_voting or model != IMMUNE_MODELS[0] or min_confidence != 0.5):
        raise ValueError(t("Rare immune review requires both immune models, no voting and the 0.5 reference cutoff."))
    if map_states and tissue == "general":
        raise ValueError(t("Select a tissue reference for state mapping."))
    if not isinstance(deep_reference, bool) or (deep_reference and not transfer):
        raise ValueError(t("SCimilarity requires human immune atlas review."))
    if transfer:
        from scatelier.engine.shared.input_profile import reference_error
        error = reference_error(adata, "immune_transfer")
        if error or not rare_immune or tissue != "general":
            raise ValueError(error or t("Choose a supported tissue reference."))
        immune_transfer.describe(set(immune_transfer.GENES).difference(_symbols(adata.var)))
        layouts = list(assay_panels.panels(adata))
        if not layouts:
            raise ValueError(t("Inconsistent assay panels. Reimport the original libraries."))
        if len(layouts) > 1 or not layouts[0][1].all():
            return _panel_transfer(adata, layouts, cluster_key, deep_reference)

    def score(name, vote=False):
        if transfer:
            return predict(adata, name, min_confidence, expected_sha256=immune_transfer.PINS[name])
        if vote:
            return predict(adata, name, min_confidence, True)
        return predict(adata, name, min_confidence)
    # Check coverage before downloading or scoring either reference.
    if tissue != "general":
        symbols = _symbols(adata.var)
        myeloid.check_panel(tissue, [gene for gene in myeloid.GENES if gene not in symbols])
    try:
        calls, info = score(model, majority_voting)
        final = calls.label
        if include_subtypes:
            fine, subtype_info = score(IMMUNE_MODELS[1])
            calls["subtype_prediction"] = fine.prediction
            calls["subtype_score"] = fine.confidence
            calls["subtype"] = fine.label.where(calls.label.ne("Unknown"), "Unknown")
            info["subtype_model"] = subtype_info
            if rare_immune:
                mapped = None
                atlas = None
                if transfer:
                    atlas, info["transfer_model"] = score(immune_transfer.MODEL)
                if map_states:
                    mapped, info["state_model"] = predict(adata, state_mapping.MODEL, .75)
                reviewed, info["rare_review"] = refine(adata, _symbols(adata.var), info["input"], calls, fine,
                                                       tissue=tissue, mapped=mapped, transfer=atlas,
                                                       deep_reference=deep_reference)
                final = reviewed["cell_type"]
                # Keep original scores for audit, but not the superseded subtype.
                changed = final.ne(calls.label)
                if transfer:
                    changed |= reviewed.axis_review.isin(myeloid_consensus.REVISIONS)
                    if deep_reference:
                        changed |= reviewed.deep_before.ne(final)
                if tissue != "general":
                    changed |= reviewed.myeloid_applied
                calls.loc[changed, "subtype"] = "Unknown"
    except Exception as exc:
        raise RuntimeError(t("CellTypist could not annotate this data: {reason}").format(reason=exc)) from exc
    return _apply_reference(adata, cluster_key, calls, reviewed if rare_immune else None,
                            info, transfer, include_subtypes)


def _apply_reference(adata, cluster_key, calls, reviewed, info, transfer, include_subtypes):
    rare_immune = reviewed is not None
    final = reviewed.cell_type if rare_immune else calls.label
    mapping, agreement, _ = cluster_summary(adata.obs[cluster_key], final)
    calls["cluster_agreement"] = agreement
    adata.obs.drop(columns=[*REVIEW_COLUMNS, *myeloid.COLUMNS, *state_mapping.COLUMNS,
                            *immune_transfer.COLUMNS, *myeloid_state.COLUMNS, *annotation_reliability.COLUMNS,
                            *myeloid_consensus.COLUMNS, *embedding_atlas.COLUMNS],
                   errors="ignore", inplace=True)
    if rare_immune:
        adata.obs[reviewed.columns] = reviewed
    for col in calls:
        adata.obs["celltypist_" + col] = calls[col]
    adata.uns["scatelier_annotation"] = {
        "method": ("immune_transfer" if transfer else "rare_immune" if rare_immune
                   else "pbmc_reference" if include_subtypes else "celltypist"),
        "cluster_key": cluster_key, **info,
    }
    return mapping


def _panel_transfer(adata, layouts, cluster_key, deep):
    """Score each assayed panel in isolation, then compute one project-wide cluster summary."""
    calls, reviews, rules = [], [], []
    evidence = [*REVIEW_COLUMNS, *immune_transfer.COLUMNS, *myeloid_state.COLUMNS,
                *annotation_reliability.COLUMNS, *myeloid_consensus.COLUMNS, "cell_type"]
    if deep:
        evidence.extend(embedding_atlas.COLUMNS)
    for rows, keep in layouts:
        part = assay_panels.subset(adata, rows, keep)
        run_celltypist_annotation(part, majority_voting=False, cluster_key=cluster_key, include_subtypes=True,
                                  rare_immune=True, transfer=True, deep_reference=deep)
        cols = [key for key in EVIDENCE_COLUMNS if key.startswith("celltypist_") and key in part.obs]
        calls.append(part.obs[cols].rename(columns=lambda k: k.removeprefix("celltypist_")))
        reviews.append(part.obs[evidence].copy())
        record = part.uns["scatelier_annotation"]
        if not rules:
            info = record.copy()
        rules.append(record["rare_review"])
    # The summary uses the least complete axis. Keep the individual panel
    # diagnostics so a well-covered library cannot mask a sparse one.
    summary = min(rules, key=lambda r: r["axis"]["coverage"]).copy()
    def union(field):
        return " ".join(sorted({name for item in rules for name in field(item).split()}))

    summary["disabled_rules"] = union(lambda r: r["disabled_rules"])
    summary["transfer"] = dict(summary["transfer"], disabled=union(lambda r: r["transfer"]["disabled"]))
    summary["reliability"] = dict(summary["reliability"], scope_missing=union(lambda r: r["reliability"]["scope_missing"]))
    summary["assays"] = {f"panel_{i}": {"cells": len(rows), "features": int(keep.sum()),
                                       "transfer": r["transfer"], "axis": r["axis"],
                                       "disabled_rules": r["disabled_rules"]}
                          for i, ((rows, keep), r) in enumerate(zip(layouts, rules))}
    if deep:
        summary["embedding"] = min((r["embedding"] for r in rules), key=lambda e: e["features"]).copy()
        summary["embedding"]["panels"] = {
            f"panel_{i}": {"cells": len(rows), "features": r["embedding"]["features"]}
            for i, ((rows, _), r) in enumerate(zip(layouts, rules))}
    info["rare_review"] = summary
    return _apply_reference(adata, cluster_key, pd.concat(calls).loc[adata.obs_names],
                            pd.concat(reviews).loc[adata.obs_names], info, True, True)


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
      - 'rare_immune': Optional per-cell human marker review of both classifiers
      - 'immune_transfer': Human immune review with a pinned tissue reference and rejection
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
                choices=["score_cluster", "pbmc_reference", "rare_immune", "immune_transfer",
                         "celltypist", "score_cell", "apply"],
                help="For human PBMC use both immune references. CellTypist uses one selected model. Marker scoring is exploratory.",
            ),
            "immune_tissue": ParamDefinition("immune_tissue", "Tissue reference", "choice", "general",
                                            choices=list(myeloid.REVIEW_MODES)),
            "state_mapping": ParamDefinition("state_mapping", "Blood state mapping", "bool", False, advanced=True),
            "deep_reference": ParamDefinition("deep_reference", "SCimilarity atlas", "bool", False,
                                              help="Check model fit and review myeloid calls. First use: 125 MB."),
            "graph_reference": ParamDefinition("graph_reference", "Human immune reference check", "bool",
                                               False, advanced=True),
            "cluster_key": ParamDefinition("cluster_key", "Cluster Key", "str", "leiden"),
            "marker_set": ParamDefinition(
                "marker_set", "Marker Set",
                "choice", "multi_tissue",
                choices=["multi_tissue", "canonical", "schwannoma_major", "sc_subtype", "immune_focused", "custom"],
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
        transfer = method == "immune_transfer"
        deep = params.get("deep_reference", False)
        if not isinstance(deep, bool) or (deep and not transfer):
            return StepResult.fail([t("SCimilarity requires human immune atlas review.")])
        rare = method == "rare_immune" or transfer
        dual = method == "pbmc_reference" or rare
        reference = dual or method == "celltypist"
        from scatelier.engine.shared.input_profile import reference_error
        error = reference_error(adata, method)
        if error:
            return StepResult.fail([error])
        if not reference and method not in {"score_cluster", "score_cell", "apply"}:
            return StepResult.fail(["Choose marker scoring, CellTypist or a reviewed mapping. Unsupported methods are not replaced by another algorithm."])
        cluster_key = params.get("cluster_key", "leiden")
        marker_set = params.get("marker_set", "multi_tissue")
        use_reference = params.get("graph_reference", False)
        if not isinstance(use_reference, bool):
            return StepResult.fail([t("Invalid graph reference setting.")])
        if use_reference:
            from scatelier.engine.shared.input_profile import infer_species
            if (method != "score_cluster" or marker_set != "multi_tissue" or cluster_key != "leiden"
                    or infer_species(adata) != "human"):
                return StepResult.fail([t("Reference arbitration requires confirmed human data and multi-tissue Leiden scoring.")])
            if not 500 <= adata.n_obs <= 30000:
                return StepResult.fail([t("Reference arbitration requires intact graph and marker evidence.")])

        # Review evidence is replaced by this step; it cannot define its input clusters.
        if cluster_key in EVIDENCE_COLUMNS or cluster_key not in adata.obs or adata.obs[cluster_key].isna().any():
            return StepResult.fail([t("Choose a complete cluster column before annotating.")])
        if reference or method == "apply":
            marker_set = "none"
        ann_dir = ensure_dir(f"{output_dir}/10-annotation")
        all_figures = []
        all_tables = []

        if progress:
            progress.step_start(100, f"Annotating via {method}...")
            if reference or params.get("graph_reference"):
                from scatelier.engine.shared import scimilarity
                from scatelier.engine.shared.reference_labels import missing_models
                if missing_models(params) or (deep and scimilarity.missing()):
                    progress.step_progress(0, t("Downloading reference models. The first run may take several minutes."))
                elif reference:
                    progress.step_progress(5, t("Checking reference models and scoring cells..."))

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
        elif marker_set == "multi_tissue":
            markers_dict = multi_tissue_markers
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
        support_levels = None
        min_detected = 1 if marker_set == "custom" else 2
        marker_digest = None
        warnings = []
        if method in {"score_cell", "score_cluster"}:
            from scatelier.engine.shared.markers import resource_provenance
            resource_name = {
                "multi_tissue": "multi_tissue_markers", "immune_focused": "immune_markers",
                "sc_subtype": "sc_subtype_markers", "schwannoma_major": "schwannoma_major_markers",
            }.get(marker_set, "canonical_markers")
            evidence = {"type": "user_markers", "genes": markers_dict, "rights": "not_verified_by_scatelier"} if marker_set == "custom" else resource_provenance(resource_name)
            if method == "score_cluster":
                evidence["cluster_support"] = {"minimum_detected_markers": min_detected,
                                               "minimum_cell_fraction": 0.05}
                if marker_set == "multi_tissue":
                    evidence["cluster_support"].update(minimum_cluster_z=0.25, minimum_relative_margin=0.10,
                                                       score="mean_cluster_z * sqrt(mean_marker_pct) * panel_coverage",
                                                       panel_coverage="detected genes / distinct requested genes")
            (Path(ann_dir) / "marker_resource_provenance.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
            all_tables.append("marker_resource_provenance.json")
            if marker_set != "custom":
                marker_digest = evidence[resource_name]["sha256"]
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
            model_name = IMMUNE_MODELS[0] if dual else params.get("celltypist_model", "Immune_All_Low.pkl")
            try:
                cluster_mapping = run_celltypist_annotation(
                    adata,
                    model=model_name,
                    majority_voting=False,
                    include_subtypes=dual,
                    rare_immune=rare,
                    transfer=transfer,
                    deep_reference=deep,
                    tissue=params.get("immune_tissue", "general") if method == "rare_immune" else "general",
                    map_states=method == "rare_immune" and params.get("immune_tissue", "general") != "general"
                    and params.get("state_mapping", False),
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
                require_enrichment=marker_set == "multi_tissue",
            )
            annotation_details = {
                "score_matrix": score_matrix,
                "cluster_labels": label_df,
                "marker_support": support_df,
            }

        if progress:
            progress.step_progress(60, t("Applying labels..."))

        review = {}
        if adata.uns.get("scatelier_filter", {}).get("boundary_retained"):
            warnings.append(t("Experimental filtering changed the graph input. Compare labels and Unknown with the default branch."))
        if reference:
            labels = adata.obs["cell_type" if rare else "celltypist_label"]
            _, _, breakdown = cluster_summary(adata.obs[cluster_key], labels)
            mixed = breakdown.loc[breakdown.mixed, "cluster"].unique().tolist()
            unknown = int(labels.eq("Unknown").sum())
            review = {"mixed_clusters": mixed, "unassigned_cells": unknown,
                      "model": model_name, "mapping_scope": "summary_only"}
            if rare:
                conflicts = int(adata.obs["rare_rule"].eq("monocyte").sum())
                rules = adata.uns["scatelier_annotation"]["rare_review"]
                if rules.get("granulocyte_scope"):
                    review["granulocyte_scope"] = rules["granulocyte_scope"]
                    review["granulocyte_updates"] = int(adata.obs.rare_rule.str.startswith("granulocyte").sum())
                    if rules["granulocyte_scope"] != "supported":
                        warnings.append(t("Granulocyte review skipped. Confirm human species and check assay coverage before interpreting monocytes."))
                if transfer:
                    reasons = adata.obs.transfer_reason
                    rejected = int(reasons.isin(immune_transfer.REJECT).sum())
                    axis = rules["axis"]
                    states = adata.obs.axis_review
                    changed = states.eq("consensus")
                    reliability = annotation_reliability.summarize(adata.obs)
                    reliability["lineage"] = lineage_scope.summary(adata.obs)
                    reliability["granulocyte_reference"] = granulocyte_reference.summary(adata.obs)
                    if deep:
                        fit = embedding_atlas.summary(adata.obs, rules["embedding"])
                        reliability["embedding"] = fit
                        if fit["panel"] or fit["matched"] * 2 < adata.n_obs:
                            warnings.append(t("Limited atlas fit. Check tissue, assay and gene coverage before using labels."))
                    reliability["consensus"] = {
                        "version": rules["consensus"]["version"], "sha256": rules["consensus"]["sha256"],
                        "evaluated": int(adata.obs.endpoint_mean.notna().sum()),
                        "recovered": int(states.eq("recovered").sum()),
                        **{name: int((changed & labels.eq(name)).sum()) for name in myeloid_consensus.ENDPOINTS},
                    }
                    review.update(transfer_version=rules["transfer"]["version"],
                                  reliability=reliability,
                                  transfer_rejected=rejected,
                                  transfer_changed=int(labels.ne(adata.obs.transfer_before).sum()) - rejected,
                                  axis_version=axis["version"], axis_sha256=axis["sha256"],
                                  axis_coverage=axis["coverage"], axis_temperature=axis["temperature"],
                                  axis_revised=int(states.isin(myeloid_consensus.REVISIONS).sum()),
                                  axis_scored=int(adata.obs.axis_position.notna().sum()),
                                  axis_uncertain=int(states.eq("uncertain").sum()),
                                  axis_disagreed=int(states.eq("disagreed").sum()),
                                  axis_conflict=int(states.eq("dc_conflict").sum()),
                                  axis_insufficient=int(states.eq("insufficient").sum()))
                    if len(rules.get("assays", {})) > 1 and (
                            axis["coverage"] < myeloid_state.MIN_COVERAGE or rules["reliability"]["scope_missing"]):
                        warnings.append(t("At least one library lacked markers for full cross-tissue review."))
                    elif axis["coverage"] < myeloid_state.MIN_COVERAGE:
                        warnings.append(t("Myeloid axis skipped: fewer than 90% of reference genes matched."))
                    elif rules["reliability"]["scope_missing"]:
                        warnings.append(t("Cross-tissue changes skipped: incomplete immune or structural panels."))
                    if rules["transfer"]["disabled"]:
                        warnings.append(t("Limited transfer panels: {names}.").format(
                            names=rules["transfer"]["disabled"]))
                if "myeloid" in rules:
                    model_info = rules["myeloid"]
                    if "bridge_applied" in adata.obs:
                        review.update(bridge_version=myeloid.BRIDGE,
                                      bridge_updates=int(adata.obs.bridge_applied.sum()),
                                      bridge_missing=model_info["consensus_missing"])
                    if "state_review" in adata.obs:
                        if "precursor_applied" in adata.obs:
                            review.update(precursor_version=state_mapping.PRECURSOR_VERSION,
                                          precursor_updates=int(adata.obs.precursor_applied.sum()))
                        model = adata.uns["scatelier_annotation"]["state_model"]
                        review.update(state_version=model["state_version"], state_coverage=model["feature_coverage"],
                                      state_updates=int(adata.obs.state_applied.sum()),
                                      state_counts={str(k): int(v) for k, v in adata.obs.state_review.value_counts().items() if k})
                        if model["feature_coverage"] < state_mapping.MIN_COVERAGE:
                            warnings.append(t("Blood state mapping skipped: fewer than 80% of model genes matched."))
                    atlas = rules["dc2_atlas"]
                    review.update(atlas_version=atlas["version"], atlas_sha256=atlas["sha256"],
                                  atlas_missing=atlas["missing"], atlas_updates=int(adata.obs.atlas_applied.sum()),
                                  atlas_mapped=int(adata.obs.atlas_label.ne("").sum()))
                    if atlas["missing"]:
                        warnings.append(t("Atlas mapping skipped: incomplete panel."))
                    audit = rules["dc2_audit"]
                    counts = adata.obs.dc2_review.value_counts()
                    review.update(dc2_audit_version=audit["version"], dc2_audit_sha256=audit["sha256"],
                                  dc2_audit_missing=audit["missing"],
                                  dc2_audit_counts={k: int(counts.get(k, 0)) for k in dc2_audit.STATES})
                    if audit["missing"]:
                        warnings.append(t("Independent DC2 check unavailable: incomplete panel."))
                    if model_info["consensus_missing"]:
                        warnings.append(t("DC2 consensus skipped. Missing markers: {genes}.").format(
                            genes=model_info["consensus_missing"]))
                    review.update(immune_tissue=model_info["tissue"], tissue_version=model_info["version"],
                                  tissue_sha256=model_info["sha256"],
                                  sorted_version=model_info["sorted_version"],
                                  dc2_consensus_version=model_info["consensus"],
                                  dc2_consensus_missing=model_info["consensus_missing"],
                                  dc2_consensus_updates=int(adata.obs.dc2_consensus.sum()),
                                  sorted_sha256=model_info["sorted_sha256"],
                                  sorted_updates=int(adata.obs.sorted_review.eq("revised").sum()),
                                  sorted_conflicts=int(adata.obs.sorted_review.eq("discordant").sum()),
                                  sorted_skipped=int(adata.obs.sorted_review.eq("insufficient_panel").sum()),
                                  tissue_updates=int(adata.obs.myeloid_applied.sum()),
                                  dc2_calls=int(adata.obs.myeloid_label.eq("DC2").sum()))
                    if "resident_markers" in adata.obs:
                        review["dc2_overlap"] = int(adata.obs.resident_markers.ne("").sum())
                if rules["disabled_rules"]:
                    warnings.append(t("Missing markers; review skipped for: {rules}.").format(rules=rules["disabled_rules"]))
                review.update(rare_conflicts=conflicts, rare_adjusted=int(labels.ne(adata.obs["celltypist_label"]).sum()),
                              rare_ruleset=rules["ruleset"], rare_disabled=rules["disabled_rules"])
            if dual:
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
                for m in (info, info.get("subtype_model"), info.get("state_model"), info.get("transfer_model")) if m
            ]
            versions = sorted({m["sklearn_training"] for m in review["reference_models"]
                               if "sklearn_training" in m})
            if versions:
                review["sklearn_training"] = ", ".join(versions)
                review["sklearn_runtime"] = info["sklearn_runtime"]
            info["rare_labels"] = review["rare_labels"]
            if dual:
                info["atypical_pairs"] = review["atypical_pairs"]
                info["b_lineage_cells"] = review.get("b_lineage_cells", 0)
                info["pair_review_rule"] = (
                    "Among known calls of the same subtype, a different broad label has >50% "
                    "support and at least 3 cells. Review only; no labels changed."
                )
            info["mixed_rule"] = "At least two known labels with >=3 cells and >=5% of the cluster each."
            (Path(ann_dir) / "reference_model.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
            all_tables.extend(["cluster_composition.csv", "reference_model.json"])
            if rare and unknown:
                warnings.append(t("{n} cells remain Unknown after marker review.").format(n=unknown))
            elif unknown:
                warnings.append(t("{n} cells lacked sufficient model support and remain Unknown.").format(n=unknown))
        else:
            clusters = adata.obs[cluster_key].astype(str)
            labels = clusters.map(cluster_mapping).fillna("Unknown")
            # A failed opt-in reference check must not relabel the previous result's provenance.
            annotation_record = {"method": method, "marker_set": marker_set, "cluster_key": cluster_key}
            if method == "score_cluster" and marker_set == "multi_tissue":
                from scatelier.engine.shared.lineage_review import review_lineages, RULES, MIN_HITS, CHECKS, CONTEXT
                details = annotation_details["cluster_labels"]
                audit = review_lineages(adata, clusters, labels, cluster_labels=details)
                if cluster_key == "leiden":
                    from scatelier.engine.shared.partition_review import partition_review, VERSION, TRIALS, B_ANCHORS
                    try:
                        votes = partition_review(adata, markers_dict, audit, details)
                    except (ValueError, KeyError, TypeError, RuntimeError, ArithmeticError, MemoryError, ImportError):
                        warnings.append(t("Partition review unavailable. Original annotation retained."))
                        votes = None
                    if use_reference and (votes is None or "before_local" not in votes):
                        return StepResult.fail([t("Reference arbitration requires intact graph and marker evidence.")])
                    if votes is not None:
                        if votes.attrs.get("neighborhood_failed"):
                            warnings.append(t("Neighborhood review failed. Five-partition results retained."))
                        if "before_local" in votes:
                            from scatelier.engine.shared import cell_first, graph_consensus as cross
                            if progress:
                                progress.step_progress(70, t("Comparing three rebuilt graphs..."))
                            try:
                                votes, model_info = cross.review(
                                    adata, markers_dict, votes, audit, details, use_reference, progress)
                            except (ValueError, KeyError, TypeError, IndexError, RuntimeError, ArithmeticError,
                                    MemoryError, ImportError, OSError):
                                if use_reference:
                                    return StepResult.fail([t("Reference arbitration failed. Check the model and graph or disable the reference.")])
                                warnings.append(t("Graph comparison unavailable. Earlier review retained."))
                            else:
                                support_levels = votes.graph_confidence
                                review.update(graph_version=cross.VERSION, graph_reference=use_reference,
                                              graph_changes=int(votes.before_cell.ne(votes.before_graph).sum()),
                                              cell_version=cell_first.VERSION,
                                              cell_proposals=int(votes.cell_proposal.ne("").sum()),
                                              cell_changes=int(votes.after.ne(votes.before_cell).sum()),
                                              graph_high=int(votes.graph_confidence.eq("high").sum()),
                                              graph_low=int(votes.graph_confidence.eq("low").sum()))
                                annotation_record.update(graph_version=cross.VERSION, graph_reference=use_reference,
                                                         cell_version=cell_first.VERSION)
                                if use_reference:
                                    review.update(graph_reference_sha256=model_info["model_sha256"],
                                                  graph_reference_conflicts=int(votes.reference_conflict.sum()),
                                                  sklearn_runtime=model_info["sklearn_runtime"])
                                    if "sklearn_training" in model_info:
                                        review["sklearn_training"] = model_info["sklearn_training"]
                        audit["before_partition"] = audit["final"]
                        audit["before_decision"] = audit["decision"]
                        changed = votes.before.ne(votes.after)
                        audit.loc[changed, "decision"] = votes.loc[changed, "decision"]
                        audit["final"] = votes.after
                        votes["cluster"] = clusters
                        ranks = pd.Categorical(votes.decision, categories=[
                            "conflict", "cell_first", "reference_graph", "cross_graph", "neighborhood", "consensus", "review", "kept"])
                        ordered = votes.iloc[ranks.argsort(kind="stable")]
                        if "reference_conflict" in ordered:
                            ordered = ordered.sort_values("reference_conflict", ascending=False, kind="stable")
                        ordered.to_csv(
                            Path(ann_dir) / "partition_review.csv", index_label="cell_id")
                        all_tables.append("partition_review.csv")
                        review.update(partition_version=VERSION, partition_changes=int(changed.sum()),
                                      partition_conflicts=int(votes.decision.eq("conflict").sum()),
                                      partition_disputed=int(votes.decision.eq("review").sum()))
                        annotation_record["partition_version"] = VERSION
                        if "before_local" in votes:
                            from scatelier.engine.shared.neighborhood_review import VERSION as local_version
                            review.update(neighborhood_version=local_version,
                                          neighborhood_changes=int(votes.decision.eq("neighborhood").sum()))
                            annotation_record["neighborhood_version"] = local_version
                labels = audit["final"]
                cluster_mapping, _, breakdown = cluster_summary(clusters, labels)
                review["mixed_clusters"] = breakdown.loc[breakdown.mixed, "cluster"].unique().tolist()
                for reason in ("revised", "supported", "conflict", "limited_panel", "cluster_only", "isolated"):
                    review["lineage_" + reason] = int(audit.decision.eq(reason).sum())
                review["lineage_version"] = "lineage-v2"
                review["mapping_scope"] = "summary_only"
                details["reviewed_majority"] = details["cluster"].astype(str).map(cluster_mapping)
                # The UI streams the first 200 rows. Put actionable calls first;
                # the in-memory labels stay in their original cell order.
                priority = ["cell_first", "reference_graph", "cross_graph", "neighborhood", "consensus", "conflict", "revised", "isolated",
                            "limited_panel", "cluster_only", "supported", "unchanged"]
                order = pd.Categorical(audit.decision, categories=priority, ordered=True).argsort(kind="stable")
                audit.iloc[order].to_csv(f"{ann_dir}/lineage_review.csv", index_label="cell_id")
                breakdown.to_csv(f"{ann_dir}/cluster_composition.csv", index=False)
                rules = {"version": review["lineage_version"], "anchors_and_support": RULES,
                         "min_detected": MIN_HITS, "coverage": audit.attrs["coverage"],
                         "cross_checks": CHECKS, "context_panels": CONTEXT,
                         "context_rules": [
                             "Require >=2 measured features per T/NK context panel, >=3 per myeloid panel.",
                             "T core plus T support in >=10% and >=5 cluster cells: paired or T core with two T anchors "
                             "supports T when Innate=0, NK support<2 and NK anchors<2. In such clusters, >=2 CD3 "
                             "and >=2 T support with <=1 Innate hit also support T despite shared effectors.",
                             "Retain initial monocyte on macrophage conflict if Resident=0 and Recruitment>=2.",
                             "Initial monocyte with Resident>=2, Phagocyte>=2, macrophage anchors>=1, "
                             "Recruitment<=1 and no DC anchors supports macrophage; new overrides only below 3 monocyte anchors.",
                             "Unassigned positive monocyte/macrophage top pair within 10%: review only."],
                         "cross_rule": "AT2/erythroid to macrophage only with >=2 leukocyte, >=3 myeloid, "
                                       ">=5 macrophage and <2 corresponding epithelial/erythroid genes "
                                       "in that cell and a strict cluster majority (at least three cells).",
                         "scope": "Before context review: two anchors or for DC one anchor and three hits. "
                                  "A DC anchor protects original DC labels. "
                                  "NK assignment requires no T anchor. Dual signatures retain the original call. "
                                  "NK to T is vetoed by >=3 NK hits matching or exceeding T hits. "
                                  "T/NK changes require 5% cluster support. "
                                  "Retain original call on conflict or insufficient evidence."}
                if review.get("partition_version"):
                    basis = dict(adata.uns["leiden"]["scatelier_basis"])
                    if "n_pcs" in basis:
                        basis["n_pcs"] = int(basis["n_pcs"])
                    basis["resolution"] = float(basis["resolution"])
                    rules["partition_review"] = dict(version=VERSION, seed_resolution_factor=TRIALS,
                        basis=basis,
                        votes_required=4,
                        exception="Unknown only within a measured pair, no opposing votes. Three votes need three markers.",
                        b_anchors=B_ANCHORS,
                        veto="Two opposing anchors; one DC anchor or one T anchor for NK. B/plasma: review only.",
                        myeloid="Only originally unknown monocyte/macrophage ties with at least two target "
                                "anchors and no opposing anchor of the pair. Preserve assigned myeloid labels.",
                        scope="After lineage review. Same graph; votes are correlated. T/NK and monocyte/macrophage only.")
                    if review.get("neighborhood_version"):
                        rules["neighborhood_review"] = dict(version=review["neighborhood_version"],
                            neighbors=[12, 30], required=[4, 10], max_opposing=1,
                            source="Exclusive RNA proxies on exact S08 coordinates, self excluded.",
                            scope="Unresolved positive pairs or cluster-only T/NK. No consensus or conflict override.",
                            markers="Two own hits; one anchor (two myeloid). Veto opposing or DC anchor.")
                    if review.get("graph_version"):
                        rules["cell_first"] = dict(
                            version=cell_first.VERSION, panels=cell_first.PANELS,
                            scope="T/NK and macrophage to monocyte; never override prior adjustments.",
                            policy="RNA proposal within one family; no outside graph label. Unknown needs two votes. "
                                   "Requested reference must agree. See docs/CELL_FIRST.md.")
                        rules["graph_consensus"] = dict(
                            version=cross.VERSION, neighbors_seed=cross.GRAPHS, resolution=basis["resolution"],
                            reference=model_info, reference_types=cross.REFERENCE_TYPES if use_reference else {},
                            t_check=cross.T_CHECK if use_reference else {},
                            confidence="Ordinal RNA support, not calibrated probability. See docs/GRAPH_CONSENSUS.md.",
                            scope="T/NK and monocyte/macrophage only. No new Unknown calls.",
                            policy="3/3 graphs with exclusive RNA; reference mode needs 2/3 within family, "
                                   "score >=0.75 and gap >=0.25. T receptor exception requires unanimity.")
                (Path(ann_dir) / "lineage_rules.json").write_text(json.dumps(rules, indent=2), encoding="utf-8")
                all_tables.extend(["lineage_review.csv", "lineage_rules.json", "cluster_composition.csv"])
                annotation_record["lineage_version"] = review["lineage_version"]
            adata.uns["scatelier_annotation"] = annotation_record
        if not dual:
            obsolete = [key for key in EVIDENCE_COLUMNS if not reference or key.startswith("celltypist_subtype")]
            adata.obs.drop(columns=obsolete, errors="ignore", inplace=True)
        adata.obs["cell_type"] = labels.astype(str)
        adata.obs["celltype_curated"] = adata.obs["cell_type"]
        if reference:
            columns = [cluster_key, *[k for k in EVIDENCE_COLUMNS if k in adata.obs], "cell_type"]
            evidence = adata.obs[list(dict.fromkeys(columns))]
            evidence.to_csv(f"{ann_dir}/celltypist_evidence.csv", index_label="cell_id")
            all_tables.append("celltypist_evidence.csv")
            if rare:
                if "dc2_review" in evidence:
                    focused = evidence.loc[evidence.dc2_review.ne(""),
                                           ["dc2_review", "myeloid_label", "dc2_tail", "non_dc2_tail",
                                            "sorted_review", "celltypist_subtype_prediction",
                                            "atlas_label", "atlas_margin", "pre_atlas_label", "atlas_applied",
                                            *[key for key in ("pre_bridge_label", "bridge_applied", "precursor_applied")
                                              if key in evidence],
                                            *[key for key in state_mapping.COLUMNS if key in evidence]]]
                    if not focused.empty:
                        order = ["conflict", "candidate", "ambiguous", "insufficient", "supported"]
                        ranked = pd.Categorical(focused.dc2_review, categories=order, ordered=True)
                        focused.iloc[ranked.argsort(kind="stable")].to_csv(
                            f"{ann_dir}/dc2_review.csv", index_label="cell_id")
                        all_tables.append("dc2_review.csv")
                flagged = evidence.rare_rule.ne("")
                if transfer:
                    flagged |= evidence.label_check.ne("")
                    flagged |= evidence.lineage_signal.isin(["granulocyte_review", "sparse_myeloid"])
                    if deep:
                        flagged |= evidence.deep_review.isin(["conflict", "switch", "provisional"])
                    flagged |= evidence.transfer_reason.ne("retained") | evidence.axis_review.isin(
                        [*myeloid_consensus.REVISIONS, "dc_conflict", "disagreed"])
                if "sorted_review" in evidence:
                    flagged |= evidence.sorted_review.eq("discordant")
                if "resident_markers" in evidence:
                    flagged |= evidence.resident_markers.ne("")
                reviewed = evidence.loc[flagged]
                if not reviewed.empty:
                    reviewed.to_csv(f"{ann_dir}/rare_review.csv", index_label="cell_id")
                    all_tables.append("rare_review.csv")
            if dual and not atypical.empty:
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
            if marker_set == "multi_tissue":
                competing = annotation_details["cluster_labels"]
                pairs = ({"T Cells", "NK Cells"}, {"Dendritic Cells", "Monocytes"},
                         {"Monocytes", "Macrophages"}, {"Dendritic Cells", "Macrophages"})
                review["competing_clusters"] = [
                    str(row.cluster) for row in competing.itertuples()
                    if {row.best_label, row.second_label} in pairs
                ]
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
            if "immune_tissue" in review:
                sc.pl.embedding(adata, basis=basis, color="myeloid_label", title="Myeloid detail",
                                legend_loc="right margin", show=False)
                filename = f"{basis.upper()}_Myeloid.pdf"
                localize_figure(plt.gcf())
                plt.gcf().savefig(Path(ann_dir) / filename, bbox_inches="tight")
                plt.close()
                all_figures.append(filename)
            if dual:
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
        if review.get("lineage_version"):
            messages = [t("{n} cell types · {unknown} unassigned").format(
                n=n_types, unknown=int(comp.get("Unknown", 0)))]
        if reference:
            messages = [t("{n} cell types · {unknown} unassigned").format(
                n=n_types, unknown=unknown)]
            if dual:
                messages = [t("{n} broad types · Unassigned: {unknown} broad, {fine} subtype").format(
                    n=n_types, unknown=unknown, fine=review["unassigned_subtypes"])]
            if transfer:
                messages = [t("{n} types · {unknown} unassigned (including {rejected} withheld)").format(
                    n=n_types, unknown=unknown, rejected=review["transfer_rejected"])]
            if mixed:
                messages.append(t("Mixed clusters: {count} (IDs: {groups}). Per-cell labels retained.").format(
                    count=len(mixed), groups=", ".join(map(str, mixed))))
        if "sklearn_training" in review:
            messages.append(t("Compatibility: scikit-learn {trained} (model) / {runtime} (local). Review predictions.").format(
                trained=review["sklearn_training"], runtime=review["sklearn_runtime"]))
        totals = {"composition": {str(k): int(v) for k, v in comp.items()},
                  "unassigned_cells": int(comp.get("Unknown", 0))}
        if review.get("lineage_version") and cluster_key == "leiden":
            from scatelier.engine.shared.stable_review import report_review
            summary = report_review(adata, Path(ann_dir))
            if summary:
                review.update(summary)
                all_tables.extend(["stable_review.csv", "stable_composition.csv"])
        comparison = annotation_audit(adata.obs, cluster_key, method, levels=support_levels)
        if comparison:
            review["label_comparison"] = comparison
            if comparison["status"] == "skipped":
                warnings.append(t("Label comparison skipped. Use one separate reference and independent predictions."))
            else:
                if "reliability" in review:
                    review["reliability"]["comparison"] = annotation_reliability.compare_support(adata.obs)
                note = agreement_note({**totals, "label_comparison": comparison},
                                      lambda en, zh: zh if get_language() == "zh" else en)
                if note:
                    messages.append(note)
        if transfer:
            from scatelier.engine.shared.sample_reliability import audit
            sample_stats, sample_table = audit(adata.obs, compare=comparison.get("status") == "compared")
            review["reliability"]["sample_review"] = sample_stats
            if sample_table is not None:
                sample_table.to_csv(Path(ann_dir) / "sample_review.csv")
                all_tables.append("sample_review.csv")
        return StepResult.ok(
            adata=adata,
            messages=messages,
            artifacts={
                "method": method,
                **review,
                "n_cell_types": n_types,
                "cell_types": cell_types,
                "mapping": cluster_mapping,
                **totals,
                "marker_set": marker_set,
                "marker_sha256": marker_digest,
                "figures": all_figures,
                "tables": all_tables,
            },
            warnings=warnings,
        )
