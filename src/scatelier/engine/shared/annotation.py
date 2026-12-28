"""Curated marker heuristics; the actual CellTypist adapter is in s10_annotation.

Marker mean/z-score voting is not SCINA or SingleR. Scores are not calibrated probabilities."""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scatelier.engine.shared.gene_sets import resolve_gene_sets


# ===================================================================
# Cell-level marker scoring
# ===================================================================

def _asarray(X):
    """Safe conversion to numpy array."""
    if issparse(X):
        return X.toarray()
    return np.asarray(X)


def score_cell_level(
    adata,
    markers_dict: dict[str, list[str]],
    cluster_key: str = "leiden",
    auto_threshold: bool = True,
    threshold: float = 0.1,
    use_zscore: bool = True,
    unknown_label: str = "Unknown",
) -> tuple[dict[str, str], pd.DataFrame]:
    """Cell-level marker scoring with a cluster plurality and a mean-score fallback.

    Two modes:
      - Z-scored markers with a data-derived threshold.
      - Unscaled log-normalized marker means with a fixed cutoff.
    Neither mode guarantees a particular number or accuracy of cell types.

    Args:
        adata: AnnData with log-normalized .X.
        markers_dict: {cell_type_name: [marker_genes]}.
        cluster_key: Column in obs for cluster labels.
        auto_threshold: If True, use median + 2*MAD per cell type.
                        If False, use the fixed `threshold` value.
        threshold: Fixed cutoff when auto_threshold=False; default 0.1.
        use_zscore: If True, z-score each marker across cells before scoring.
                    If False, use raw log-normalized mean expression.
        unknown_label: Label for cells below threshold.

    Returns:
        cluster_to_celltype: {cluster_label: cell_type_name}.
        cell_scores: DataFrame of per-cell scores (n_cells × n_types).
    """
    matched_markers, _ = resolve_gene_sets(adata.var, markers_dict, minimum=2)

    cell_types = list(markers_dict.keys())
    n_cells = adata.n_obs
    X = adata.layers["lognorm"] if "lognorm" in adata.layers else adata.X
    var_index = {name: index for index, name in enumerate(adata.var_names)}

    # Build per-cell-type score matrix
    cell_scores = pd.DataFrame(
        np.zeros((n_cells, len(cell_types))),
        index=adata.obs_names,
        columns=cell_types,
    )

    for ct in cell_types:
        genes_present = matched_markers.get(ct, [])

        if len(genes_present) < 2:
            continue

        gene_indices = [var_index[g] for g in genes_present]
        expr = _asarray(X[:, gene_indices])  # Densify marker columns, never the full transcriptome.

        if use_zscore:
            # Sensitive mode: z-score each marker across cells, then take mean
            expr_mean = expr.mean(axis=0)
            expr_std = expr.std(axis=0) + 1e-8
            scores = (expr - expr_mean) / expr_std  # per-marker z-score
            cell_scores[ct] = scores.mean(axis=1)   # mean z-score across markers
        else:
            # Strict mode: raw mean log-normalized expression
            cell_scores[ct] = expr.mean(axis=1)

    # Assign each cell to top type if above threshold
    cell_assignments = pd.Series(unknown_label, index=adata.obs_names)

    winners = cell_scores.idxmax(axis=1)
    unique = np.isclose(cell_scores.to_numpy(), cell_scores.max(axis=1).to_numpy()[:, None]).sum(axis=1) == 1
    for ct in cell_types:
        scores = cell_scores[ct].values
        if auto_threshold:
            median_score = np.median(scores)
            mad_score = np.median(np.abs(scores - median_score)) * 1.4826  # MAD → SD
            thresh = median_score + 2.0 * mad_score
        else:
            thresh = threshold  # Use the user-provided fixed threshold

        # Cells that score highest for this type AND exceed threshold
        is_best_for_ct = (winners == ct) & unique
        exceeds_threshold = scores > thresh
        cell_assignments[is_best_for_ct & exceeds_threshold] = ct

    # Do not break ties by the order of the marker dictionary.
    cluster_to_celltype: dict[str, str] = {}
    clusters = sorted(adata.obs[cluster_key].unique())

    for cl in clusters:
        mask = adata.obs[cluster_key] == cl
        cl_labels = cell_assignments[mask]
        known = cl_labels[cl_labels != unknown_label]
        if len(known) > 0:
            leaders = known.mode()
            cluster_to_celltype[str(cl)] = leaders.iloc[0] if len(leaders) == 1 else unknown_label
        else:
            # Fallback: cluster-level mean score
            cl_scores = cell_scores.loc[mask].mean()
            best_ct = cl_scores.idxmax()
            if cl_scores.max() > 0 and np.isclose(cl_scores, cl_scores.max()).sum() == 1:
                cluster_to_celltype[str(cl)] = best_ct
            else:
                cluster_to_celltype[str(cl)] = unknown_label

    return cluster_to_celltype, cell_scores


# ===================================================================
# Two-pass annotation: broad → fine
# ===================================================================

def annotate_two_pass(
    adata,
    broad_markers: dict[str, list[str]],
    fine_markers: Optional[dict[str, dict[str, list[str]]]] = None,
    cluster_key: str = "leiden",
) -> dict[str, str]:
    """Two-pass annotation: broad lineage first, then within-lineage subtypes.

    Pass 1: Classify clusters into broad lineages (T, B, NK, Myeloid, etc.).
    Pass 2: Within each lineage, run finer subtyping using lineage-specific markers.

    Args:
        adata: AnnData with log-normalized .X.
        broad_markers: {lineage: [pan-markers]}.
        fine_markers: {lineage: {subtype: [markers]}}.
        cluster_key: Column in obs for clustering.

    Returns:
        cluster_to_celltype with fine-grained labels.
    """
    # Pass 1: Broad lineage
    broad_map, cell_scores = score_cell_level(
        adata, broad_markers, cluster_key=cluster_key
    )

    if fine_markers is None:
        return broad_map

    # Pass 2: Within each lineage, subtype
    final_map: dict[str, str] = {}
    for cl, broad_type in broad_map.items():
        if broad_type == "Unknown":
            final_map[cl] = "Unknown"
            continue

        if broad_type in fine_markers:
            cl_mask = adata.obs[cluster_key] == cl
            cl_data = adata[cl_mask, :]

            # Score this cluster's cells against the lineage-specific markers
            sub_map, _ = score_cell_level(
                cl_data,
                fine_markers[broad_type],
                cluster_key=cluster_key,
                auto_threshold=True,
                unknown_label="Unassigned",
            )

            # Use the best-matching subtype
            if sub_map and cl in sub_map:
                final_map[cl] = f"{broad_type}: {sub_map[cl]}"
            else:
                final_map[cl] = broad_type
        else:
            final_map[cl] = broad_type

    return final_map


# ===================================================================
# Cluster-level scoring (legacy, fast fallback)
# ===================================================================

def _natural_sort_labels(values) -> list[str]:
    labels = [str(v) for v in values]
    try:
        return sorted(labels, key=lambda x: int(x))
    except ValueError:
        return sorted(labels)


def score_cluster_level(
    adata,
    markers_dict: dict[str, list[str]],
    cluster_key: str = "leiden",
    threshold: float = 0.0,
    myeloid_threshold: float = 0.0,
    primary_labels: Optional[list[str]] = None,
    return_details: bool = False,
    min_detected: int = 2,
    require_enrichment: bool = False,
):
    """Cluster-level curated marker scoring.

    Scores each marker gene across clusters, z-normalizes the cluster means per
    gene, then averages the z-scores within each marker set. Keep raw scores
    for audit, but only compare labels with enough markers detected in this
    cluster. Explicit custom panels may opt in to single-gene support.
    For broad panels damp rare signals and poorly covered marker lists;
    abstain when the two strongest positive scores differ by under 10%.
    """
    if cluster_key not in adata.obs:
        raise KeyError(f"Cluster key not found: {cluster_key}")

    resolved, _ = resolve_gene_sets(adata.var, markers_dict, minimum=1)
    cluster_values = adata.obs[cluster_key].astype(str)
    cluster_labels = _natural_sort_labels(cluster_values.unique())
    cell_types = list(markers_dict.keys())

    if primary_labels is None:
        schwannoma_primary = [
            "Schwann", "Fibroblast", "Endothelial", "Pericyte_SMC",
            "Macrophage_Myeloid", "T_NK", "B_Plasma",
        ]
        if set(schwannoma_primary).issubset(set(cell_types)):
            primary_labels = schwannoma_primary
    if primary_labels:
        primary_labels = [label for label in primary_labels if label in cell_types]

    X = adata.layers["lognorm"] if "lognorm" in adata.layers else adata.X
    var_names = list(adata.var_names)
    var_index = {g: i for i, g in enumerate(var_names)}

    masks = {cl: (cluster_values == cl).to_numpy() for cl in cluster_labels}
    score_matrix = pd.DataFrame(0.0, index=cluster_labels, columns=cell_types)
    support_rows: list[dict] = []

    for ct in cell_types:
        genes_present = resolved.get(ct, [])

        if len(genes_present) == 0:
            for cl in cluster_labels:
                support_rows.append({
                    "group": cl,
                    "label": ct,
                    "n_marker_genes_present": 0,
                    "n_marker_genes_detected": 0,
                    "n_enriched_markers": 0,
                    "panel_coverage": 0.0,
                    "mean_cluster_z": None,
                    "mean_marker_pct": 0.0,
                    "mean_marker_expr": 0.0,
                })
            continue

        gene_indices = [var_index[g] for g in genes_present]
        panel = X[:, gene_indices]
        cluster_means = []
        cluster_pcts = []
        for cl in cluster_labels:
            mask = masks[cl]
            n_cells = int(mask.sum())
            if n_cells == 0:
                mean_vals = np.zeros(len(gene_indices), dtype=float)
                pct_vals = np.zeros(len(gene_indices), dtype=float)
            else:
                expr = panel[mask]
                mean_vals = np.asarray(expr.mean(axis=0)).ravel().astype(float)
                pct_vals = np.asarray((expr > 0).mean(axis=0)).ravel().astype(float)
            cluster_means.append(mean_vals)
            cluster_pcts.append(pct_vals)

        means = np.vstack(cluster_means)
        pcts = np.vstack(cluster_pcts)
        gene_sd = means.std(axis=0)
        gene_sd[gene_sd < 1e-8] = 1.0
        z = (means - means.mean(axis=0)) / gene_sd
        scores = z.mean(axis=1)
        coverage = (pcts >= 0.05).sum(axis=1) / max(1, len(set(markers_dict[ct])))
        if require_enrichment:
            scores = scores * np.sqrt(pcts.mean(axis=1)) * coverage
        score_matrix.loc[:, ct] = scores

        for row_idx, cl in enumerate(cluster_labels):
            support_rows.append({
                "group": cl,
                "label": ct,
                "n_marker_genes_present": int(len(genes_present)),
                "n_marker_genes_detected": int((pcts[row_idx] >= 0.05).sum()),
                "n_enriched_markers": int(((pcts[row_idx] >= 0.05) & (z[row_idx] >= 0.25)).sum()),
                "mean_cluster_z": float(z[row_idx].mean()),
                "panel_coverage": float(coverage[row_idx]),
                "mean_marker_pct": float(pcts[row_idx].mean()) if pcts.shape[1] else 0.0,
                "mean_marker_expr": float(means[row_idx].mean()) if means.shape[1] else 0.0,
            })

    select_columns = primary_labels if primary_labels else cell_types
    cluster_to_celltype: dict[str, str] = {}
    label_rows: list[dict] = []
    support_df = pd.DataFrame(support_rows)
    evidence = "n_enriched_markers" if require_enrichment else "n_marker_genes_detected"
    support_df["eligible"] = support_df["label"].isin(select_columns) & (support_df[evidence] >= min_detected)

    for cl in cluster_labels:
        group = support_df.loc[support_df["group"] == cl].set_index("label")
        raw = score_matrix.loc[cl, select_columns].sort_values(ascending=False, kind="stable")
        primary_scores = raw[group.loc[raw.index, "eligible"]]
        if primary_scores.empty:
            cluster_to_celltype[str(cl)] = "Unknown"
            label_rows.append({
                "cluster": str(cl), "raw_top_label": str(raw.index[0]),
                "best_label": "", "second_label": "", "annotation_label": "Unknown",
                "best_score": None, "second_score": None, "margin": None,
                "n_detected_best_markers": 0, "mean_best_marker_pct": 0.0, "confidence": "low",
            })
            continue
        best_label = str(primary_scores.index[0])
        best_score = float(primary_scores.iloc[0])
        second_label = str(primary_scores.index[1]) if len(primary_scores) > 1 else ""
        second_score = float(primary_scores.iloc[1]) if second_label else None
        margin = best_score - second_score if second_score is not None else None
        detected = int(group.at[best_label, "n_marker_genes_detected"])
        mean_pct = float(group.at[best_label, "mean_marker_pct"])

        thresh = myeloid_threshold if any(
            kw in best_label for kw in ["Macrophage", "Myeloid", "DC", "Neutrophil", "TAM", "Mono"]
        ) else threshold
        uncertain = require_enrichment and margin is not None and margin < 0.10 * best_score
        if uncertain or best_score <= thresh or detected == 0 or (len(primary_scores) > 1 and
                                                      np.isclose(best_score, primary_scores.iloc[1])):
            annotation_label = "Unknown"
            confidence = "low"
        else:
            annotation_label = best_label
            if (detected >= 2 and mean_pct >= 0.05 and best_score >= 0.35
                    and margin is not None and margin >= 0.20 and best_label == raw.index[0]):
                confidence = "high"
            elif detected >= 1 and mean_pct >= 0.02:
                confidence = "medium"
            else:
                confidence = "low"

        cluster_to_celltype[str(cl)] = annotation_label
        label_rows.append({
            "cluster": str(cl),
            "raw_top_label": str(raw.index[0]),
            "best_label": best_label,
            "second_label": second_label,
            "annotation_label": annotation_label,
            "best_score": best_score,
            "second_score": second_score,
            "margin": margin,
            "n_detected_best_markers": detected,
            "mean_best_marker_pct": mean_pct,
            "confidence": confidence,
        })

    label_df = pd.DataFrame(label_rows)
    if return_details:
        return cluster_to_celltype, score_matrix.reset_index(names="cluster"), label_df, support_df
    return cluster_to_celltype
