"""Read-only, bounded scIB diagnostics; never infer integration quality from UMAP."""

from importlib.metadata import version
import hashlib
import json
from pathlib import Path

import anndata
from anndata.io import read_elem
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn import config_context
from sklearn.neighbors import kneighbors_graph

from scatelier.engine.shared.utils import validate_fuzzy_graph


UNKNOWN_LABELS = {"unknown", "unresolved", "unassigned", "unlabeled", "unlabelled", "not annotated"}


def representation_keys(data):
    keys = set(data.obsm)
    handle = getattr(data, "file", None)
    if getattr(data, "isbacked", False) and handle is not None and "obsm" in handle:
        keys.update(handle["obsm"].keys())
    return sorted(key for key in keys if not any(word in key.lower() for word in ("umap", "tsne", "t-sne")))


def _embedding(data, key, indices):
    if key not in representation_keys(data):
        raise ValueError(f"Representation '{key}' is unavailable or is a visualization. Use PCA/Harmony or another documented latent representation, not UMAP/tSNE.")
    if key in data.obsm:
        array = data.obsm[key]
    else:
        array = data.file["obsm"][key]
    shape = getattr(array, "shape", ())
    if len(shape) != 2 or shape[0] != data.n_obs or shape[1] < 1:
        raise ValueError(f"Representation '{key}' does not have one numeric row per cell.")
    values = np.asarray(array[indices], dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError(f"Representation '{key}' contains missing/non-finite coordinates in the selected cells.")
    return values


def _graph(data, key):
    if key in data.obsp:
        graph = data.obsp[key]
    elif getattr(data, "isbacked", False) and "obsp" in data.file and key in data.file["obsp"]:
        graph = read_elem(data.file["obsp"][key])
    else:
        raise ValueError(f"Graph '{key}' is missing. Rerun batch correction to preserve the uncorrected graph before assessing BBKNN.")
    try:
        validate_fuzzy_graph(graph, data.n_obs, f"Graph '{key}'")
    except ValueError as exc:
        raise ValueError(f"{exc} Rerun correction with the validated BBKNN search backend; old Annoy results may be corrupted.") from exc
    graph = sparse.csr_matrix(graph, copy=True)
    graph.eliminate_zeros()
    return graph


def _metadata(obs, label_key, batch_key):
    if label_key == batch_key or not label_key or label_key not in obs or batch_key not in obs:
        raise ValueError("Choose distinct, existing reviewed cell-type and batch columns.")
    if not obs.index.is_unique:
        raise ValueError("Cell IDs must be unique for an aligned before/after assessment.")
    labels = obs[label_key].astype("string").str.strip()
    batches = obs[batch_key].astype("string").str.strip()
    missing = labels.isna() | batches.isna() | labels.eq("") | batches.eq("")
    unknown = labels.str.casefold().isin(UNKNOWN_LABELS)
    valid = ~(missing | unknown).fillna(True)
    coverage = pd.DataFrame({"cell_type": labels, "batch": batches, "included": valid}, index=obs.index)
    coverage["exclusion_reason"] = np.where(missing.fillna(True), "missing_label_or_batch", np.where(unknown, "unreviewed_label", ""))
    retained = coverage.loc[valid, ["cell_type", "batch"]].astype(str)
    if len(retained) < 4 or retained.batch.nunique() < 2:
        raise ValueError("Assessment needs at least four labeled cells spanning two batches after excluding missing and Unknown/Unresolved labels.")
    return coverage, retained


def sample_cells(metadata, maximum, seed):
    """Proportional label/batch sampling, retaining at least one cell per stratum."""
    if not 100 <= maximum <= 5000:
        raise ValueError("Assessment maximum cells must be between 100 and 5000.")
    if len(metadata) <= maximum:
        return metadata.index
    ordered = metadata.sort_index()
    groups = list(ordered.groupby(["cell_type", "batch"], observed=True, sort=True).groups.values())
    if len(groups) > maximum:
        raise ValueError("More cell-type/batch strata than the assessment cell limit. Increase the limit or choose broader reviewed cell types.")
    counts = np.asarray([len(group) for group in groups])
    expected = counts * maximum / counts.sum()
    quotas = np.maximum(1, np.floor(expected).astype(int))
    while quotas.sum() > maximum:
        excess = np.where(quotas > 1, quotas - expected, -np.inf)
        quotas[np.argmax(excess)] -= 1
    while quotas.sum() < maximum:
        deficit = np.where(quotas < counts, expected - quotas, -np.inf)
        quotas[np.argmax(deficit)] += 1
    rng = np.random.default_rng(seed)
    selected = [cell for group, quota in zip(groups, quotas) for cell in rng.choice(np.asarray(group), quota, replace=False)]
    return pd.Index(selected)


def _graph_score(scib, metadata, graph):
    work = anndata.AnnData(obs=pd.DataFrame({"cell_type": pd.Categorical(metadata.cell_type)}, index=metadata.index))
    work.obsp["connectivities"] = graph
    work.uns["neighbors"] = {"connectivities_key": "connectivities"}
    return float(scib.me.graph_connectivity(work, label_key="cell_type"))


def _embedding_metrics(scib, metadata, coordinates, neighbors):
    work = anndata.AnnData(obs=pd.DataFrame({"cell_type": pd.Categorical(metadata.cell_type),
                                          "batch": pd.Categorical(metadata.batch)}, index=metadata.index))
    work.obsm["representation"] = coordinates
    with config_context(working_memory=64):
        label = (float(scib.me.silhouette(work, label_key="cell_type", embed="representation"))
                 if 1 < metadata.cell_type.nunique() < len(metadata) else None)
        batch, means, _ = scib.me.silhouette_batch(work, batch_key="batch", label_key="cell_type",
            embed="representation", return_all=True, verbose=False)
        graph = kneighbors_graph(coordinates, n_neighbors=min(neighbors, len(metadata) - 1),
                                  mode="connectivity", include_self=False, n_jobs=1)
    graph = graph.maximum(graph.T).tocsr()
    graph.eliminate_zeros()
    values = {"label_asw": label, "batch_asw": float(batch) if np.isfinite(batch) else None,
              "graph_connectivity": _graph_score(scib, metadata, graph)}
    per_label = []
    for name, cells in metadata.groupby("cell_type", observed=True, sort=True):
        n_batches = cells.batch.nunique()
        available = isinstance(means, pd.DataFrame) and name in means.index
        per_label.append({"cell_type": name, "cells": len(cells), "batches": n_batches,
            "batch_asw": float(means.loc[name, "silhouette_score"]) if available else None,
            "status": "measured" if available else "single_batch_or_no_within_batch_replicates"})
    return values, per_label


def assess_integration(data, params, output_dir, progress=None):
    try:
        import scib
    except ImportError as exc:
        raise ImportError("Integration assessment requires scIB. Install scatelier[quality]; no approximate replacement is used.") from exc
    label_key, batch_key = params.get("label_key", ""), params.get("batch_key", "sample")
    before_key, after_key = params.get("before_rep", "X_pca_batch"), params.get("after_rep", "X_harmony")
    if before_key == after_key:
        raise ValueError("Before and after representations must differ; do not compare the same coordinates as an integration result.")
    seed, maximum = int(params.get("random_seed", 0)), int(params.get("max_cells", 2000))
    neighbors = int(params.get("quality_neighbors", 15))
    if not 2 <= neighbors <= 100:
        raise ValueError("Assessment graph neighbors must be between 2 and 100.")
    coverage, retained = _metadata(data.obs, label_key, batch_key)
    chosen = sample_cells(retained, maximum, seed)
    # Sorted source positions also support h5py's increasing-index requirement.
    indices = np.sort(data.obs_names.get_indexer(chosen))
    selected = retained.loc[data.obs_names[indices]].copy()
    coverage["sampled_for_asw"] = coverage.index.isin(selected.index)
    before = _embedding(data, before_key, indices)
    graph_mode = after_key == "neighbors"
    if not graph_mode:
        after = _embedding(data, after_key, indices)
    elif data.n_obs > 100000:
        raise ValueError("Full-graph BBKNN assessment currently supports up to 100,000 input cells; no sampled-graph equivalence is assumed.")
    if progress:
        progress.step_progress(15, "Assessing biological conservation and within-cell-type batch mixing...")
    warnings = ["These are three scIB diagnostics, not the full scIB benchmark or a statistical test. No aggregate score or automatic winner is produced.",
                "Reviewed labels are assumed, not verified. Labels derived from the tested integration can make evaluation circular; condition-confounded batches cannot establish successful correction."]
    if len(selected) < len(retained):
        warnings.append(f"Silhouette diagnostics use the same stratified {len(selected)}/{len(retained)} cells before and after; they are not full-dataset scores.")
    if (~coverage.included).any():
        warnings.append(f"Excluded {int((~coverage.included).sum())} cells with missing labels/batches or Unknown/Unresolved labels; exclusions are recorded.")
    before_values, before_labels = _embedding_metrics(scib, selected, before, neighbors)
    skipped_types = sum(row["status"] != "measured" for row in before_labels)
    if skipped_types:
        warnings.append(f"Batch-ASW excludes {skipped_types} cell types lacking cross-batch replicates; per-type coverage is exported.")
    scopes = {"silhouette": "same label/batch-stratified cells", "graph": "same sampled cells; symmetrized Euclidean kNN rebuilt for each representation"}
    if graph_mode:
        all_indices = np.flatnonzero(coverage.included.to_numpy())
        baseline = _graph(data, params.get("before_graph", "scatelier_uncorrected_connectivities"))[all_indices][:, all_indices]
        corrected = _graph(data, "connectivities")[all_indices][:, all_indices]
        before_values["graph_connectivity"] = _graph_score(scib, retained, baseline)
        after_values = {"label_asw": None, "batch_asw": None,
                        "graph_connectivity": _graph_score(scib, retained, corrected)}
        after_labels = []
        scopes["graph"] = "full retained-cell universe; stored uncorrected and corrected graphs, no sampled graph approximation"
        warnings.append("BBKNN changes a graph, not the PCA coordinates. After-correction silhouette scores are unavailable; graph connectivity alone does not establish batch mixing or biological conservation.")
    else:
        after_values, after_labels = _embedding_metrics(scib, selected, after, neighbors)
        if before.shape[1] != after.shape[1]:
            warnings.append("Representations have different dimensions; distance-based metrics depend on representation choice and scaling.")
        if np.array_equal(before, after):
            warnings.append("The selected representations are numerically identical; no coordinate-level correction is demonstrated.")
    if before_values["batch_asw"] is None or (not graph_mode and after_values["batch_asw"] is None):
        warnings.append("No cell type has an evaluable cross-batch silhouette. Cell type and batch may be completely confounded; mixing cannot be assessed.")
    if before_values["label_asw"] is None:
        warnings.append("Label silhouette is unavailable: at least two nontrivial cell types are needed. Biological separation cannot be assessed.")
    if any(row["cells"] < 10 for row in before_labels):
        warnings.append("Some assessed cell types have fewer than ten cells; rare-label scores are unstable.")
    table = pd.DataFrame([{"metric": metric, "before": before_values[metric], "after": after_values[metric],
        "delta": (after_values[metric] - before_values[metric]) if before_values[metric] is not None and after_values[metric] is not None else None,
        "direction": "higher", "scope": scopes["graph" if metric == "graph_connectivity" else "silhouette"],
        "before_status": "measured" if before_values[metric] is not None else "not_identifiable",
        "after_status": "unavailable_for_graph_output" if graph_mode and metric != "graph_connectivity" else
                         "measured" if after_values[metric] is not None else "not_identifiable"}
        for metric in before_values])
    directory = Path(output_dir) / "07-integration-quality"
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, frame, index in (("metric_comparison", table, False), ("cell_coverage", coverage, True),
                               ("assessment_cells", selected, True),
                               ("batch_asw_by_cell_type", pd.DataFrame([{**row, "stage": stage} for stage, rows in
                                    (("before", before_labels), ("after", after_labels)) for row in rows]), False)):
        filename = directory / f"{name}.csv"
        frame.to_csv(filename, index=index)
        paths.append(str(filename))
    audit = {"backend": "scib", "versions": {name: version(name) for name in ("scib", "scikit-learn", "scanpy", "numpy", "scipy")},
        "parameters": params, "before_rep": before_key, "after_rep": after_key,
        "source_cells": data.n_obs, "retained_cells": len(retained), "asw_cells": len(selected),
        "sampling": "proportional cell-type/batch sampling, at least one per stratum; original cell IDs exported",
        "seed": seed, "graph_neighbors": min(neighbors, len(selected) - 1), "scopes": scopes,
        "before_dimensions": before.shape[1], "after_dimensions": None if graph_mode else after.shape[1],
        "coordinate_sha256": {"before": hashlib.sha256(before.tobytes()).hexdigest(),
                              "after": None if graph_mode else hashlib.sha256(after.tobytes()).hexdigest()},
        "scores": {"before": before_values, "after": after_values}, "warnings": warnings,
        "metric_definitions": {"label_asw": "(cell-type silhouette + 1)/2, averaged across sampled cells",
            "batch_asw": "mean across evaluable cell types of mean(1-abs(batch silhouette)) within each type",
            "graph_connectivity": "mean across retained cell types of largest strongly connected component fraction"}}
    audit_path = directory / "assessment.json"
    audit_path.write_text(json.dumps(audit, indent=2, allow_nan=False), encoding="utf-8")
    paths.append(str(audit_path))
    figure, axes = plt.subplots(1, 3, figsize=(11, 3.5))
    for axis, (metric, title) in zip(axes, (("label_asw", "Cell-type separation"), ("batch_asw", "Within-type batch mixing"), ("graph_connectivity", "Graph connectivity"))):
        values = [before_values[metric], after_values[metric]]
        axis.plot([0, 1], [np.nan if value is None else value for value in values], "o-", color="#007aff")
        for i, value in enumerate(values):
            axis.annotate("Unavailable" if value is None else f"{value:.3f}", (i, .5 if value is None else value),
                          xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8)
        axis.set(xticks=[0, 1], xticklabels=["Before", "After"], ylim=(-.04, 1.15), xlim=(-.4, 1.4), title=title)
        axis.spines[["top", "right"]].set_visible(False)
    figure.suptitle("Integration diagnostics (not a full benchmark or significance test)", fontsize=10)
    figure.tight_layout()
    figure_path = directory / "integration_quality.pdf"
    figure.savefig(figure_path)
    plt.close(figure)
    if progress:
        progress.step_complete("Integration assessment saved; data and downstream analyses remain unchanged.")
    return table, audit, paths, str(figure_path), warnings
