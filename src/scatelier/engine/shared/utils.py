"""Shared matrix, label and input helpers; unused legacy heuristics were removed."""

from __future__ import annotations

import numpy as np
from scipy.sparse import issparse


def safe_toarray(X):
    """Convert sparse or dense matrix to numpy array safely."""
    if issparse(X):
        return X.toarray()
    return np.array(X)


def add_combined_label(adata, cluster_key, label_map, new_key="cluster_label"):
    """Create combined 'number-name' label column for UMAP plotting."""
    adata.obs[new_key] = adata.obs[cluster_key].astype(str)
    for cl, name in label_map.items():
        mask = adata.obs[cluster_key] == cl
        short_name = name.replace(" (subset_", "s").replace(")", "").replace(" ", "_")[:30]
        adata.obs.loc[mask, new_key] = f"{cl}-{short_name}"
    return new_key


def sanitize_gene_list(genes, var_names) -> list[str]:
    """Filter gene list to only genes present in the dataset."""
    var_set = set(var_names)
    return [g for g in genes if g in var_set]


def gene_set_expression(adata, gene_list, layer=None) -> np.ndarray:
    """Compute mean expression of a gene set per cell."""
    genes_present = sanitize_gene_list(gene_list, adata.var_names)
    if not genes_present:
        return np.zeros(adata.n_obs)
    X = adata[:, genes_present].layers[layer] if layer else adata[:, genes_present].X
    return np.array(X.mean(axis=1)).flatten()


def ensure_dir(path: str) -> str:
    import os
    os.makedirs(path, exist_ok=True)
    return path


def validate_fuzzy_graph(graph, n_cells, name="Neighbor graph"):
    """Reject corrupted integration graphs before reuse or interpretation."""
    if not issparse(graph) or graph.shape != (n_cells, n_cells):
        raise ValueError(f"{name}: invalid fuzzy graph; expected a sparse cell-by-cell matrix.")
    weights = graph.tocsr(copy=False).data
    if (np.iscomplexobj(weights) or not np.isfinite(weights).all()
        or (weights < 0).any() or (weights > 1 + 1e-5).any()):
        raise ValueError(f"{name}: invalid fuzzy graph; expected finite edge weights in [0, 1].")


def parse_gene_input(text: str) -> list[str]:
    parts = []
    for x in (text or "").replace("\r", "\n").replace(",", "\n").split("\n"):
        x = x.strip()
        if x:
            parts.append(x)
    out, seen = [], set()
    for g in parts:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out
