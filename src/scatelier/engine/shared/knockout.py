"""Bounded raw-count input and strict scTenifold result contracts."""

import numpy as np
import pandas as pd
from scipy import sparse

from scatelier.engine.shared.gene_sets import resolve_gene_sets
from scatelier.engine.shared.i18n import t


def prepare_input(adata, params, targets):
    if adata is None or getattr(adata, "isbacked", False):
        raise ValueError(t("Virtual KO requires an in-memory population, not automatic loading of a large dataset."))
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError(t("Virtual KO needs unique cell and feature IDs."))
    n_top, cap, seed = (int(params.get(key, default)) for key, default in (("n_top_genes", 500), ("max_cells", 500), ("random_seed", 42)))
    if not 20 <= n_top <= 1500 or not 20 <= cap <= 5000 or not 0 <= seed < 2**31:
        raise ValueError(t("Use 20-1500 genes, 20-5000 cells and a seed between 0 and 2147483647."))
    column, population = str(params.get("annotation_col", "") or ""), str(params.get("population", "") or "")
    selection = pd.DataFrame(index=adata.obs_names)
    selection["selected"] = False
    selection["reason"] = "outside_population"
    if column:
        if column not in adata.obs or not population:
            raise ValueError(t("Choose an existing annotation column and an exact population before virtual KO."))
        labels = adata.obs[column].astype("string")
        mask = (labels == population).fillna(False).to_numpy(dtype=bool)
        selection["population_label"] = labels.fillna("")
    elif population:
        raise ValueError(t("Choose an existing annotation column and an exact population before virtual KO."))
    else:
        mask = np.ones(adata.n_obs, dtype=bool)
    cells = np.flatnonzero(mask)
    if len(cells) < 20:
        raise ValueError(t("Virtual KO needs at least 20 cells in the selected population."))
    selection.loc[adata.obs_names[cells], "reason"] = "not_sampled"
    if len(cells) > cap:
        cells = np.sort(np.random.default_rng(seed).choice(cells, cap, replace=False))
    source = "layers/counts" if "counts" in adata.layers else "X"
    if source == "X" and "log1p" in adata.uns:
        raise ValueError(t("Virtual KO requires raw nonnegative integer counts. Keep them in layers/counts; normalized expression is not accepted."))
    matrix = adata.layers["counts"] if "counts" in adata.layers else adata.X
    matrix = matrix[cells, :].astype(np.float64)
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if not np.isfinite(values).all() or np.any(values < 0) or not np.allclose(values, np.rint(values), rtol=0, atol=1e-6):
        raise ValueError(t("Virtual KO requires raw nonnegative integer counts. Keep them in layers/counts; normalized expression is not accepted."))
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    nonzero = totals > 0
    selection.loc[adata.obs_names[cells[~nonzero]], "reason"] = "zero_library"
    cells, matrix, totals = cells[nonzero], matrix[nonzero], totals[nonzero]
    if len(cells) < 20:
        raise ValueError(t("Virtual KO needs at least 20 cells with nonzero count libraries."))
    selection.loc[adata.obs_names[cells], "selected"] = True
    selection.loc[adata.obs_names[cells], "reason"] = "selected"
    mapped, records = resolve_gene_sets(adata.var, {query: [query] for query in targets}, minimum=1)
    mappings, target_ids = [], []
    for record in records:
        query = record["gene_set"]
        if query not in mapped:
            reason = "ambiguous" if record["ambiguous_symbols"] else "missing"
            raise ValueError(t("Target {gene} is missing or ambiguous; use its exact current feature ID.").format(gene=query) + f" ({reason})")
        feature = mapped[query][0]
        mappings.append({"query": query, "feature_id": feature})
        if feature not in target_ids:
            target_ids.append(feature)
    # Rank within the actual sample, but pass raw counts to the backend.
    if sparse.issparse(matrix):
        ranked = sparse.diags(1e4 / totals) @ matrix.tocsr()
        ranked.data = np.log1p(ranked.data)
        mean = np.asarray(ranked.mean(axis=0)).ravel()
        variance = np.maximum(np.asarray(ranked.multiply(ranked).mean(axis=0)).ravel() - mean**2, 0)
        raw_variance = np.maximum(np.asarray(matrix.multiply(matrix).mean(axis=0)).ravel() - np.asarray(matrix.mean(axis=0)).ravel()**2, 0)
    else:
        ranked = np.log1p(np.asarray(matrix) * (1e4 / totals[:, None]))
        variance, raw_variance = ranked.var(axis=0), np.asarray(matrix).var(axis=0)
    expressed = np.asarray(matrix.sum(axis=0)).ravel() > 0
    eligible = expressed & (raw_variance > 1e-12)
    indices = adata.var_names.get_indexer(target_ids)
    if not eligible[indices].all():
        raise ValueError(t("A target is unexpressed or constant in the sampled population. Review the population or cell cap."))
    if int(eligible.sum()) < 20:
        raise ValueError(t("At least 20 expressed, variable genes are required for network construction."))
    order = np.argsort(-variance, kind="stable")
    chosen = list(dict.fromkeys([*indices, *(int(i) for i in order if eligible[i])]))[:n_top]
    panel = matrix[:, chosen]
    if sparse.issparse(panel):
        panel = panel.toarray()
    expression = pd.DataFrame(np.asarray(panel).T, index=adata.var_names[chosen].astype(str), columns=adata.obs_names[cells].astype(str))
    if "gene" in expression.columns:
        raise ValueError(t("Cell ID 'gene' conflicts with the backend QC helper. Rename this cell ID before virtual KO."))
    if (expression.sum(axis=0) <= 0).any():
        raise ValueError(t("A sampled cell has no counts in the chosen gene panel. Increase the panel or review the population."))
    settings = {"counts_source": source, "annotation_col": column, "population": population,
        "seed": seed, "max_cells": cap, "requested_genes": n_top, "n_input_cells": len(cells), "n_input_genes": len(chosen),
        "ranking": "variance of library-normalized log1p counts in sampled population; targets forced into panel",
        "dense_memory_estimate_mib": round(len(chosen)**2 * 8 * 30 / 1024**2, 2)}
    return expression, target_ids, selection, mappings, settings


def result_columns(frame):
    columns = frame.columns
    return {"gene": next((c for c in ("Gene", "gene", "genes") if c in columns), None),
        "z": next((c for c in ("Z", "z", "zscore") if c in columns), None),
        "fc": next((c for c in ("FC", "fc") if c in columns), None),
        "padj": next((c for c in ("adjusted p-value", "p.adj", "p_adj", "padj") if c in columns), None),
        "p": next((c for c in ("p-value", "p.value", "p_value", "pval") if c in columns), None)}


def validate_result(frame, genes):
    cols = result_columns(frame)
    if any(cols[key] is None for key in ("gene", "fc", "padj")):
        raise ValueError("Backend output needs gene IDs, unsigned network FC and adjusted P values.")
    ids = frame[cols["gene"]].astype(str)
    if not ids.is_unique or set(ids) != set(map(str, genes)):
        raise ValueError("Backend gene IDs differ from the audited input panel.")
    for key in ("fc", "padj", "p", "z"):
        if cols[key] is None:
            continue
        values = pd.to_numeric(frame[cols[key]], errors="coerce").to_numpy()
        if not np.isfinite(values).all() or (key in {"padj", "p"} and ((values < 0) | (values > 1)).any()) or (key == "fc" and (values < 0).any()):
            raise ValueError("Backend scores must be finite with nonnegative network FC and P values in [0, 1].")
        frame[cols[key]] = values
