"""Replicate-aware aggregation and identifiable DESeq2 study designs."""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.sparse import issparse


@dataclass
class PseudobulkDesign:
    counts: pd.DataFrame
    metadata: pd.DataFrame
    formula: str
    matrix: pd.DataFrame
    warnings: list[str] = field(default_factory=list)
    covariate_columns: dict[str, str] = field(default_factory=dict)


def prepare_pseudobulk(adata, cells_1, cells_2, params=None):
    """Aggregate technical captures within donor/condition; never count cells as replicates."""
    from formulaic import model_matrix

    params = params or {}
    replicate = params.get("replicate_col", "")
    if not replicate or replicate not in adata.obs:
        raise ValueError("Select the biological replicate column (patient/donor), not a capture-library or cell ID.")
    paired = bool(params.get("paired_design", False))
    minimum = int(params.get("min_cells_per_replicate", 10))
    if minimum < 1:
        raise ValueError("The minimum cells per biological replicate must be positive.")
    covariates = params.get("covariates", "")
    if isinstance(covariates, str):
        covariates = [name.strip() for name in covariates.split(",") if name.strip()]
    covariates = list(dict.fromkeys(covariates))
    missing = [name for name in covariates if name not in adata.obs]
    if missing:
        raise ValueError("Covariate columns not found: " + ", ".join(missing))
    if replicate in covariates:
        raise ValueError("The replicate column cannot also be a covariate; use paired design to block by donor.")
    if set(cells_1) & set(cells_2):
        raise ValueError("The two comparison groups contain overlapping cells.")
    cells = list(cells_1) + list(cells_2)
    observations = adata.obs.loc[cells].copy()
    observations["_condition"] = ["Set1"] * len(cells_1) + ["Set2"] * len(cells_2)
    if observations[[replicate, *covariates]].isna().any().any():
        raise ValueError("Replicate IDs and covariates must be complete; missing metadata cannot be inferred.")
    observations["_replicate"] = observations[replicate].astype(str)
    if observations["_replicate"].str.strip().eq("").any():
        raise ValueError("Biological replicate IDs cannot be empty.")
    sample_sizes = observations.groupby(["_replicate", "_condition"], observed=True).size()
    if sample_sizes.max() == 1:
        raise ValueError("Each replicate has one cell. Select biological donors rather than cell barcodes.")
    warnings = []
    eligible = sample_sizes[sample_sizes >= minimum]
    if len(eligible) < len(sample_sizes):
        warnings.append(f"Excluded {len(sample_sizes) - len(eligible)} donor/condition aggregates below {minimum} cells.")
    present = eligible.reset_index().groupby("_replicate", observed=True)["_condition"].nunique()
    repeated = present[present == 2].index
    if paired:
        incomplete = present[present != 2].index
        if len(incomplete) and not params.get("drop_incomplete_pairs", False):
            raise ValueError("Incomplete donor pairs remain. Review the sample design or explicitly exclude incomplete pairs in Advanced Options.")
        if len(repeated) < 2:
            raise ValueError("Paired analysis needs at least two complete biological donor pairs.")
        if len(incomplete):
            warnings.append(f"Explicitly excluded {len(incomplete)} donors without a complete pair.")
        eligible = eligible.loc[eligible.index.get_level_values(0).isin(repeated)]
    elif len(repeated):
        raise ValueError("The same donor occurs in both groups. Enable paired design instead of treating repeated samples as independent.")

    if "counts" in adata.layers:
        matrix, genes = adata.layers["counts"], adata.var_names.astype(str)
    elif adata.raw is not None:
        matrix, genes = adata.raw.X, adata.raw.var_names.astype(str)
    else:
        raise ValueError("Pseudobulk requires raw integer counts in layers['counts'] or adata.raw.")
    rows, metadata_rows = [], []
    covariate_map = {f"covariate_{i}": column for i, column in enumerate(covariates)}
    for donor, condition in eligible.index:
        selected = observations[(observations["_replicate"] == donor) & (observations["_condition"] == condition)]
        positions = adata.obs_names.get_indexer(selected.index)
        summed = np.zeros(len(genes), dtype=np.float64)
        for start in range(0, len(positions), 512):
            block = matrix[positions[start:start + 512], :]
            values = block.data if issparse(block) else np.asarray(block).ravel()
            if not np.isfinite(values).all() or (values < 0).any() or not np.allclose(values, np.rint(values), rtol=0, atol=1e-6):
                raise ValueError("Pseudobulk input must contain finite non-negative integer counts before aggregation.")
            summed += np.asarray(block.sum(axis=0, dtype=np.float64)).ravel()
        if not summed.sum():
            raise ValueError(f"A donor/condition aggregate contains no counts: {donor}, {condition}.")
        identifier = f"pb_{len(rows):04d}"
        rows.append(pd.Series(summed, index=genes, name=identifier))
        record = {"aggregate_id": identifier, "donor": str(donor), "condition": condition, "n_cells": len(selected)}
        for alias, column in covariate_map.items():
            unique = selected[column].unique()
            if len(unique) != 1:
                raise ValueError(f"Covariate '{column}' varies within a donor/condition aggregate; resolve the experimental unit first.")
            record[alias] = unique[0]
        metadata_rows.append(record)
    if not rows:
        raise ValueError("No biological replicate aggregates meet the minimum cell count.")
    counts = pd.DataFrame(rows).round().astype(np.int64)
    metadata = pd.DataFrame(metadata_rows).set_index("aggregate_id")
    rep_counts = metadata["condition"].value_counts()
    if any(rep_counts.get(condition, 0) < 2 for condition in ("Set1", "Set2")):
        raise ValueError("At least two independent biological replicates per group are required.")
    if rep_counts.min() < 3:
        warnings.append("Fewer than three biological replicates per group; uncertainty is high.")
    metadata["condition"] = pd.Categorical(metadata["condition"], categories=["Set2", "Set1"])
    for alias, source in covariate_map.items():
        if pd.api.types.is_numeric_dtype(adata.obs[source]):
            metadata[alias] = pd.to_numeric(metadata[alias])
        else:
            metadata[alias] = pd.Categorical(metadata[alias].astype(str))
    terms = (["donor"] if paired else []) + list(covariate_map) + ["condition"]
    formula = "~ " + " + ".join(terms)
    design_matrix = pd.DataFrame(model_matrix(formula, metadata))
    if not np.isfinite(design_matrix.to_numpy()).all():
        raise ValueError("The design contains non-finite covariate values.")
    rank = np.linalg.matrix_rank(design_matrix.to_numpy(dtype=float))
    if rank < design_matrix.shape[1]:
        raise ValueError("The study design is confounded: condition, donor, or covariates cannot be separated. Remove redundant covariates or revise the experiment.")
    if len(metadata) <= design_matrix.shape[1]:
        raise ValueError("The design has no residual degrees of freedom; more biological replicates are required.")
    keep_genes = (counts.sum(axis=0) >= int(params.get("min_pseudobulk_counts", 10)))
    counts = counts.loc[:, keep_genes]
    if counts.shape[1] < 2:
        raise ValueError("Too few expressed genes remain after pseudobulk filtering.")
    if len(genes) < 1000:
        warnings.append(f"Input contains only {len(genes)} features; results are limited to this gene panel and cannot represent genome-wide differential expression.")
    if len(metadata) - design_matrix.shape[1] < 3:
        warnings.append("Fewer than three residual degrees of freedom; dispersion and significance estimates need cautious interpretation.")
    return PseudobulkDesign(counts, metadata, formula, design_matrix, warnings, covariate_map)
