"""Auditable sampling, symbol mapping and exploratory ligand-receptor inference."""

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import false_discovery_control

from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.lr_resources import CANONICAL_LR_PAIRS


def prepare_communication(adata, celltype_col, minimum=10, maximum=500, seed=123, block_col=""):
    if adata is None or getattr(adata, "isbacked", False):
        raise ValueError(t("Communication analysis requires an in-memory dataset; the input was not loaded or copied automatically."))
    if celltype_col not in adata.obs or not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError(t("Select an existing label column and unique cell/feature IDs before communication analysis."))
    if not 1 <= minimum <= maximum or maximum > 5000:
        raise ValueError("Check the minimum and maximum cells per group (maximum 5000).")
    raw_labels = adata.obs[celltype_col].astype("string").fillna("")
    labels = raw_labels.str.strip()
    if raw_labels.groupby(labels).nunique().gt(1).any():
        raise ValueError("Distinct labels collapse after whitespace trimming. Review labels before analysis.")
    missing = labels.str.casefold().isin({"", "unknown", "unassigned", "unresolved", "not_in_population", "not_in_lineage"})
    audit = pd.DataFrame({"original_label": raw_labels, "cell_type": labels, "block": "all", "selected": False, "reason": ""}, index=adata.obs_names)
    audit.loc[missing, "reason"] = "missing_or_unreviewed_label"
    if block_col:
        if block_col not in adata.obs:
            raise ValueError("Permutation block column not found: " + str(block_col))
        blocks = adata.obs[block_col].astype("string").fillna("").str.strip()
        audit["block"] = blocks
        audit.loc[~missing & blocks.eq(""), "reason"] = "missing_block"
    available = audit.reason.eq("")
    counts = audit.loc[available, "cell_type"].value_counts()
    valid = sorted(counts[counts >= minimum].index)
    audit.loc[available & ~audit.cell_type.isin(valid), "reason"] = "below_minimum_group"
    if len(valid) < 2:
        raise ValueError(t("Communication analysis needs at least two reviewed groups with enough cells."))
    rng = np.random.default_rng(seed)
    selected = []
    for label in valid:
        members = audit.loc[audit.reason.eq("") & audit.cell_type.eq(label)].sort_index()
        strata = list(members.groupby("block", sort=True).groups.values())
        sizes = np.asarray([len(items) for items in strata])
        limit = min(maximum, len(members))
        if len(strata) > limit:
            raise ValueError("More sample strata than the per-group cell limit; increase the limit.")
        expected = sizes * limit / sizes.sum()
        quotas = np.maximum(1, np.floor(expected).astype(int))
        while quotas.sum() > limit:
            quotas[np.argmax(np.where(quotas > 1, quotas - expected, -np.inf))] -= 1
        while quotas.sum() < limit:
            quotas[np.argmax(np.where(quotas < sizes, expected - quotas, -np.inf))] += 1
        for members, quota in zip(strata, quotas):
            selected.extend(rng.choice(np.asarray(members), int(quota), replace=False).tolist())
    selected = pd.Index(sorted(selected))
    if block_col and not any(audit.loc[members, "cell_type"].nunique() > 1
                             for members in audit.loc[selected].groupby("block").groups.values()):
        raise ValueError(t("No labels can be exchanged within the selected blocks. Review sample confounding; no permutation result was fabricated."))
    audit.loc[audit.reason.eq(""), "reason"] = "sampled_out"
    audit.loc[selected, "selected"], audit.loc[selected, "reason"] = True, "selected"
    indices = adata.obs_names.get_indexer(selected)
    source = next((key for key in ("lognorm", "counts") if key in adata.layers), "X")
    matrix = adata.X if source == "X" else adata.layers[source]
    matrix = matrix[indices, :].astype(np.float32, copy=True)
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix).ravel()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(t("Communication analysis needs nonnegative counts or unscaled log-normalized expression, not residuals."))
    integer_like = np.allclose(values, np.rint(values), rtol=0, atol=1e-6)
    normalize = source == "counts" or (source == "X" and integer_like)
    if source == "counts" and not integer_like:
        raise ValueError("The counts layer contains noninteger values.")
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Some sampled cells have no expression; review QC before communication analysis.")
    if normalize:
        if sparse.issparse(matrix):
            matrix = sparse.diags(10000 / totals).dot(matrix).tocsr()
            matrix.data = np.log1p(matrix.data)
        else:
            matrix = np.log1p(matrix * (10000 / totals[:, None]))
    # Normalize on the original library totals before removing ambiguous feature symbols.
    candidates = [key for key in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol", "name") if key in adata.var]
    queries = {gene for pair in CANONICAL_LR_PAIRS for gene in pair}
    def quality(key):
        values = adata.var[key].astype("string").fillna("").str.strip()
        return len(set(values) & queries), int(values.ne("").sum())
    column = max(candidates, key=quality) if candidates else None
    symbols = adata.var[column].astype("string").fillna("").str.strip() if column else pd.Series(adata.var_names, index=adata.var_names, dtype="string")
    if column:
        symbols = symbols.where(symbols.ne(""), pd.Series(adata.var_names, index=adata.var_names))
    duplicate = symbols.str.casefold().duplicated(keep=False)
    keep = symbols.ne("") & ~duplicate
    mapping = pd.DataFrame({"feature_id": adata.var_names, "symbol": symbols.to_numpy(), "included": keep.to_numpy(),
        "reason": np.where(duplicate, "ambiguous_symbol", np.where(symbols.eq(""), "missing_symbol", "included"))})
    if keep.sum() < 2:
        raise ValueError("Fewer than two unambiguous feature symbols remain.")
    work = anndata.AnnData(X=matrix[:, keep.to_numpy()], obs=audit.loc[selected, ["cell_type", "block"]].copy(),
        var=pd.DataFrame({"feature_id": adata.var_names[keep]}, index=symbols[keep].astype(str).to_numpy()))
    work.obs["cell_type"] = work.obs.cell_type.astype(str)
    codes = {label: f"group{index:04d}" for index, label in enumerate(valid)}
    work.obs["encoded_group"] = pd.Categorical(work.obs.cell_type.map(codes))
    info = {"expression_source": source, "normalized_from_counts": bool(normalize), "symbol_column": column,
        "n_input_cells": adata.n_obs, "n_sampled_cells": work.n_obs, "n_features": work.n_vars,
        "n_excluded_features": int((~keep).sum()), "groups": valid, "group_codes": codes, "sample_seed": seed,
        "block_column": block_col, "selection_order": "cell-ID sorted; proportional within group/block, at least one per stratum"}
    return work, audit, mapping, info


def permutation_prepared(data, pairs, n_permutations=200, seed=123, alpha=.05, expr_prop=.1, blocked=False):
    if not 1 <= n_permutations <= 100000 or not 0 <= alpha <= 1 or not 0 <= expr_prop <= 1:
        raise ValueError("Check permutations, FDR and expression proportion.")
    coverage, matched = [], []
    for ligand, receptor in dict.fromkeys(pairs):
        present = ligand in data.var_names and receptor in data.var_names
        coverage.append({"ligand": ligand, "receptor": receptor, "matched": present,
                         "reason": "matched" if present else "missing_or_ambiguous_symbol"})
        if present:
            matched.append((ligand, receptor))
    if not matched:
        raise ValueError(t("No illustrative ligand-receptor pairs match unambiguous feature symbols. This is not evidence of absent communication."))
    genes = list(dict.fromkeys(gene for pair in matched for gene in pair))
    positions = data.var_names.get_indexer(genes)
    expression = data.X[:, positions]
    expression = expression.toarray() if sparse.issparse(expression) else np.asarray(expression)
    expression = np.asarray(expression, dtype=float)
    groups = sorted(data.obs.cell_type.unique())
    code = {label: index for index, label in enumerate(groups)}
    labels = data.obs.cell_type.map(code).to_numpy(dtype=int)
    counts = np.bincount(labels, minlength=len(groups))
    def means(codes):
        result = np.zeros((len(groups), len(genes)))
        np.add.at(result, codes, expression)
        return result / counts[:, None]
    group_means = means(labels)
    proportions = np.zeros_like(group_means)
    np.add.at(proportions, labels, expression > 0)
    proportions /= counts[:, None]
    edges = [(source, target) for source in range(len(groups)) for target in range(len(groups)) if source != target]
    source, target = np.asarray(edges).T
    gene_indices = {gene: index for index, gene in enumerate(genes)}
    lig = np.asarray([gene_indices[pair[0]] for pair in matched])
    rec = np.asarray([gene_indices[pair[1]] for pair in matched])
    observed = group_means[source[:, None], lig] * group_means[target[:, None], rec]
    strata = [np.flatnonzero(data.obs.block.to_numpy() == block) for block in sorted(data.obs.block.unique())] if blocked else [np.arange(data.n_obs)]
    if not any(np.unique(labels[indices]).size > 1 for indices in strata):
        raise ValueError(t("No labels can be exchanged within the selected blocks. Review sample confounding; no permutation result was fabricated."))
    rng, exceed = np.random.default_rng(seed), np.zeros_like(observed, dtype=np.int64)
    for _ in range(n_permutations):
        shuffled = labels.copy()
        for indices in strata:
            shuffled[indices] = rng.permutation(labels[indices])
        null = means(shuffled)
        exceed += null[source[:, None], lig] * null[target[:, None], rec] >= observed
    pvalues = (exceed + 1) / (n_permutations + 1)
    adjusted = false_discovery_control(pvalues.ravel(), method="bh").reshape(pvalues.shape)
    rows = []
    for edge, (s, r) in enumerate(edges):
        for pair, (ligand, receptor) in enumerate(matched):
            detection = proportions[s, lig[pair]] >= expr_prop and proportions[r, rec[pair]] >= expr_prop
            rows.append({"source": groups[s], "target": groups[r], "ligand": ligand, "receptor": receptor,
                "lr_pair": ligand + "-" + receptor, "coexpression_score": observed[edge, pair],
                "ligand_expr": group_means[s, lig[pair]], "receptor_expr": group_means[r, rec[pair]],
                "ligand_prop": proportions[s, lig[pair]], "receptor_prop": proportions[r, rec[pair]],
                "passes_expression": bool(detection), "p_value": pvalues[edge, pair], "p_adj": adjusted[edge, pair],
                "significant": bool(detection and observed[edge, pair] > 0 and adjusted[edge, pair] <= alpha),
                "n_permutations": n_permutations})
    result = pd.DataFrame(rows).sort_values(["p_adj", "coexpression_score", "source", "target", "lr_pair"], ascending=[True, False, True, True, True]).reset_index(drop=True)
    evidence = {"n_permutations": n_permutations, "permutation_seed": seed, "pvalue_floor": 1 / (n_permutations + 1),
        "fdr_method": "BH over every mapped LR x directed non-self group edge, including zero scores",
        "n_hypotheses": len(result), "blocked": blocked, "alpha": alpha, "expression_proportion": expr_prop,
        "scope": "Cell-label permutation of illustrative mean-expression products; not donor-level or causal inference"}
    dense = pd.DataFrame(expression, index=data.obs_names, columns=genes)
    return result, pd.DataFrame(coverage), dense, evidence


def run_lr_permutation_test(adata, lr_pairs, celltype_col="cell_type", n_permutations=1000,
                            min_cells_per_group=10, max_cells_per_group=500,
                            random_seed=123, fdr_threshold=.05, expression_proportion=.1, block_col=""):
    data, _, _, _ = prepare_communication(adata, celltype_col, min_cells_per_group, max_cells_per_group, random_seed, block_col)
    result, _, _, evidence = permutation_prepared(data, lr_pairs, n_permutations, random_seed, fdr_threshold, expression_proportion, bool(block_col))
    result["max_cells_per_group"] = max_cells_per_group
    result.attrs["provenance"] = evidence
    return result


def liana_prepared(data, resource, minimum=10, permutations=200, seed=123, expr_prop=.1):
    import liana as li
    groups = list(data.obs.encoded_group.cat.categories)
    edges = pd.DataFrame([(s, r) for s in groups for r in groups if s != r], columns=["source", "target"])
    options = {"groupby": "encoded_group", "use_raw": False, "layer": None, "inplace": False,
        "resource_name": "consensus", "min_cells": minimum, "n_perms": permutations, "seed": seed,
        "expr_prop": expr_prop, "n_jobs": 1, "de_method": "t-test", "aggregate_method": "rra"}
    # LIANA writes temporary layers; isolate mutable state without copying the input's raw/layers.
    work = anndata.AnnData(X=data.X.copy(), obs=data.obs.copy(), var=data.var.copy())
    result = li.mt.rank_aggregate(work, resource=resource, groupby_pairs=edges, verbose=False, **options)
    if result is None or not isinstance(result, pd.DataFrame):
        raise ValueError("LIANA returned no result table.")
    required = {"source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"}
    if not required.issubset(result):
        raise ValueError("LIANA returned an unsupported result schema.")
    if not result.empty:
        for key in ("magnitude_rank", "specificity_rank"):
            if not pd.to_numeric(result[key], errors="coerce").between(0, 1).all():
                raise ValueError("LIANA returned invalid consensus ranks.")
        names = dict(zip(data.obs.encoded_group.astype(str), data.obs.cell_type))
        for key in ("source", "target"):
            result[key] = result[key].astype(str).map(names)
        if result[["source", "target"]].isna().any().any():
            raise ValueError("LIANA returned unknown cell-group identifiers.")
    return result, options


def run_liana_consensus(adata, celltype_col="cell_type", methods=None):
    if methods:
        raise ValueError("Custom LIANA method subsets are not supported; the argument was not silently ignored.")
    import liana as li
    data, _, _, _ = prepare_communication(adata, celltype_col, minimum=5)
    result, _ = liana_prepared(data, li.rs.select_resource("consensus"), minimum=5)
    return result
