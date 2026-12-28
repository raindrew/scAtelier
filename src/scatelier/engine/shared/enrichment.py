"""Auditable prerank preparation and gene-set overlap, without invented scores."""

from collections import defaultdict

import numpy as np
import pandas as pd


BUILTIN_GENE_SETS = {
    "Interferon_Response": ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "CXCL10", "IRF7"],
    "Cell_Cycle_Proliferation": ["MKI67", "TOP2A", "STMN1", "TYMS", "HMGB2", "PCNA", "UBE2C", "CENPF", "MCM5"],
    "Schwann_Myelination": ["SOX10", "S100B", "MPZ", "PLP1", "PMP22", "ERBB3", "NGFR", "MBP"],
    "T_Cell_Activation": ["CD3D", "CD3E", "TRAC", "IL7R", "NKG7", "GZMB", "CCR7", "LTB"],
    "Myeloid_Inflammation": ["LYZ", "CST3", "LST1", "AIF1", "FCGR3A", "MS4A7", "S100A8", "S100A9"],
    "Fibroblast_ECM": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "VIM", "ACTA2"],
}


def prepare_ranking(table, gene_sets, metric="Z"):
    gene_column = next((key for key in ("gene", "names", "feature_id") if key in table), None)
    if gene_column is None:
        raise ValueError("The DEG table has no explicit gene/feature identifier column.")
    score_columns = ("Z", "z", "zscore", "scores", "stat") if metric == "Z" else ("log2FC", "avg_log2FC", "logfoldchanges")
    score_column = next((key for key in score_columns if key in table), None)
    if score_column is None:
        raise ValueError(f"No unambiguous signed column is available for ranking metric {metric}; no p-values or raw FC ratios are substituted.")
    original = table[gene_column].astype("string").fillna("").str.strip()
    queries = {str(gene) for genes in gene_sets.values() for gene in genes}
    query_keys = {gene.casefold() for gene in queries}
    alternatives = {gene_column: original}
    for column in ("gene_symbol", "gene_symbols", "gene_names", "feature_name", "symbol"):
        if column in table:
            symbols = table[column].astype("string").fillna("").str.strip()
            alternatives[column] = symbols.where(symbols.ne(""), original)
    # Prefer the identifier style actually used by the selected collection; exact IDs win ties.
    identifier_column = max(alternatives, key=lambda key: len(set(alternatives[key].str.casefold()) & query_keys))
    identifiers = alternatives[identifier_column]
    scores = pd.to_numeric(table[score_column], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    finite = np.isfinite(scores)
    missing = identifiers.eq("").to_numpy(dtype=bool)
    duplicate = identifiers.duplicated(keep=False).to_numpy() & ~missing
    tested = np.ones(len(table), dtype=bool)
    pvalue_column = next((column for column in ("pvals", "pvalue") if column in table), None)
    if pvalue_column:
        tested = pd.to_numeric(table[pvalue_column], errors="coerce").between(0, 1).fillna(False).to_numpy(dtype=bool)
    included = finite & ~missing & ~duplicate & tested
    reasons = np.full(len(table), "", dtype=object)
    reasons[~finite] = "nonfinite_score"
    reasons[missing] = "missing_identifier"
    reasons[duplicate] = "duplicate_identifier"
    reasons[~tested] = "untestable_pvalue"
    audit = pd.DataFrame({"feature_id": original, "identifier": identifiers, "score": scores,
                          "included": included, "exclusion_reason": reasons})
    rank = audit.loc[included, ["identifier", "score"]].rename(columns={"identifier": "gene"})
    rank = rank.sort_values(["score", "gene"], ascending=[False, True], kind="stable").reset_index(drop=True)
    if len(rank) < 3 or rank.score.nunique() < 2:
        raise ValueError("Fewer than three unique finite genes, or no ranking variation, remain after identifier checks.")
    ties = int(rank.score.duplicated(keep=False).sum())
    settings = {"feature_column": gene_column, "identifier_column": identifier_column, "score_column": score_column,
        "input_rows": len(table), "ranked_genes": len(rank), "excluded_rows": int((~included).sum()),
        "duplicate_identifier_rows": int(duplicate.sum()), "nonfinite_score_rows": int((~finite).sum()),
        "untestable_pvalue_rows": int((~tested).sum()),
        "tied_score_rows": ties, "tie_order": "score descending, identifier ascending; no jitter",
        "duplicate_policy": "Exclude all rows sharing a chosen identifier; never average test statistics",
        "direction": "Positive ranking favors DEG Set1; negative ranking favors Set2"}
    return rank, audit, settings


def match_gene_sets(rank, gene_sets, minimum, maximum):
    direct = set(rank.gene)
    aliases = defaultdict(set)
    for gene in direct:
        aliases[gene.casefold()].add(gene)
    eligible, coverage = {}, []
    for name, genes in gene_sets.items():
        matched = set()
        ambiguous = 0
        for gene in dict.fromkeys(genes):
            if gene in direct:
                matched.add(gene)
            else:
                choices = aliases.get(str(gene).casefold(), set())
                if len(choices) == 1:
                    matched.update(choices)
                elif len(choices) > 1:
                    ambiguous += 1
        reason = "" if minimum <= len(matched) <= maximum and len(matched) < len(rank) else (
            "below_minimum" if len(matched) < minimum else "above_maximum" if len(matched) > maximum else "entire_ranked_universe")
        if not reason:
            eligible[name] = sorted(matched)
        coverage.append({"gene_set": name, "source_genes": len(set(genes)), "matched_genes": len(matched),
                         "ambiguous_queries": ambiguous, "eligible": not bool(reason), "exclusion_reason": reason})
    return eligible, pd.DataFrame(coverage)
