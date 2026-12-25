"""Small, auditable GMT imports and unambiguous symbol-to-feature resolution."""

import csv
from collections import defaultdict
from pathlib import Path

import pandas as pd


def read_gene_sets(filename, *, max_bytes=8 * 1024**2, max_sets=200):
    path = Path(filename)
    if path.stat().st_size > max_bytes:
        raise ValueError(f"Gene-set files must be at most {max_bytes // 1024**2} MiB; select a focused GMT collection.")
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row:
                continue
            if len(row) < 3 or not row[0].strip():
                raise ValueError(f"GMT line {number} needs a name, description, and genes separated by tabs.")
            name = row[0].strip()
            if name in result:
                raise ValueError(f"Duplicate gene-set name in GMT: {name}")
            result[name] = list(dict.fromkeys(gene.strip() for gene in row[2:] if gene.strip()))
    if not result or len(result) > max_sets:
        raise ValueError(f"Import 1-{max_sets} gene sets per run; use a focused GMT collection.")
    return result


# Human historical symbols, NCBI Gene 498 and 506. Only apply to our presets.
PRESET_RENAMES = {"ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B"}


def resolve_gene_sets(var, sets, minimum=3, *, preset=False, removed=None):
    if not var.index.is_unique:
        raise ValueError("Feature identifiers must be unique before scoring gene sets.")
    direct = set(map(str, var.index))
    aliases = defaultdict(set)
    for feature in var.index:
        aliases[str(feature).casefold()].add(str(feature))
    for column in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol", "name"):
        if column in var:
            for feature, value in var[column].items():
                if pd.notna(value) and str(value).strip():
                    aliases[str(value).strip().casefold()].add(str(feature))
    resolved, records = {}, []
    removed_names = {str(g).casefold() for g in removed} if removed is not None else set()
    for name, queries in sets.items():
        matched = []
        renamed, excluded = {}, []
        missing, ambiguous = [], []
        for query in dict.fromkeys(queries):
            if query in direct:
                matched.append(query)
            else:
                candidates = aliases.get(str(query).casefold(), set())
                replacement = PRESET_RENAMES.get(query) if preset else None
                if not candidates and replacement:
                    candidates = aliases.get(replacement.casefold(), set())
                    if len(candidates) == 1:
                        renamed[query] = replacement
                if len(candidates) == 1:
                    matched.append(next(iter(candidates)))
                elif len(candidates) > 1:
                    ambiguous.append(query)
                else:
                    missing.append(query)
                    if query.casefold() in removed_names or (replacement and replacement.casefold() in removed_names):
                        excluded.append(query)
        matched = list(dict.fromkeys(matched))
        retained = len(matched) >= minimum
        if retained:
            resolved[name] = matched
        records.append({"gene_set": name, "requested_genes": len(set(queries)), "matched_features": len(matched),
                        "missing_symbols": missing, "ambiguous_symbols": ambiguous, "feature_ids": matched,
                        "symbol_updates": renamed, "removed_by_filter": excluded,
                        "not_found_before_filter": [g for g in missing if g not in excluded] if removed is not None else None,
                        "scored": retained})
    return resolved, records
