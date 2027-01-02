"""Within-capture sensitivity checks. RNA proxies are not cell annotations."""

import numpy as np
import pandas as pd

from .gene_sets import resolve_gene_sets
from .lineage_review import RULES
from .markers import multi_tissue_markers

VERSION = "lineage-qc-v1"
B_ANCHORS = {"B Cells": ["CD19", "CD22", "MS4A1", "PAX5"],
             "Plasma Cells": ["PRDM1", "SDC1", "TNFRSF17"]}


def programs(data, matrix):
    """Count distinct detected features; do not treat missing panels as negative evidence."""
    anchors = {**{k: list(v[0]) for k, v in RULES.items()}, **B_ANCHORS}
    panels = {k: list(v[0] + v[1]) for k, v in RULES.items()}
    panels.update({k: multi_tissue_markers[k] for k in B_ANCHORS})
    a, _ = resolve_gene_sets(data.var, anchors, minimum=2)
    p, _ = resolve_gene_sets(data.var, panels, minimum=3)
    if a.keys() != anchors.keys() or p.keys() != panels.keys():
        return None

    def hits(groups):
        return pd.DataFrame({
            k: np.asarray((matrix[:, data.var_names.get_indexer(genes)] > 0).sum(axis=1)).ravel()
            for k, genes in groups.items()
        }, index=data.obs_names)

    support, specific = hits(p), hits(a)
    signals = support.ge(3) & specific.ge(1)
    exclusive = signals.sum(axis=1).eq(1)
    signals["NK Cells"] &= specific["T Cells"].eq(0)
    proxy = signals.idxmax(axis=1).where(exclusive & signals.any(axis=1), "")
    return proxy, support, specific


def assess(data, matrix):
    """Report differential loss before filtering. Never edit hard limits or qc_pass."""
    obs = data.obs
    info = data.uns["scatelier_qc"]
    if (info["method"] != "adaptive" or not info["mt_available"]
            or not 1000 <= len(obs) <= 200000 or not obs.index.is_unique):
        return pd.DataFrame()
    evidence = programs(data, matrix)
    if evidence is None:
        return pd.DataFrame()
    proxy = evidence[0]
    candidate = pd.Series(False, index=obs.index)
    only = obs.qc_adaptive_only & obs.qc_reason.eq("pct_counts_mt") & ~obs.qc_pass
    eligible = obs.qc_pass | only
    rows = []
    for library, group in obs.groupby(info["batch_key"], observed=True, sort=False):
        if not 1000 <= len(group) <= 50000:
            continue
        ids = group.index
        background = only.loc[ids].mean()
        for label, peers in group.groupby(proxy.loc[ids], observed=True, sort=False):
            if not label:
                continue
            selected = peers.index
            mt = peers.loc[eligible.loc[selected], "pct_counts_mt"]
            n = int(only.loc[selected].sum())
            rate = n / len(peers)
            limit = np.nan
            if len(mt) >= 150 and n >= 10 and rate >= max(.05, 1.5 * background):
                center = mt.median()
                spread = (mt - center).abs().median()
                if spread > 0 and center < 15 and peers.qc_pass.mean() >= .5:
                    limit = min(18., center + info["n_mads"] * info["mad_scale"] * spread)
                    candidate.loc[selected] = only.loc[selected] & peers.pct_counts_mt.le(limit)
            rows.append(dict(sample=str(library), rna_proxy=label, cells=len(peers),
                             passed=int(peers.qc_pass.sum()), adaptive_mt_only=n,
                             mt_loss_pct=100 * rate, library_mt_loss_pct=100 * background,
                             peer_limit=limit))
    if not rows:
        return pd.DataFrame()
    from .stable_review import review_mask
    obs["qc_lineage_proxy"] = pd.Categorical(proxy)
    obs["qc_lineage_candidate"] = candidate & review_mask(data, info["batch_key"], max_mt=18)
    info["lineage_version"] = VERSION
    return pd.DataFrame(rows)


def loss_signal(table):
    """Largest descriptive within-library excess; never use this to admit cells."""
    if table.empty:
        return {}
    excess = table.mt_loss_pct - table.library_mt_loss_pct
    eligible = (table.cells >= 20) & (table.adaptive_mt_only >= 5) & (excess >= 5)
    if not eligible.any():
        return {}
    row = table.loc[excess[eligible].idxmax()]
    return dict(proxy=str(row.rna_proxy), cells=int(row.cells), flagged=int(row.adaptive_mt_only),
                library_pct=round(float(row.library_mt_loss_pct), 2))


def lineage_mask(data, key):
    from .stable_review import review_mask
    info = data.uns.get("scatelier_qc", {})
    if (not isinstance(info, dict) or info.get("lineage_version") != VERSION
            or "qc_lineage_candidate" not in data.obs):
        return np.zeros(len(data.obs), dtype=bool)
    return (review_mask(data, key, max_mt=18)
            & data.obs.qc_lineage_candidate.eq(True).to_numpy(dtype=bool, na_value=False))
