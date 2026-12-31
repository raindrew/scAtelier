"""Paired graph stress test before committing an experimental filter."""

from itertools import combinations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn import config_context

from .annotation import score_cluster_level
from .lineage_review import review_lineages
from .markers import multi_tissue_markers
from .qc import count_source
from .samples import missing_labels
from .scanpy_inputs import compute_neighbors

VERSION = "refilter-guard-v1"
PROBES = ((9, 211), (16, 223), (27, 227), (8, 347), (14, 353), (21, 359), (28, 367))


def gene_mask(data, matrix, config):
    keep = np.asarray((matrix > 0).sum(axis=0)).ravel() >= int(config.get("min_cells_per_gene", 0))
    if config.get("remove_mt_genes", False) and "mt" in data.var:
        keep &= ~data.var["mt"].to_numpy(dtype=bool)
    return keep


def preview(data, counts, keep, progress=None):
    """Rebuild features and coordinates separately; never fit on rejected cells."""
    from ..modules.s08_clustering import _fit_pca

    if not 500 <= keep.sum() <= 20000:
        raise ValueError("Outside the exact graph preview range.")
    matrix = counts[keep, :]
    genes = gene_mask(data, matrix, data.uns["scatelier_qc"])
    if genes.sum() < 200:
        raise ValueError("Insufficient genes for a paired preview.")
    a = ad.AnnData(X=matrix[:, genes].copy(), obs=pd.DataFrame(index=data.obs_names[keep]),
                   var=data.var.loc[genes].copy())
    del matrix
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.layers["lognorm"] = a.X
    a.uns["scatelier_normalization"] = {"target_sum": 1e4}
    sc.pp.highly_variable_genes(a, n_top_genes=min(2000, a.n_vars), flavor="seurat")
    selected = a.var.highly_variable.to_numpy(dtype=bool)
    if selected.sum() <= 30:
        raise ValueError("Insufficient PCA features.")
    _fit_pca(a, selected, 30, 0)
    del a.layers["counts"]
    calls = {}
    with config_context(working_memory=128):
        for k, seed in PROBES:
            if progress:
                progress.check_cancelled()
            compute_neighbors(a, n_neighbors=k, n_pcs=30, use_rep="X_pca",
                              random_state=seed, transformer="sklearn")
            sc.tl.leiden(a, adjacency=a.obsp["connectivities"], resolution=.5, flavor="igraph",
                         n_iterations=2, directed=False, random_state=seed)
            clusters = a.obs.leiden.astype(str)
            if not 2 <= clusters.nunique() <= 200:
                raise ValueError("Insufficient or excessive partition complexity.")
            mapping, _, details, _ = score_cluster_level(
                a, multi_tissue_markers, return_details=True, require_enrichment=True)
            calls[str(k)] = review_lineages(a, clusters, clusters.map(mapping), cluster_labels=details).final
    return pd.DataFrame(calls, index=a.obs_names)


def metrics(labels):
    values = labels.to_numpy()
    missing = values == "Unknown"
    variable = (values != values[:, :1]).any(axis=1)
    conflict = np.zeros(len(labels), dtype=bool)
    for i, j in combinations(range(values.shape[1]), 2):
        conflict |= (values[:, i] != values[:, j]) & ~missing[:, i] & ~missing[:, j]
    return dict(variable=int(variable.sum()), conflicts=int(conflict.sum()),
                ever_unknown=int(missing.any(axis=1).sum()), unknown=int(missing.sum()))


def compare(before, proposed):
    """Measure churn by cell ID. Also count newly admitted and removed cells."""
    for frame in (before, proposed):
        if (not frame.index.is_unique or frame.index.hasnans or "" in frame.index
                or list(frame.columns) != [str(k) for k, _ in PROBES]
                or frame.isna().any().any() or frame.eq("").any().any()):
            raise ValueError("Invalid graph preview labels.")
    common = before.index.intersection(proposed.index)
    if len(common) < 500:
        raise ValueError("Too few shared cells for a paired preview.")
    x, y = before.loc[common], proposed.loc[common]
    baseline, candidate = metrics(x), metrics(y)
    total, revised = metrics(before), metrics(proposed)
    known = x.ne("Unknown") & y.ne("Unknown")
    switches = int((x.ne(y) & known).to_numpy().sum())
    worst = int((y.eq("Unknown").sum() - x.eq("Unknown").sum()).max())
    worst_total = int((proposed.eq("Unknown").sum() - before.eq("Unknown").sum()).max())
    worse = [key for key in ("variable", "ever_unknown", "unknown")
             if candidate[key] > baseline[key]]
    worse.extend("total_" + key for key in total if revised[key] > total[key])
    if max(worst, worst_total) > 0:
        worse.append("probe_unknown")
    if switches > .01 * x.size:
        worse.append("label_switches")
    if not known.any(axis=0).all():
        worse.append("no_evidence")
    return {"shared": len(common), "before": baseline, "proposed": candidate,
            "total_before": total, "total_proposed": revised,
            "max_unknown_delta": worst, "max_total_unknown_delta": worst_total,
            "known_switches": switches, "blocked_by": worse}


def _cell_audit(before, after):
    # Outer alignment keeps the admissions and removals visible but never counts
    # a missing row as an Unknown label or a label switch.
    table = before.add_prefix("before_k").join(after.add_prefix("proposed_k"), how="outer")
    for name, frame in (("before", before), ("proposed", after)):
        table[name + "_variable"] = frame.nunique(axis=1).gt(1)
        table[name + "_conflict"] = frame.mask(frame.eq("Unknown")).nunique(axis=1).gt(1)
        table[name + "_unknown"] = frame.eq("Unknown").sum(axis=1).astype("Int64")
    return table.rename_axis("cell_id")


def assess(data, keep, proposed, progress=None):
    """Use a single joint graph, but never offset a loss in one capture with another."""
    report = {"version": VERSION, "probes": [list(pair) for pair in PROBES],
              "admissions": int((proposed & ~keep).sum()), "removals": int((keep & ~proposed).sum())}
    try:
        key = data.uns["scatelier_qc"]["batch_key"]
        groups = data.obs[key]
        if (missing_labels(groups).any() or not data.obs_names.is_unique or
                not data.var_names.is_unique or
                max(keep.sum(), proposed.sum()) > 20000):
            raise ValueError("Outside the paired preview scope.")
        if (groups[keep & proposed].value_counts().reindex(groups[keep | proposed].unique(), fill_value=0) < 500).any():
            raise ValueError("Insufficient shared cells per capture.")
        counts, _ = count_source(data)
        if (not sparse.issparse(counts) and counts.size > 25000000) or getattr(counts, "nnz", 0) > 80000000:
            raise ValueError("Outside the preview memory budget.")
        before = preview(data, counts, keep, progress)
        after = preview(data, counts, proposed, progress)
        if not before.index.equals(data.obs_names[keep]) or not after.index.equals(data.obs_names[proposed]):
            raise ValueError("Preview cell IDs do not match the proposed filter.")
        report["pooled"] = compare(before, after)
        captures = []
        if groups.nunique() > 1:
            for _, cells in groups[keep | proposed].groupby(groups, observed=True, sort=False):
                ids = cells.index
                item = compare(before.loc[before.index.intersection(ids)], after.loc[after.index.intersection(ids)])
                captures.append(dict(item, first_row=int(data.obs_names.get_loc(ids[0]))))
        report["captures"] = captures
        blocked = any(item["blocked_by"] for item in [report["pooled"], *captures])
        report["status"] = "blocked" if blocked else "accepted"
        return report, _cell_audit(before, after)
    except (KeyError, ValueError, IndexError, TypeError, AttributeError, RuntimeError, ImportError,
            ArithmeticError, MemoryError, np.linalg.LinAlgError):
        report["status"] = "unavailable"
        return report, None
