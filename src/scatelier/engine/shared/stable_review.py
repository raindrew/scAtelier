"""Out-of-sample sensitivity analysis. Never add a query to the fitted population."""

from collections import Counter
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import sparse

from .annotation_state import cluster_basis

VERSION = "stable-mt-v1"
MAX_QUERIES = 1000
PAIR_LIMIT = .10
K = 15


def review_mask(data, batch_key, *, max_mt=15):
    """Consider only MT-only adaptive exclusions inside the fixed limits."""
    qc = data.uns.get("scatelier_qc", {})
    obs = data.obs
    required = {"total_counts", "n_genes_by_counts", "pct_counts_mt", "qc_adaptive_only",
                "qc_pass", "qc_reason", batch_key}
    if (not isinstance(qc, dict) or qc.get("method") != "adaptive" or batch_key != qc.get("batch_key")
            or not required.issubset(obs)):
        return np.zeros(len(obs), dtype=bool)
    counts = obs.total_counts
    genes = obs.n_genes_by_counts
    mt = obs.pct_counts_mt
    mask = (obs.qc_adaptive_only & ~obs.qc_pass & obs.qc_reason.eq("pct_counts_mt")
            & mt.le(max_mt) & genes.ge(500) & genes.ge(.35 * counts)
            & (counts * (1 - mt / 100)).ge(750))
    if "pct_counts_hb" in obs:
        mask &= obs.pct_counts_hb.le(20)
    return mask.to_numpy(dtype=bool, na_value=False)


def _neighbors(source, target, exclude):
    """Select panels, fit projections and calibrate distance on core cells only."""
    from sklearn.decomposition import TruncatedSVD
    from sklearn.neighbors import NearestNeighbors
    from sklearn.preprocessing import normalize
    from sklearn.utils.sparsefuncs import mean_variance_axis

    def lognorm(matrix):
        x = normalize(sparse.csr_matrix(matrix, dtype=np.float64), norm="l1") * 10000
        x.data = np.log1p(x.data)
        return x

    x, q = lognorm(source), lognorm(target)
    _, var = mean_variance_axis(x, axis=0)
    eligible = np.flatnonzero(~exclude & (var > 0))
    if len(eligible) < 200:
        return
    ranked = eligible[np.argsort(-var[eligible], kind="stable")[:1600]]
    # Interleave ranked genes, not cells. The two votes are correlated.
    for part in range(2):
        panel = ranked[part::2]
        model = TruncatedSVD(n_components=24, random_state=42)
        points = normalize(model.fit_transform(x[:, panel]))
        queries = normalize(model.transform(q[:, panel]))
        index = NearestNeighbors(algorithm="kd_tree", n_jobs=1).fit(points)
        sample = points[np.linspace(0, len(points) - 1, min(len(points), 512), dtype=int)]
        radius = np.quantile(index.kneighbors(sample, K + 1)[0][:, -1], .95)
        distance, positions = index.kneighbors(queries, K)
        valid = (distance[:, -1] <= radius) & (distance[:, -1] > 0) & np.any(queries != 0, axis=1)
        yield positions, valid


def prepare_review(data, core, gene_keep):
    """Save a bounded neighbor lookup in the checkpoint, never the excluded RNA."""
    info = data.uns.get("scatelier_doublets", {})
    if not isinstance(info, dict):
        return {}
    key = info.get("batch_key")
    if (not info.get("stable_pair_scored") or "qc_pair_max" not in data.obs
            or not isinstance(key, str) or key not in data.obs):
        return {}
    selected = np.flatnonzero(review_mask(data, key) & ~data.obs_names.isin(core.obs_names))
    if not selected.size:
        return {}
    # S03 validated counts before scoring. S04 just validated the core.
    counts = data.layers.get("counts", data.X)
    ref = core.layers.get("counts", core.X)
    obs = data.obs.iloc[selected]
    pairs = obs.qc_pair_max.to_numpy(dtype=float)
    batch = obs[key].astype(str).to_numpy()
    neighbors = np.full((len(obs), 2, K), -1, dtype=np.int32)
    state = np.full(len(obs), "not_scored", dtype=object)
    scored = np.isfinite(pairs) & (pairs >= 0) & (pairs <= 1)
    state[scored] = "pair_risk"
    eligible = scored & (pairs < PAIR_LIMIT)
    state[eligible] = "limited"
    exclude = core.var[["mt", "ribo", "hb"]].any(axis=1).to_numpy()
    flags = core.obs
    clean = (flags.doublet_status.eq("tested") & flags.predicted_doublet.eq(False)
             & flags.doublet_candidate.eq(False) & flags.doublet_watch.eq(False)
             & flags.doublet_cross_score.lt(.5) & ~flags.qc_rna_review).to_numpy(dtype=bool, na_value=False)
    libraries = flags[key].astype(str).to_numpy()
    for name in np.unique(batch[eligible]):
        rows = np.flatnonzero((batch == name) & eligible)
        anchors = np.flatnonzero((libraries == name) & clean)
        if len(anchors) < 500 or len(rows) > MAX_QUERIES:
            continue
        order = np.argsort(core.obs_names[anchors].to_numpy(), kind="stable")
        anchors = anchors[order]
        if len(anchors) > 20000:
            anchors = np.random.default_rng(42).choice(anchors, 20000, replace=False)
        query = counts[selected[rows], :][:, gene_keep]
        for part, (positions, valid) in enumerate(_neighbors(ref[anchors], query, exclude)):
            neighbors[rows[valid], part] = anchors[positions[valid]]
    ready = (neighbors >= 0).all(axis=(1, 2))
    state[ready] = "neighbors"
    # Independent tags never enter the RNA fit or neighborhood search.
    tags = np.full(len(obs), "unavailable", dtype=object)
    if "HTO_classification.global" in obs:
        raw = obs["HTO_classification.global"].astype("string").str.strip().str.lower()
        tags = raw.where(raw.isin(["singlet", "doublet", "negative"]), "unavailable").to_numpy()
    core.uns["scatelier_filter"]["stable_review"] = dict(
        version=VERSION, ids=obs.index.to_numpy(dtype=str), library=batch.astype(str),
        pair_max=pairs, neighbors=neighbors, state=state.astype(str),
        tags=tags.astype(str), basis=_basis(core, key), batch_key=key)
    return {"stable_queries": len(obs), "stable_neighbors": int(ready.sum())}


def _basis(data, key):
    records = [data.obs_names.tolist(), data.obs[key].astype(str).tolist()]
    return hashlib.sha256(json.dumps(records).encode()).hexdigest()


def report_review(data, directory):
    """Re-evaluate both sets of votes against this run's partition and labels."""
    filtered = data.uns.get("scatelier_filter")
    if not isinstance(filtered, dict):
        return {}
    saved = filtered.get("stable_review")
    if (not isinstance(saved, dict) or not isinstance(saved.get("version"), str)
            or saved["version"] != VERSION or not isinstance(saved.get("basis"), str)):
        return {}
    key = saved.get("batch_key")
    if not isinstance(key, str) or key not in data.obs or _basis(data, key) != saved.get("basis"):
        return {}
    fields = ("ids", "library", "tags", "pair_max", "state")
    if any(not isinstance(saved.get(k), np.ndarray) or saved[k].ndim != 1 for k in fields):
        return {}
    if any(not all(isinstance(v, str) and v.strip() for v in saved[k]) for k in ("ids", "library")):
        return {}
    ids = pd.Index(saved["ids"])
    links = saved.get("neighbors")
    if (ids.empty or not ids.is_unique or ids.hasnans or len(ids.intersection(data.obs_names))
            or any(len(saved[k]) != len(ids) for k in fields) or saved["pair_max"].dtype.kind != "f"
            or not np.isin(saved["state"], ["neighbors", "limited", "not_scored", "pair_risk"]).all()
            or not np.isin(saved["tags"], ["unavailable", "negative", "singlet", "doublet"]).all()
            or not isinstance(links, np.ndarray) or links.dtype.kind != "i" or links.shape != (len(ids), 2, K)
            or links.max() >= data.n_obs or links.min() < -1):
        return {}
    table = pd.DataFrame({"cell_id": ids, "library": saved["library"], "pair_max": saved["pair_max"],
                          "hash_tag": saved["tags"],
                          "review_status": saved["state"], "suggestion": "", "cluster": "", "votes": 0})
    clusters = data.obs.leiden.astype("string").fillna("").to_numpy()
    labels = data.obs.cell_type.astype("string").fillna("Unknown").to_numpy()
    libraries = data.obs[key].astype(str).to_numpy()
    for i in np.flatnonzero(table.review_status.eq("neighbors")):
        table.at[i, "review_status"] = "discordant"
        rows = links[i]
        if (np.any(rows < 0) or any(len(set(r)) != K for r in rows)
                or not (libraries[rows] == table.at[i, "library"]).all()
                or not 0 <= table.at[i, "pair_max"] < PAIR_LIMIT):
            continue
        # Require the same (cluster, label) to win both votes. Unknowns
        # remain in the denominator and never propagate a suggestion.
        votes = [Counter(zip(clusters[r], labels[r])).most_common(1)[0] for r in rows]
        (cluster, label), _ = votes[0]
        support = min(n for _, n in votes)
        if votes[0][0] != votes[1][0] or not cluster or label in ("", "Unknown") or support < 12:
            continue
        table.loc[i, ["review_status", "suggestion", "cluster", "votes"]] = ["supported", label, cluster, support]
    supported = table.review_status.eq("supported")
    include = supported & table.hash_tag.eq("singlet")
    table["sensitivity_only"] = include
    table.loc[supported & ~include, "review_status"] = "rna_only"
    table.loc[supported & table.hash_tag.eq("doublet"), "review_status"] = "tag_conflict"
    base = pd.DataFrame({"library": libraries, "cell_type": labels}).value_counts().rename("primary")
    extra = table.loc[include, ["library", "suggestion"]].rename(columns={"suggestion": "cell_type"})
    summary = base.to_frame().join(extra.value_counts().rename("tag_supported")).fillna(0).astype(int)
    summary["sensitivity_only"] = summary.primary + summary.tag_supported
    summary.to_csv(directory / "stable_composition.csv")
    table.sort_values(["sensitivity_only", "votes"], ascending=False, kind="stable").to_csv(
        directory / "stable_review.csv", index=False)
    return {"stable_version": VERSION, "stable_queries": len(table), "stable_suggested": int(supported.sum()),
            "stable_tagged": int(include.sum()), "stable_conflicts": int(table.review_status.eq("tag_conflict").sum()),
            "stable_basis": cluster_basis(data, "leiden")["sha256"]}
