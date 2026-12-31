"""Check unresolved calls against nested neighborhoods, independent of Leiden labels."""

import hashlib

import numpy as np
import pandas as pd

from .lineage_qc import programs

VERSION = "neighborhood-v1"
SCALES = (12, 30)
FAMILIES = (("T Cells", "NK Cells"), ("Monocytes", "Macrophages"))


def evidence(data, basis):
    """Reconstruct only from the exact coordinates used by S08, never substitute PCA."""
    rep = basis.get("representation")
    dims = basis.get("n_pcs")
    if (rep not in ("X_pca", "X_harmony") or rep not in data.obsm
            or not isinstance(dims, (int, np.integer)) or not 1 <= dims <= 100
            or not 500 <= data.n_obs <= 30000 or not data.obs_names.is_unique):
        return None
    coordinates = np.asarray(data.obsm[rep][:, :dims])
    if (coordinates.shape != (data.n_obs, dims)
            or hashlib.sha256(coordinates.tobytes()).hexdigest() != basis.get("coordinates_sha256")
            or not np.isfinite(coordinates).all()):
        return None
    measured = programs(data, data.layers.get("lognorm", data.X))
    if measured is None:
        return None
    from sklearn import config_context
    from sklearn.neighbors import NearestNeighbors

    # X=None excludes the query itself. Skip tied cutoffs so that input
    # ordering cannot be the deciding factor for a proposed correction.
    with config_context(working_memory=64):
        model = NearestNeighbors(n_neighbors=SCALES[-1] + 1, algorithm="brute", n_jobs=1)
        distances, indices = model.fit(coordinates).kneighbors()
    return summarize(*measured, distances, indices)


def summarize(proxy, support, anchors, distances, indices):
    result = pd.DataFrame({"local_label": "", "near_support": 0, "wide_support": 0}, index=proxy.index)
    neighbors = proxy.to_numpy()[indices]
    near, wide = SCALES
    clear = (distances[:, near - 1] < distances[:, near]) & (distances[:, wide - 1] < distances[:, wide])
    for family in FAMILIES:
        for label in family:
            other = family[1] if label == family[0] else family[0]
            own = (support[label] >= 2) & (anchors[label] >= (2 if label in FAMILIES[1] else 1))
            opposing = (anchors[other] > 0) | (anchors["Dendritic Cells"] > 0)
            opposing |= anchors.drop(columns=list(family)).ge(2).any(axis=1)
            hits = neighbors[:, :wide] == label
            a, b = hits[:, :near].sum(axis=1), hits.sum(axis=1)
            rivals = (neighbors[:, :wide] == other).sum(axis=1)
            ok = own & ~opposing & clear & (a >= 4) & (b >= 10) & (rivals <= 1)
            result.loc[ok, "local_label"] = label
            result.loc[ok, "near_support"] = a[ok]
            result.loc[ok, "wide_support"] = b[ok]
    return result


def reconcile(frame, audit, best, second, local):
    """No feedback: every neighbor vote was computed from RNA before any revisions."""
    if not all(frame.index.equals(x.index) for x in (audit, best, second, local)):
        raise ValueError("Neighborhood review requires aligned cell IDs.")
    result = frame.join(local)
    result["before_local"] = frame.after
    for family in FAMILIES:
        target = local.local_label.isin(family)
        tied = best.isin(family) & second.isin(family) & best.ne(second)
        eligible = frame.before.eq("Unknown") & tied
        if family == FAMILIES[0]:
            eligible |= frame.before.isin(family) & audit.decision.eq("cluster_only")
        change = (eligible & target & frame.after.ne(local.local_label)
                  & ~frame.decision.isin(["conflict", "consensus"]) & audit.decision.ne("limited_panel"))
        result.loc[change, "after"] = local.loc[change, "local_label"]
        result.loc[change, "decision"] = "neighborhood"
    return result
