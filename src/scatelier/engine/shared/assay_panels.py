"""Preserve assayed features across outer joins without adding a dense cell-by-gene layer."""

import numpy as np
import pandas as pd
from scipy.sparse import issparse

from .i18n import t

KEY = "scatelier_assay_panel"


def panels(data):
    """Yield row positions and available columns. Never infer panel loss from expression zeros."""
    if KEY not in data.varm and KEY not in data.obs:
        keep = np.ones(data.n_vars, dtype=bool)
        if "feature_is_filtered" in data.var:
            excluded = data.var["feature_is_filtered"]
            if pd.api.types.is_bool_dtype(excluded):
                keep &= ~excluded.fillna(True).to_numpy(dtype=bool)
        yield np.arange(data.n_obs), keep
        return
    matrix = data.varm.get(KEY)
    indices = data.obs.get(KEY)
    if (not isinstance(matrix, np.ndarray) or matrix.ndim != 2 or matrix.dtype.kind != "b"
            or indices is None or not pd.api.types.is_integer_dtype(indices)
            or indices.isna().any() or not indices.between(0, matrix.shape[1] - 1).all()):
        raise ValueError(t("Inconsistent assay panels. Reimport the original libraries."))
    for code, positions in indices.groupby(indices, sort=True).indices.items():
        yield positions, matrix[:, code]


def preserve(merged, inputs):
    """Assign compact panel codes by source position, independent of user-editable sample names."""
    keys, masks = {}, []
    codes = np.empty(merged.n_obs, dtype=np.int32)
    offset = 0
    for data in inputs:
        mapping = merged.var_names.get_indexer(data.var_names)
        if (mapping < 0).any() or not merged.obs_names[offset:offset + data.n_obs].equals(data.obs_names):
            raise ValueError(t("Inconsistent assay panels. Reimport the original libraries."))
        for rows, keep in panels(data):
            mask = np.zeros(merged.n_vars, dtype=bool)
            mask[mapping[keep]] = True
            code = keys.setdefault(np.packbits(mask).tobytes(), len(masks))
            if code == len(masks):
                masks.append(mask)
            codes[offset + rows] = code
        offset += data.n_obs
    if offset != merged.n_obs or not masks:
        raise ValueError(t("Inconsistent assay panels. Reimport the original libraries."))
    # Outer joins can turn boolean flags into object arrays with NaN,
    # which are both misleading across libraries and not H5AD-serializable.
    if "feature_is_filtered" in merged.var:
        merged.var["feature_is_filtered"] = ~np.logical_or.reduce(masks)
    if len(masks) > 1 or not masks[0].all() or KEY in merged.obs or KEY in merged.varm:
        merged.obs[KEY] = codes
        merged.varm[KEY] = np.column_stack(masks)


def subset(data, rows, keep):
    """Pass the original panel to every classifier, including normalization and negative evidence."""
    from anndata import AnnData

    source = data.layers.get("counts", data.layers.get("lognorm", data.X))
    block = source[rows]
    excluded = block[:, ~keep]
    if not keep.any() or (excluded.count_nonzero() if issparse(excluded) else np.count_nonzero(excluded)):
        raise ValueError(t("Inconsistent assay panels. Reimport the original libraries."))
    obs = data.obs.iloc[rows].drop(columns=[KEY], errors="ignore").copy()
    var = data.var.loc[keep].drop(columns=["feature_is_filtered"], errors="ignore").copy()
    part = AnnData(block[:, keep], obs=obs, var=var)
    for key in ("counts", "lognorm"):
        if key in data.layers:
            part.layers[key] = part.X
            break
    return part
