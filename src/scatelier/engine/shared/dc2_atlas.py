"""Donor-balanced rank mapping to a separate human leukocyte atlas."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
from scipy.stats import rankdata


VERSION = "atlas-v1"
COLUMNS = ("atlas_label", "atlas_margin", "pre_atlas_label", "atlas_applied")


def _unit(values):
    centered = values - values.mean(axis=1, keepdims=True)
    return centered / np.maximum(np.linalg.norm(centered, axis=1, keepdims=True), 1e-12)


@lru_cache(maxsize=1)
def _reference():
    blob = files(__package__).joinpath("atlas_v1.json").read_bytes()
    model = json.loads(blob)
    profiles = np.asarray(list(model["profiles"].values()), dtype=float)
    genes = model["genes"]
    labels = np.asarray(list(model["profiles"]))
    if (model["version"] != VERSION or profiles.shape != (10, 118)
            or len(genes) != 118 or len(set(genes)) != len(genes)
            or "DC2" not in labels or not np.isfinite(profiles).all()):
        raise ValueError("Incorrect DC2 mapping reference.")
    return genes, labels, _unit(profiles), hashlib.sha256(blob).hexdigest()


def describe(missing):
    genes, _, _, digest = _reference()
    return {"version": VERSION, "sha256": digest, "missing": " ".join(sorted(set(genes).intersection(missing)))}


def map_cells(x, result, missing):
    genes, labels, profiles, _ = _reference()
    result["atlas_label"] = ""
    result["atlas_margin"] = np.nan
    result["atlas_applied"] = False
    result["pre_atlas_label"] = result.myeloid_label.copy()
    if not set(genes).isdisjoint(missing) or not set(genes).issubset(x.columns):
        return
    pool = result.myeloid_prediction.ne("") | result.myeloid_label.eq("DC2")
    panel = x.loc[pool, genes]
    panel = panel.loc[panel.gt(0).sum(axis=1).ge(8)]
    if panel.empty:
        return
    ranks = rankdata(panel.to_numpy(), axis=1)
    similarity = (_unit(ranks) @ profiles.T).round(8)
    gap = similarity[:, labels == "DC2"].ravel() - similarity[:, labels != "DC2"].max(axis=1)
    best = similarity.max(axis=1)
    confident = (best >= .25) & ((similarity == best[:, None]).sum(axis=1) == 1)
    result.loc[panel.index, "atlas_margin"] = gap.round(8)
    result.loc[panel.index, "atlas_label"] = np.where(confident, labels[similarity.argmax(axis=1)], "")
