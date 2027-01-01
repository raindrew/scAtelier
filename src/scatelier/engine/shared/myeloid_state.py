"""Frozen group-balanced RNA atlas. Conditional support is not lineage or fate."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
from scipy.special import softmax

from . import dc2_audit, myeloid

VERSION = "myeloid-axis-v1"
SHA256 = "482b4b8fff57e715f2172f31ce5fc299531672d092ff8ff7ee863928bb24d39a"
GENES = tuple(sorted(set(myeloid.GENES + dc2_audit.GENES)))
CLASSES = ("dc", "mac", "mono")
STATES = ("dc", "inflamed", "mac", "mono")
COHORTS = ("crc", "gut", "ibd", "liver", "lung")
COLUMNS = ("axis_before", "axis_position", "axis_prediction", "axis_support", "axis_votes",
           "axis_program", "axis_review")
MIN_COVERAGE = .90
MIN_HITS = 10
MIN_SUPPORT = .85
MIN_VOTES = 4
AMBIGUOUS = ("MNP", "Mono-mac")


def features(x):
    """Use direction, not total panel expression, across different depths."""
    return x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)


def logits(x, atlas):
    scores = x @ atlas[:, 1:].T + atlas[:, 0]
    # Marginalize the two macrophage programs before calibrating.
    return np.column_stack([scores[:, 0], np.logaddexp(scores[:, 1], scores[:, 2]), scores[:, 3]]), scores


@lru_cache(maxsize=1)
def _atlas():
    raw = files(__package__).joinpath("myeloid_axis_v1.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Myeloid reference checksum mismatch.")
    model = json.loads(raw)
    coef = np.asarray(model["coefficients"], dtype=float)
    atlas = np.asarray(model["atlas"], dtype=float)
    if (model["version"] != VERSION or tuple(model["genes"]) != GENES or tuple(model["classes"]) != CLASSES
            or tuple(model["cohorts"]) != COHORTS or coef.shape != (len(COHORTS), len(CLASSES), len(GENES) + 1)
            or tuple(model["states"]) != STATES or atlas.shape != (len(STATES), len(GENES) + 1)
            or not np.isfinite(atlas).all()
            or not np.isfinite(coef).all() or not .25 <= model["temperature"] <= 4):
        raise ValueError("Invalid myeloid reference.")
    return atlas, coef, model, SHA256


def describe(missing):
    _, _, model, digest = _atlas()
    absent = missing.intersection(GENES)
    return dict(version=VERSION, sha256=digest, sources=" ".join(COHORTS),
                coverage=1 - len(absent) / len(GENES), missing=" ".join(sorted(absent)),
                min_coverage=MIN_COVERAGE, min_hits=MIN_HITS, min_support=MIN_SUPPORT, min_votes=MIN_VOTES,
                refinable=" ".join(AMBIGUOUS),
                **{k: model[k] for k in ("temperature", "fit_groups", "calibration_groups")})


def estimate(x):
    atlas, coef, model, _ = _atlas()
    normalized = features(x)
    pooled, programs = logits(normalized, atlas)
    individual = np.stack([normalized @ w[:, 1:].T + w[:, 0] for w in coef])
    probabilities = softmax(pooled / model["temperature"], axis=1)
    winner = probabilities.argmax(axis=1)
    votes = (individual.argmax(axis=2) == winner).sum(axis=0)
    # A two-endpoint coordinate independent of calibration and the DC score.
    position = softmax(pooled[:, 1:], axis=1)[:, 0]
    return position, probabilities, votes, np.asarray(STATES)[programs.argmax(axis=1)]


def review(x, result, info):
    """Only refine unresolved labels; retain both sides of a disagreement."""
    if not x.index.equals(result.index) or not result.index.is_unique:
        raise ValueError("Mismatched cell IDs in myeloid review.")
    before = result.cell_type.copy()
    eligible = before.isin(["Monocytes", "Macrophages", *AMBIGUOUS]) & result.rare_rule.eq("")
    result["axis_before"] = before
    result["axis_prediction"] = ""
    result["axis_program"] = ""
    result["axis_position"] = np.nan
    result["axis_support"] = np.nan
    result["axis_votes"] = 0
    result["axis_review"] = ""
    result.loc[eligible, "axis_review"] = "insufficient"
    if not eligible.any() or info["coverage"] < MIN_COVERAGE:
        return
    panel = x.loc[eligible, list(GENES)]
    if not np.isfinite(panel.to_numpy()).all() or (panel.to_numpy() < 0).any():
        raise ValueError("Invalid expression in myeloid review.")
    valid = panel.gt(0).sum(axis=1) >= MIN_HITS
    if not valid.any():
        return
    cells = panel.index[valid]
    position, probabilities, votes, program = estimate(panel.loc[cells].to_numpy(dtype=float))
    winner = probabilities.argmax(axis=1)
    support = probabilities.max(axis=1)
    conflict = winner == 0
    strong = ~conflict & (support >= MIN_SUPPORT) & (votes >= MIN_VOTES)
    proposal = np.where(winner == 1, "Macrophages", "Monocytes")
    result.loc[cells, "axis_prediction"] = np.where(conflict, "DC", proposal)
    result.loc[cells, "axis_program"] = program
    original = before.loc[cells]
    revise = strong & original.isin(AMBIGUOUS).to_numpy()
    disagree = ~conflict & ~revise & original.ne(proposal).to_numpy()
    result.loc[cells, "axis_review"] = np.select(
        [conflict, revise, disagree, strong],
        ["dc_conflict", "revised", "disagreed", "supported"], default="uncertain")
    # Avoid displaying a confident DC score as support for either endpoint.
    result.loc[cells[~conflict], "axis_position"] = position[~conflict]
    result.loc[cells[~conflict], "axis_support"] = support[~conflict]
    result.loc[cells, "axis_votes"] = votes
    if revise.any():
        result.loc[cells[revise], "cell_type"] = proposal[revise]
