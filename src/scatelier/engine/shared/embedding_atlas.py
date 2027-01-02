"""Map cells to a frozen donor atlas and assess fit independently of the existing label."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
import pandas as pd

from . import immune_transfer, scimilarity
from .annotation_reliability import ENDPOINTS

VERSION = "sail-atlas-v1"
SHA256 = "b924f5e3e95b38bc465fc64df5a811bc0458fbf657fefb7994b6a5126a436fe3"
MIN_PANEL = 10000
MIN_DETECTED = 400
MIN_FRACTION = .70
MIN_SIMILARITY = .93
MIN_OTHER = .90
MIN_GAP = .015
STATES = ("panel", "shallow", "distant", "ambiguous", "matched")
COLUMNS = ("deep_before", "deep_label", "deep_similarity", "deep_gap", "deep_other",
           "deep_genes", "deep_fraction", "deep_fit", "deep_review")


@lru_cache(maxsize=1)
def reference():
    raw = files(__package__).joinpath("embedding_atlas_v1.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Invalid atlas checksum.")
    record = json.loads(raw)
    groups, labels, sizes, vectors = zip(*record["centers"])
    matrix = np.asarray(vectors, dtype=np.float32)
    if (record["encoder"] != scimilarity.ENCODER or min(sizes) < 20
            or matrix.shape != (356, scimilarity.DIM)
            or not np.allclose(np.linalg.norm(matrix, axis=1), 1, atol=1e-5)):
        raise ValueError("Invalid reference centers.")
    matrix.setflags(write=False)
    return np.asarray(groups), np.asarray(labels), matrix


def nearest(vector, atlas):
    """A second donor must beat every competing class, not just confirm the winner."""
    groups, labels, centers = atlas
    scores = np.clip(vector @ centers.T, -1, 1)
    best = scores.argmax(axis=1)
    hit = labels[best]
    same = hit[:, None] == labels[None, :]
    other = same & (groups[best, None] != groups[None, :])
    support = np.where(other, scores, -1.).max(axis=1)
    runner = np.where(same, -1., scores).max(axis=1)
    top = scores.max(axis=1)
    status = np.select([top < MIN_SIMILARITY, (top - runner < MIN_GAP) |
                        (support < MIN_OTHER) | (support <= runner)],
                       ["distant", "ambiguous"], default="matched")
    return hit, top, top - runner, support, status


def map_cells(data, symbols, source, block_size=768):
    if (block_size < 1 or not symbols.is_unique or len(symbols) != data.n_vars
            or not data.obs_names.is_unique or not data.n_obs):
        raise ValueError("Invalid SCimilarity input.")
    atlas = reference()
    index = scimilarity.gene_order().get_indexer(symbols)
    panel = int(np.count_nonzero(index >= 0))
    matrix = data.layers.get("counts", data.layers.get("lognorm", data.X))
    layers = None
    blocks = []
    for start in range(0, data.n_obs, block_size):
        sl = slice(start, start + block_size)
        x, hits, fraction = scimilarity.align(matrix[sl], source, index)
        result = pd.DataFrame(dict(deep_genes=hits, deep_fraction=fraction, deep_label="",
                                   deep_similarity=np.nan, deep_gap=np.nan, deep_other=np.nan,
                                   deep_fit="panel" if panel < MIN_PANEL else "shallow"),
                              index=data.obs_names[sl])
        use = (hits >= MIN_DETECTED) & (fraction >= MIN_FRACTION)
        if panel >= MIN_PANEL and use.any():
            if layers is None:
                layers = scimilarity._layers()
            matches = nearest(scimilarity.encode(x[use], layers), atlas)
            for key, values in zip(("deep_label", "deep_similarity", "deep_gap", "deep_other", "deep_fit"), matches):
                result.loc[use, key] = values
        blocks.append(result)
    return pd.concat(blocks), dict(version=VERSION, sha256=SHA256, encoder=scimilarity.ENCODER,
                                   revision=scimilarity.REVISION, features=panel, min_panel=MIN_PANEL,
                                   min_detected=MIN_DETECTED, min_fraction=MIN_FRACTION,
                                   min_similarity=MIN_SIMILARITY, min_other=MIN_OTHER, min_gap=MIN_GAP)


def review(x, rows, broad, mapping, missing):
    """Change only unresolved or conflicting myeloid calls, never undo an explicit rejection."""
    if not rows.index.is_unique or not all(rows.index.equals(v.index) for v in (x, broad, mapping)):
        raise ValueError("Misaligned atlas evidence.")
    rows[mapping.columns] = mapping
    before = rows.cell_type.copy()
    rows["deep_before"] = before
    proposal = rows.deep_label
    match = rows.deep_fit.eq("matched")
    rows["deep_review"] = np.select([~match, proposal.eq(before)], ["", "agree"], default="conflict")
    allowed = (match & proposal.isin(ENDPOINTS) & proposal.ne(before) & rows.rare_rule.eq("")
               & rows.transfer_reason.eq("retained") & ~rows.structural_signal)
    switch = before.isin(ENDPOINTS) & rows.label_support.notna() & before.eq(rows.axis_before)
    recover = (before.eq("Unknown") & rows.axis_before.eq("Unknown") & rows.axis_review.eq("")
               & broad.prediction.isin(ENDPOINTS))
    if not (allowed & (switch | recover)).any():
        return

    def hits(panel):
        return x[immune_transfer.PANELS[panel]].gt(0).sum(axis=1)

    # A missing probe is not evidence against a lineage. Count it against the
    # proposed change and leave mixed programs available for manual review.
    def possible(panel):
        return hits(panel) + len(missing.intersection(immune_transfer.PANELS[panel]))

    mono = (hits("mono") >= 2) & (hits("mono") > possible("resident"))
    macro = ((hits("resident") >= 2) & (hits("phagocyte") >= 1)
             & (possible("mono") <= 1) & (hits("resident") > possible("recruitment"))
             & (~switch | possible("mono").eq(0)))
    change = allowed & (switch | recover) & (hits("myeloid") >= 2) & mono.where(proposal.eq("Monocytes"), macro)
    rows.loc[change, "cell_type"] = proposal.loc[change]
    rows.loc[change & switch, "deep_review"] = "switch"
    rows.loc[change & recover, "deep_review"] = "provisional"
    rows.loc[change, ["label_support", "pooled_support", "cohort_spread", "gate_contrast"]] = np.nan
    rows.loc[change, "label_check"] = ""


def summary(obs, info):
    stats = {key: int(obs.deep_fit.eq(key).sum()) for key in STATES}
    for key in ("agree", "conflict", "switch", "provisional"):
        stats[key] = int(obs.deep_review.eq(key).sum())
    stats["structural"] = int((obs.deep_fit.eq("matched") & obs.deep_label.eq("Structural")).sum())
    # Global coverage can conceal an entire mislabelled lineage.
    stats["by_label"] = {
        k: int((obs.cell_type.eq(k) & obs.deep_fit.eq("matched")).sum()) for k in ENDPOINTS
    }
    return {**info, **stats}


def limited_labels(fit, composition):
    for key in ENDPOINTS:
        n = composition.get(key, 0)
        matched = fit["by_label"][key]
        if n >= 20 and matched * 2 < n:
            yield key, matched, n
