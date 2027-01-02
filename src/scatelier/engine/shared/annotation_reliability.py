"""Out-of-tissue sensitivity of retained human myeloid labels, never a relabeler."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
from scipy.special import expit, logit

from . import immune_transfer, myeloid_state as axis

VERSION = "myeloid-reliability-v1"
SHA256 = "5ccc1fd0282f5693303daa8dcfee73db0692ae28f9d14f5cdea308684effd778"
COHORTS = ("esca", "kidney", "ucec", "ov", "thca", "paad")
ENDPOINTS = ("Monocytes", "Macrophages")
GENES = tuple(("CD1C CLEC10A CD1E FCER1A FCGR2B CD1A FLT3 CD1B FCN1 VCAN CD14 C5AR1 S100A8 S100A9 "
               "FCGR3A FPR1 LILRB2 CSF3R C1QA C1QB C1QC MRC1 MERTK APOE CD163 TREM2 FOLR2 GPNMB MSR1 MARCO").split())
COLUMNS = ("label_support", "pooled_support", "cohort_spread", "gate_contrast", "structural_signal", "label_check")
LOW = .70
SHIFT = .10
GATE = .05


def design(labels, position, prediction, votes, broad, confidence, fine, fine_score):
    """Orient every predictor towards agreement with the retained label."""
    sign = np.where(labels == ENDPOINTS[1], 1., -1.)
    direction = np.where(prediction == ENDPOINTS[1], 1., -1.)
    subtype = fine.str.lower()
    subtype_direction = (subtype.str.endswith("macrophages").astype(int)
                         - subtype.str.endswith("monocytes").astype(int))
    return np.column_stack([
        sign * logit(np.clip(position, .0001, .9999)), sign * direction * votes / len(axis.COHORTS),
        sign * subtype_direction * fine_score, np.where(labels == broad, confidence, .5),
    ])


@lru_cache(maxsize=1)
def reference():
    raw = files(__package__).joinpath("label_reliability_v1.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Invalid label reference checksum.")
    model = json.loads(raw)
    coef = np.asarray(model["coefficients"], dtype=float)
    gate = np.asarray(model["gate"], dtype=float)
    if (model["version"] != VERSION or tuple(model["genes"]) != GENES
            or model["axis"] != axis.SHA256 or tuple(model["omissions"]) != COHORTS
            or coef.shape != (1 + len(COHORTS), 5) or gate.shape != (len(GENES),)
            or not np.isfinite(coef).all() or not np.isfinite(gate).all()):
        raise ValueError("Invalid label reference.")
    return coef, gate


def describe(missing):
    reference()
    scope = {g for key in ("leukocyte", "myeloid", "epithelial", "stromal", "vascular")
             for g in immune_transfer.PANELS[key]}
    return dict(version=VERSION, sha256=SHA256, low=LOW, spread=SHIFT, pool="matched-mean-logit",
                min_lineage_hits=2, structural_min_hits=2, scope_missing=" ".join(sorted(scope & missing)),
                sorted_source="GSE246421", gate_margin=GATE, min_hits=3,
                missing=" ".join(sorted(set(GENES) & missing)))


def structural_signal(x, info):
    """Only compare complete panels; missing immune genes are not negative evidence."""
    panels = immune_transfer.PANELS
    missing = set(info.get("scope_missing", "").split())
    immune = panels["leukocyte"] + panels["myeloid"]
    outside = np.zeros(len(x), dtype=bool)
    if missing.intersection(immune) or not set(immune).issubset(x):
        return outside
    strength = x[immune].sum(axis=1)
    for name in ("epithelial", "stromal", "vascular"):
        genes = panels[name]
        if not missing.intersection(genes) and set(genes).issubset(x):
            panel = x[genes]
            outside |= ((panel.gt(0).sum(axis=1) >= info["structural_min_hits"])
                        & (panel.sum(axis=1) > strength)).to_numpy()
    return outside


def assess(x, rows, broad, fine, info):
    if (not x.index.is_unique or not all(x.index.equals(frame.index) for frame in (rows, broad, fine))):
        raise ValueError("Misaligned annotation evidence.")
    for name in COLUMNS[:-2]:
        rows[name] = np.nan
    rows["structural_signal"] = structural_signal(x, info)
    if "lineage_signal" in rows:
        from .lineage_scope import STRUCTURAL
        rows["structural_signal"] |= rows.lineage_signal.isin(STRUCTURAL)
    rows["label_check"] = ""
    # Do not score mixed calls refined by the axis, or condition on evaluation metadata.
    use = rows.axis_before.isin(ENDPOINTS) & rows.axis_position.notna()
    # A disease atlas can force nonimmune cells onto the myeloid axis.
    # Withhold support, not the cell or label, if neither lineage panel is supported.
    lineage = [x.loc[:, immune_transfer.PANELS[k]].gt(0).sum(axis=1)
               for k in ("leukocyte", "myeloid")]
    covered = (np.maximum(*lineage) >= info["min_lineage_hits"]) & ~rows.structural_signal
    rows.loc[use & ~covered, "label_check"] = "scope"
    use &= covered
    if not use.any():
        return
    coef, gate = reference()
    r, b, f = rows.loc[use], broad.loc[use], fine.loc[use]
    if (not r.axis_before.eq(r.cell_type).all() or not r.axis_prediction.isin(ENDPOINTS).all()
            or not r.axis_votes.isin(range(len(axis.COHORTS) + 1)).all()
            or not all(s.between(0, 1).all() for s in (r.axis_position, b.confidence, f.confidence))):
        raise ValueError("Invalid myeloid labels or scores.")
    matrix = design(r.cell_type, r.axis_position, r.axis_prediction, r.axis_votes,
                    b.label, b.confidence, f.prediction, f.confidence)
    if not np.isfinite(matrix).all():
        raise ValueError("Invalid annotation evidence.")
    scores = matrix @ coef[:, 1:].T + coef[:, 0]
    predictions = expit(scores)
    support = predictions[:, 0]
    spread = np.ptp(predictions[:, 1:], axis=1)
    rows.loc[use, "label_support"] = support
    # Neither estimator transfers uniformly. Pool on the log-odds scale only
    # for the same event. Keep review flags independent of broad overconfidence.
    matched = r.cell_type.eq(b.label).to_numpy()
    original = logit(np.clip(b.confidence.to_numpy(dtype=float), .0001, .9999))
    rows.loc[use, "pooled_support"] = np.where(matched, expit((scores[:, 0] + original) / 2), np.nan)
    rows.loc[use, "cohort_spread"] = spread
    contrast = np.full(len(r), np.nan)
    if not info["missing"]:
        panel = x.loc[use, list(GENES)].to_numpy(dtype=float)
        if not np.isfinite(panel).all() or (panel < 0).any():
            raise ValueError("Invalid sorted panel.")
        enough = (panel > 0).sum(axis=1) >= info["min_hits"]
        contrast[enough] = axis.features(panel[enough]) @ gate
        rows.loc[use, "gate_contrast"] = contrast
    # A double-negative macrophage gate is not a monocyte reference.
    # Only flag the positive direction together with an opposing RNA proposal.
    opposed = (r.cell_type.eq("Monocytes").to_numpy() & (contrast >= GATE)
               & r.axis_prediction.eq("Macrophages").to_numpy())
    rows.loc[use, "label_check"] = np.select(
        [opposed, support < LOW, spread >= SHIFT], ["gate", "low", "shift"], default="")


def summarize(obs):
    return dict(version=VERSION, sha256=SHA256, assessed=int(obs.label_support.notna().sum()),
                structural=int(obs.structural_signal.sum()),
                structural_withheld=int((obs.structural_signal & obs.label_check.eq("scope")).sum()),
                paired=int(obs.gate_contrast.notna().sum()),
                **{key: int(obs.label_check.eq(key).sum()) for key in ("gate", "low", "shift", "scope")})


def compare_support(obs):
    """After all calls are frozen, compare the same subset without changing scores."""
    from .label_agreement import score_labels
    from .samples import REFERENCE_COLUMNS

    key, = (name for name in REFERENCE_COLUMNS if name in obs)
    scored = score_labels(obs[key], obs["cell_type"])
    selected = scored.eligible & obs.pooled_support.notna()
    return dict(n=int(selected.sum()), matches=int(scored.matched[selected].sum()),
                expected=float(obs.pooled_support[selected].sum()))
