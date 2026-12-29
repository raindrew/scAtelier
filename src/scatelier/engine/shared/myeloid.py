"""Frozen tissue-specific RNA classifiers. See docs/MYELOID.md for training and scope."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
import pandas as pd
from scipy.special import softmax

from scatelier.engine.shared import dc2_atlas, dc2_audit
from scatelier.engine.shared.i18n import t

VERSION = "myeloid-v1"
TISSUES = ("general", "blood", "lung", "gut")
REVIEW_MODES = (*TISSUES, "cross_tissue")
COLUMNS = ("myeloid_label", "myeloid_prediction", "myeloid_score", "myeloid_applied",
           "resident_markers", "myeloid_initial", "sorted_prediction", "sorted_margin", "sorted_review",
           "dc2_votes", "dc2_before_consensus", "dc2_consensus", "pre_bridge_label", "bridge_applied",
           "precursor_applied", *dc2_atlas.COLUMNS, *dc2_audit.COLUMNS)
BRIDGE = "cross-review-v1"
BRIDGE_FINE = ("DC", "DC2", "DC precursor", "MNP", "Mono-mac", "Classical monocytes",
               "Monocytes", "Macrophages", "Alveolar macrophages")
CONSENSUS = "dc2-consensus-v1"
MATCHED_CONSENSUS = "dc2-consensus-v2"
COMPETING = "CLEC9A XCR1 LAMP3 LILRA4 CLEC4C TPSAB1 MS4A1 CD79A NKG7 MZB1".split()
EXCLUSION = "LAMP3 XCR1 CLEC9A CLEC4C S100A8 S100A9 C5AR1 VCAN FCGR1A".split()
SORTED_VERSION = "sorted-v1"
PANELS = {
    "DC2": "CD1C CD1E CLEC10A FCER1A FCGR2B CD1A FLT3 IRF4 CD5 CD1B",
    "Monocytes": "FCN1 VCAN S100A8 S100A9 S100A12 CD14 FCGR3A C5AR1 CCR2 FPR1 SELL LILRB2 LILRA1 CSF3R FCGR1A",
    "Macrophages": "APOE C1QA C1QB C1QC MARCO MRC1 FABP4 LPL CD163 MSR1 MERTK TREM2 GPNMB FOLR2 LYVE1 SELENOP CTSB CTSD CD68 VSIG4 SPP1 PPARG",
    "myeloid": "LYZ AIF1 TYROBP CTSS CST3 MS4A7 LST1 LGALS3 CYBB FCER1G CD86 CLEC12A",
    "APC": "HLA-DRA HLA-DPA1 HLA-DPB1 CD74 HLA-DQA1 HLA-DQB1",
    "other": "CLEC9A XCR1 LAMP3 CCR7 LILRA4 CLEC4C GZMB TPSAB1 CPA3 MS4A1 CD79A CD79B CD3D NKG7 MZB1",
}
GENES = tuple(" ".join(PANELS.values()).split())
SINGLE = "CD1C CD1E CLEC10A FCER1A CD14 FCGR3A FCN1 C5AR1 C1QA APOE CD163 MRC1 FOLR2 MS4A7 LST1 LAMP3".split()
MIN_SCORE = {"DC2": .85, "Macrophages": .95, "Monocytes": .95}
DC_CORE = ("CD1C", "CLEC10A", "CD1E", "FCER1A")
RESIDENT = ("C1QA", "C1QB", "C1QC", "FOLR2", "LYVE1", "MARCO", "FABP4", "MERTK")
CONSENSUS_REQUIRED = frozenset((*DC_CORE, *RESIDENT, *COMPETING, *PANELS["Monocytes"].split(), "FLT3"))


@lru_cache(maxsize=1)
def _models():
    blob = files(__package__).joinpath("myeloid_v1.json").read_bytes()
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


@lru_cache(maxsize=1)
def _sorted_model():
    blob = files(__package__).joinpath("sorted_v1.json").read_bytes()
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def check_panel(tissue, missing):
    if tissue not in REVIEW_MODES[1:]:
        raise ValueError(t("Choose a supported tissue reference."))
    if any(len(set(panel.split()).intersection(missing)) > len(panel.split()) * .25
           for panel in PANELS.values()) or len(set(SINGLE).intersection(missing)) > 2:
        raise ValueError(t("Insufficient tissue markers. Use general review or check the gene symbols.")
                         + " " + t("Missing: {genes}.").format(genes=", ".join(sorted(missing))))


def describe(tissue, missing):
    check_panel(tissue, missing)
    return {"tissue": tissue, "version": VERSION, "sha256": _models()[1],
            "consensus": CONSENSUS if tissue == "cross_tissue" else MATCHED_CONSENSUS,
            "consensus_references": " ".join(TISSUES[1:]),
            "consensus_missing": " ".join(sorted(CONSENSUS_REQUIRED.intersection(missing))),
            "sorted_version": SORTED_VERSION, "sorted_sha256": _sorted_model()[1],
            "sorted_min_margin": .05, "sorted_min_coverage": .9,
            "panels": dict(PANELS), "single_genes": " ".join(SINGLE),
            "min_score": dict(MIN_SCORE), "missing_markers": " ".join(missing),
            "lung_resident_panel": " ".join(RESIDENT), "lung_resident_min_hits": 3}


def features(x):
    values = {}
    for name, panel in PANELS.items():
        group = x[panel.split()]
        values[name + "_sum"] = group.sum(axis=1)
        values[name + "_hits"] = group.gt(0).sum(axis=1)
    return pd.DataFrame(values, index=x.index).join(x[SINGLE])


def classify(frame, tissue):
    model = _models()[0][tissue]
    weights = np.asarray(model["weights"])
    logits = frame.to_numpy(dtype=float) @ weights[:, 1:].T + weights[:, 0]
    scores = softmax(logits, axis=1)
    labels = np.asarray(model["classes"])[scores.argmax(axis=1)]
    return pd.Series(labels, index=frame.index), pd.Series(scores.max(axis=1), index=frame.index)


def _compare_sorted(x, result, eligible, tissue, missing):
    """Corroborate equivocal calls; never veto a prior DC2 on similarity alone."""
    from sklearn.metrics.pairwise import cosine_similarity

    result["myeloid_initial"] = result.myeloid_label.copy()
    result["sorted_prediction"] = ""
    result["sorted_margin"] = np.nan
    result["sorted_review"] = ""
    model = _sorted_model()[0]
    genes = [g for g in model["genes"] if g not in missing]
    if len(genes) < .9 * len(model["genes"]) or set(DC_CORE).intersection(missing):
        result.loc[eligible, "sorted_review"] = "insufficient_panel"
        return
    centers = pd.DataFrame(model["centroids"], index=model["genes"]).loc[genes]
    panel = x[genes]
    detected = eligible & panel.gt(0).any(axis=1)
    sims = pd.DataFrame(cosine_similarity(panel, centers.T), index=x.index, columns=centers.columns)
    gap = sims.DC2 - sims[["Macrophages", "Monocytes"]].max(axis=1)
    best = sims.idxmax(axis=1)
    result["sorted_prediction"] = best.where(detected & sims.eq(sims.max(axis=1), axis=0).sum(axis=1).eq(1), "")
    result["sorted_margin"] = gap.where(detected)
    prior = result.myeloid_label.eq("DC2")
    result.loc[detected & prior & gap.gt(.05), "sorted_review"] = "supported"
    result.loc[detected & prior & gap.lt(-.05), "sorted_review"] = "discordant"
    # A second RNA model must agree, in addition to antigen presentation
    # and core markers. Do not undo confident tissue changes.
    agree = result.myeloid_prediction.eq("DC2") & result.myeloid_score.ge(MIN_SCORE["DC2"])
    core = x[list(DC_CORE)].gt(0).sum(axis=1)
    support = core.ge(1) & x[PANELS["APC"].split()].gt(0).sum(axis=1).ge(2)
    if tissue == "lung":
        support &= x[list(RESIDENT)].gt(0).sum(axis=1).lt(3) | core.ge(3)
    revise = detected & ~prior & ~result.myeloid_applied & gap.gt(.05) & agree & support
    if tissue == "cross_tissue":
        return  # No matching primary tissue: sorted similarity is audit-only.
    result.loc[revise, "sorted_review"] = "revised"
    result.loc[revise, "myeloid_label"] = "DC2"
    result.loc[revise, "cell_type"] = "DC"
    result.loc[revise, "myeloid_applied"] = True
    result.loc[revise, "rare_rule"] = "sorted:DC2"
    markers = x.loc[revise, PANELS["DC2"].split()]
    result.loc[revise, "rare_markers"] = [";".join(markers.columns[row]) for row in markers.to_numpy() > 0]


def _consensus(x, f, result, fine, tissue, missing):
    """Use the other tissue fits only as corroboration, never as replacement labels."""
    result["dc2_before_consensus"] = result.myeloid_label.copy()
    if tissue != "cross_tissue":
        result["dc2_votes"] = np.nan
    result["dc2_consensus"] = False
    if "prediction" not in fine or not CONSENSUS_REQUIRED.isdisjoint(missing):
        return
    lineage = (result.myeloid_prediction.eq("DC2") & ~result.myeloid_applied
                & result.myeloid_label.isin(["DC", "Unknown", "MNP", "Mono-mac", "DC precursor"])
                & f.APC_hits.ge(2) & f.myeloid_hits.ge(2) & f.Monocytes_hits.lt(4)
                & x[COMPETING].gt(0).sum(axis=1).lt(2)
                & ~x[EXCLUSION].gt(0).any(axis=1))
    resident = x[list(RESIDENT)].gt(0).sum(axis=1).ge(3)
    eligible = lineage & ~resident
    hits = x[list(DC_CORE)].gt(0).sum(axis=1)
    # Resident markers can coexist with DC markers. For unresolved calls
    # require two core hits and unanimous tissue models, never the audit model.
    extra = pd.Series(False, index=x.index)
    if tissue != "cross_tissue":
        extra = (lineage & result.rare_rule.eq("") & hits.ge(2)
                 & ~x[COMPETING].gt(0).any(axis=1)
                 & fine.prediction.isin(["DC", "DC2", "DC precursor", "Macrophages",
                                          "Monocytes", "MNP", "Mono-mac", "Myelocytes"]))
        if tissue == "lung":
            # CLEC10A and FCER1A alone are not enough in resident-rich lung cells.
            extra &= ~resident | x.CD1C.gt(0) | x.CD1E.gt(0)
    pool = eligible | extra
    if not pool.any():
        return
    if tissue != "cross_tissue":
        votes = pd.Series(1, index=x.index[pool])
        for other in TISSUES[1:]:
            if other != tissue:
                votes += classify(f.loc[pool], other)[0].eq("DC2").astype(int)
        result.loc[pool, "dc2_votes"] = votes
    core = hits.ge(1)
    strong = result.myeloid_score.ge(MIN_SCORE["DC2"])
    unanimous = result.dc2_votes.eq(3)
    anchor = core | x.FLT3.gt(0)
    supported = ((anchor & (strong | unanimous) & (fine.prediction.eq("DC2") | (strong & core)))
                 | (strong & unanimous))
    if tissue == "cross_tissue":
        supported = (x.CD1C.gt(0) & result.sorted_margin.gt(.05)
                     & (strong | unanimous) & (fine.prediction.eq("DC2") | unanimous))
    revise = (eligible & result.dc2_votes.ge(2) & supported) | (extra & unanimous)
    if not revise.any():
        return
    result.loc[revise, "dc2_consensus"] = True
    result.loc[revise, "myeloid_label"] = "DC2"
    result.loc[revise, "myeloid_applied"] = True
    result.loc[revise, "cell_type"] = "DC"
    result.loc[revise, "rare_rule"] = "consensus:DC2"
    result.loc[revise & result.sorted_margin.lt(-.05), "sorted_review"] = "discordant"
    markers = x.loc[revise, (PANELS["DC2"] + " " + PANELS["APC"] + " " + PANELS["myeloid"]).split()]
    result.loc[revise, "rare_markers"] = [";".join(markers.columns[row]) for row in markers.to_numpy() > 0]


def _atlas_review(x, f, result, fine, missing):
    dc2_atlas.map_cells(x, result, missing)
    if "prediction" not in fine or not result.atlas_label.eq("DC2").any():
        return
    # Do not use the independent audit trees to select cells for re-labelling.
    # Macrophage-rich profiles need much stronger sorted-reference support.
    revise = (result.myeloid_label.isin(["DC", "Unknown", "Mono-mac", "MNP", "DC precursor"])
              & result.rare_rule.eq("") & ~result.myeloid_applied
              & fine.prediction.isin(["DC", "DC2", "DC precursor", "MNP", "Mono-mac"])
              & result.atlas_label.eq("DC2") & result.myeloid_prediction.eq("DC2")
              & result.sorted_margin.gt(.05)
              & (f.Macrophages_hits.lt(3) | (f.Macrophages_hits.lt(4) & fine.prediction.eq("DC2"))
                 | result.sorted_margin.gt(.35))
              & f.APC_hits.ge(2) & f.myeloid_hits.ge(2)
              & (x.CD1C.gt(0) | x.CD1E.gt(0)) & x[list(DC_CORE)].gt(0).sum(axis=1).ge(2)
              & ~x[COMPETING].gt(0).any(axis=1)
              & x[list(RESIDENT)].gt(0).sum(axis=1).lt(3))
    if not revise.any():
        return
    result.loc[revise, "atlas_applied"] = True
    result.loc[revise, "myeloid_applied"] = True
    result.loc[revise, "myeloid_label"] = "DC2"
    result.loc[revise, "cell_type"] = "DC"
    result.loc[revise, "rare_rule"] = "atlas:DC2"
    markers = x.loc[revise, (PANELS["DC2"] + " " + PANELS["APC"] + " " + PANELS["myeloid"]).split()]
    result.loc[revise, "rare_markers"] = [";".join(markers.columns[row]) for row in markers.to_numpy() > 0]


def _cross_review(x, f, result, fine, missing):
    """Adjudicate unresolved cross-tissue calls before optional blood mapping."""
    result["pre_bridge_label"] = result.myeloid_label.copy()
    result["bridge_applied"] = False
    if "prediction" not in fine or not CONSENSUS_REQUIRED.isdisjoint(missing):
        return
    core = x[list(DC_CORE)].gt(0).sum(axis=1)
    sorted_hit = result.sorted_margin.gt(.05)
    atlas_hit = result.atlas_label.eq("DC2") & result.sorted_margin.ge(0)
    anchor = x.CD1C.gt(0) | x.CD1E.gt(0) | core.ge(2)
    unanimous = result.dc2_votes.eq(3) & result.myeloid_score.ge(.85)
    evidence = ((anchor & (sorted_hit | atlas_hit) & result.myeloid_score.ge(.65))
                | (unanimous & sorted_hit & core.ge(1)))
    revise = (result.myeloid_label.isin(["Unknown", "DC", "MNP", "Mono-mac", "DC precursor"])
              & result.rare_rule.eq("") & ~result.myeloid_applied & fine.prediction.isin(BRIDGE_FINE)
              & result.myeloid_prediction.eq("DC2") & result.dc2_votes.ge(2) & evidence
              & f.APC_hits.ge(2) & f.myeloid_hits.ge(2) & ~x[COMPETING].gt(0).any(axis=1)
              & x.C5AR1.eq(0) & x[list(RESIDENT)].gt(0).sum(axis=1).lt(3))
    if not revise.any():
        return
    result.loc[revise, ["bridge_applied", "myeloid_applied"]] = True
    result.loc[revise, "myeloid_label"] = "DC2"
    result.loc[revise, "cell_type"] = "DC"
    result.loc[revise, "rare_rule"] = "cross:DC2"
    result.loc[revise & sorted_hit, "sorted_review"] = "supported"
    markers = x.loc[revise, (PANELS["DC2"] + " " + PANELS["APC"] + " " + PANELS["myeloid"]).split()]
    result.loc[revise, "rare_markers"] = [";".join(markers.columns[row]) for row in markers.to_numpy() > 0]


def apply_review(x, result, fine, tissue, *, missing=(), allow_cross=True):
    """Narrow broad calls without recycling a model score as a subtype score."""
    f = features(x)
    if tissue == "cross_tissue":
        # Median of three DC2 supports; a dissenting model contributes zero.
        supports = []
        for name in TISSUES[1:]:
            label, score = classify(f, name)
            supports.append(score.where(label.eq("DC2"), 0.))
        votes = pd.concat(supports, axis=1)
        result["dc2_votes"] = votes.gt(0).sum(axis=1).astype(float)
        score = votes.median(axis=1)
        pred = pd.Series(np.where(score.gt(0), "DC2", "Other"), index=x.index)
    else:
        pred, score = classify(f, tissue)
    base = result["cell_type"]
    # A general reassignment clears the old subtype. Only an unchanged
    # broad DC may inherit DC2 from the original fine model.
    dc2 = base.eq("DC") & (result.rare_rule.eq("cDC2") | (
        fine.label.eq("DC2") & result.rare_rule.isin(["", "monocyte"])))
    detail = base.where(~dc2, "DC2")
    eligible = (base.isin(["DC", "Monocytes", "Macrophages", "MNP", "Mono-mac", "Unknown", "DC precursor"])
                & ~fine.label.isin(["DC1", "Migratory DCs", "pDC"])
                & result.rare_rule.isin(["", "cDC2"]))
    support = {
        "DC2": (x[list(DC_CORE)].gt(0).any(axis=1)
                & (f.APC_hits >= 2) & (f.myeloid_hits >= 2)),
        "Monocytes": f.Monocytes_hits >= 3,
        "Macrophages": f.Macrophages_hits >= 3,
    }
    if tissue == "lung":
        # A resident macrophage can share a DC marker. Cross-lineage changes
        # require stronger evidence than refinement of an existing DC call.
        core = x[list(DC_CORE)].gt(0).sum(axis=1)
        detected = x[list(RESIDENT)].gt(0)
        resident = detected.sum(axis=1)
        support["DC2"] &= base.eq("DC") | core.ge(3) | (
            core.ge(2) & resident.lt(3) & ~base.eq("Monocytes"))
        support["Monocytes"] &= ~base.eq("Macrophages")
    result["myeloid_label"] = detail
    result["myeloid_prediction"] = pred.where(eligible, "")
    result["myeloid_score"] = score.where(eligible)
    result["myeloid_applied"] = False
    if tissue == "cross_tissue":
        support.clear()
        result["dc2_votes"] = result.dc2_votes.where(eligible)
    for label, evidence in support.items():
        mask = eligible & pred.eq(label) & score.ge(MIN_SCORE[label]) & evidence & detail.ne(label)
        if not mask.any():
            continue
        result.loc[mask, "myeloid_label"] = label
        result.loc[mask, "myeloid_applied"] = True
        result.loc[mask, "cell_type"] = "DC" if label == "DC2" else label
        result.loc[mask, "rare_rule"] = "tissue:" + label
        markers = x.loc[mask, PANELS[label].split()]
        genes = markers.columns.to_numpy()
        result.loc[mask, "rare_markers"] = [";".join(genes[row]) for row in markers.to_numpy() > 0]
    _compare_sorted(x, result, eligible, tissue, missing)
    _consensus(x, f, result, fine, tissue, missing)
    _atlas_review(x, f, result, fine, missing)
    if tissue == "cross_tissue" and allow_cross:
        _cross_review(x, f, result, fine, missing)
    if tissue == "lung":
        # Co-expression is common even in reference DC2. Flag, never veto.
        overlap = result.myeloid_label.eq("DC2") & resident.ge(3)
        result["resident_markers"] = ""
        if overlap.any():
            genes = detected.columns.to_numpy()
            result.loc[overlap, "resident_markers"] = [
                ";".join(genes[row]) for row in detected.loc[overlap].to_numpy()]
