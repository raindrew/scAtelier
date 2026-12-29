"""Optional human blood state mapping with deterministic gene dropout checks."""

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.sparse import issparse

MODEL = "COVID19_HumanChallenge_Blood.pkl"
SHA256 = "a293767c8e988b456b1255e2104703777bee40f14e33045234ef12d63d36f21b"
VERSION = "state-map-v1"
PRECURSOR_VERSION = "precursor-v1"
TARGET = ("cDC2", "cDC2 CD14+", "cDC2 IFN stim")
FOLDS = 8
MIN_COVERAGE = .8
COLUMNS = ("state_match", "state_support", "state_margin", "state_stability",
           "state_review", "pre_state_label", "state_applied")


def evidence(work, model, decision):
    """Measure family-level stability without treating OvR scores as a posterior."""
    classes = pd.Index(model.cell_types)
    idx = pd.Index(model.features).get_indexer(work.var_names)
    columns = np.flatnonzero(idx >= 0)
    idx = idx[columns]
    coverage = len(idx) / len(model.features)
    if (not set(TARGET).issubset(classes) or len(classes) <= len(TARGET)
            or not classes.is_unique or not classes.equals(decision.columns)
            or not decision.index.equals(work.obs_names)):
        raise ValueError("Unexpected state reference classes or cell order.")
    raw = decision.to_numpy(dtype=float)
    if not np.isfinite(raw).all():
        raise ValueError("Nonfinite state reference scores.")
    result = pd.DataFrame({"state_match": "", "state_support": np.nan,
                           "state_margin": np.nan, "state_stability": np.nan}, index=work.obs_names)
    if coverage < MIN_COVERAGE:
        return result, coverage
    subset = work.X[:, columns]
    detected = np.asarray((subset > 0).sum(axis=1)).ravel() >= 20
    target = classes.isin(TARGET)

    def margin(scores):
        return scores[:, target].max(axis=1) - scores[:, ~target].max(axis=1)

    gap = margin(raw)
    # Partition by immutable model position, not input column order. Subtract
    # one standardized feature group's linear contribution per replicate.
    stable = np.zeros(len(work), dtype=int)
    for fold in range(FOLDS):
        select = idx % FOLDS == fold
        genes = idx[select]
        block = subset[:, select]
        values = block.toarray() if issparse(block) else np.asarray(block)
        centered = values.astype(float) - (model.scaler.mean_[genes] if model.scaler.with_mean else 0)
        standardized = np.minimum(centered / model.scaler.scale_[genes], 10)
        replicate = raw - standardized @ model.classifier.coef_[:, genes].T
        stable += margin(replicate) * gap > 0
    unique = (raw == raw.max(axis=1, keepdims=True)).sum(axis=1) == 1
    result["state_match"] = np.where(detected & unique, classes.to_numpy()[raw.argmax(axis=1)], "")
    result.loc[detected, "state_support"] = expit(raw[detected][:, target].max(axis=1))
    result.loc[detected, "state_margin"] = gap[detected]
    result.loc[detected, "state_stability"] = stable[detected] / FOLDS
    return result, coverage


def review(x, result, fine, mapped, missing, *, enabled=True, cross_tissue=False):
    """Refine unresolved calls only. The downstream tree audit does not vote."""
    from scatelier.engine.shared import myeloid

    if not mapped.index.equals(result.index):
        raise ValueError("State mapping cell IDs do not match the primary reference.")
    result[list(COLUMNS[:4])] = mapped[list(COLUMNS[:4])]
    result["pre_state_label"] = result.myeloid_label.copy()
    result["state_applied"] = False
    called = result.myeloid_label.eq("DC2")
    assessed = result.state_margin.notna() & result.state_match.ne("")
    stable = assessed & result.state_stability.ge(.875) & result.state_margin.abs().ge(1.)
    agrees = stable & result.state_match.isin(TARGET) & result.state_support.ge(.75)
    result["state_review"] = ""
    result.loc[called, "state_review"] = "insufficient"
    result.loc[called & assessed, "state_review"] = "uncertain"
    result.loc[called & agrees, "state_review"] = "supported"
    result.loc[called & stable & result.state_margin.lt(0) & mapped.confidence.ge(.75),
               "state_review"] = "discordant"
    # Avoid treating missing exclusion features as negative evidence.
    exclude = "XCR1 CLEC9A LAMP3 LILRA4 CLEC4C TPSAB1 MZB1 MS4A1".split()
    required = {*exclude, *myeloid.DC_CORE, *myeloid.RESIDENT}
    if not enabled or not required.isdisjoint(missing):
        return
    core = x[list(myeloid.DC_CORE)].gt(0).sum(axis=1)
    support = (fine.prediction.eq("DC2") | result.sorted_margin.gt(.05))
    eligible = (result.myeloid_label.isin(["Unknown", "DC", "DC precursor", "MNP", "Mono-mac"])
                & result.rare_rule.eq("") & ~result.myeloid_applied
                & fine.prediction.isin(["DC", "DC2", "DC precursor", "MNP", "Mono-mac",
                                        "Classical monocytes", "Monocytes"])
                & result.myeloid_prediction.eq("DC2") & support
                & core.ge(1) & ~x[exclude].gt(0).any(axis=1)
                & x[list(myeloid.RESIDENT)].gt(0).sum(axis=1).lt(3)
                & x[myeloid.PANELS["APC"].split()].gt(0).sum(axis=1).ge(2)
                & x[myeloid.PANELS["myeloid"].split()].gt(0).sum(axis=1).ge(2))
    revise = eligible & agrees
    # FLT3 alone does not distinguish precursors or granulocyte progenitors.
    # Allow it only with unanimous perturbations and independent lineage evidence.
    if cross_tissue and myeloid.CONSENSUS_REQUIRED.isdisjoint(missing):
        precursor = (result.myeloid_label.isin(["Unknown", "DC", "DC precursor", "MNP", "Mono-mac"])
                     & result.rare_rule.eq("") & ~result.myeloid_applied
                     & fine.prediction.isin(myeloid.BRIDGE_FINE)
                     & (fine.prediction.isin(["DC", "DC2", "DC precursor"]) | core.ge(2))
                     & result.dc2_votes.ge(2) & result.myeloid_prediction.eq("DC2")
                     & agrees & result.state_stability.eq(1) & result.state_margin.ge(2)
                     & result.state_support.ge(.90) & x.FLT3.gt(0) & x.C5AR1.eq(0)
                     & ~x[myeloid.COMPETING].gt(0).any(axis=1)
                     & x[list(myeloid.RESIDENT)].gt(0).sum(axis=1).lt(2)
                     & x[myeloid.PANELS["APC"].split()].gt(0).sum(axis=1).ge(3)
                     & x[myeloid.PANELS["myeloid"].split()].gt(0).sum(axis=1).ge(2))
        result["precursor_applied"] = precursor & ~revise
        revise |= precursor
    if not revise.any():
        return
    result.loc[revise, "state_applied"] = True
    result.loc[revise, "myeloid_applied"] = True
    result.loc[revise, "state_review"] = "revised"
    result.loc[revise, "myeloid_label"] = "DC2"
    result.loc[revise, "cell_type"] = "DC"
    result.loc[revise, "rare_rule"] = "state:DC2"
    markers = x.loc[revise, (myeloid.PANELS["DC2"] + " " + myeloid.PANELS["APC"]).split()]
    result.loc[revise, "rare_markers"] = [";".join(markers.columns[row]) for row in markers.to_numpy() > 0]
    result.loc[revise & result.sorted_margin.lt(-.05), "sorted_review"] = "discordant"
