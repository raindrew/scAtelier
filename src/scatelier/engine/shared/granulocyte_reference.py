"""Detection-only neutrophil-enriched reference for human immune transfer."""

from functools import lru_cache
import hashlib
from importlib.resources import files
import json

import numpy as np
import pandas as pd
from scipy.special import expit

from . import lineage_scope

VERSION = "granulocyte-reference-v1"
SHA256 = "95fa1403c2750d9f0a7959c7c6dba08650ac7a5d283186ec52fad2ba07f859e2"
MIN_SUPPORT = .90
RECEPTORS = lineage_scope.PANELS["receptors"]
EFFECTORS = ("CSF3R VNN2 MME PROK2 FPR1 LTF CAMP BPI MMP8 ELANE MPO DEFA3 MMP9 LCN2 OLFM4 "
             "CTSG AZU1 LRG1 ARG1").split()
CONTEXT = ("S100A12 S100P ALPL G0S2 CXCR4 NAMPT AQP9 FPR2 FFAR2 CMTM2 GCA SELL TREM1 PI3 "
           "DYSF CYP4F3 SLPI MMP25 CLEC4D PADI4 S100A8 S100A9 CSF2RB IL1R2 MXD1 CXCL8").split()
COMPETING = ("CD14 MS4A7 CSF1R MAFB LILRB1 CD68 CD163 C1QA C1QB CD86 HLA-DRA CD74 HLA-DPA1 HLA-DRB1 "
             "CD1C FCER1A CD3D CD3E CD79A GNLY C1QC CD83 VCAN FCN1 FCGR3A CTSB CST3 CTSS CD52 CD37 "
             "TYROBP FCER1G LST1 CD2 TRBC1 NKG7 CD4 HLA-DPB1 TCF4").split()
GENES = tuple(RECEPTORS + EFFECTORS + CONTEXT + COMPETING)
VETO = ("CD14 MS4A7 CSF1R MAFB CD68 VCAN FCN1 CST3 CD74 HLA-DRA HLA-DPA1 HLA-DRB1 HLA-DPB1 "
        "CD79A CD3D CD3E NKG7 GNLY CD1C FCER1A").split()


@lru_cache(maxsize=1)
def coefficients():
    raw = files(__package__).joinpath("granulocyte_reference_v1.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Granulocyte reference checksum mismatch.")
    data = json.loads(raw)
    beta = np.asarray([data["intercept"], *data["coefficients"]], dtype=float)
    if (data["version"] != VERSION or tuple(data["genes"]) != GENES
            or beta.shape != (len(GENES) + 1,) or not np.isfinite(beta).all()):
        raise ValueError("Invalid granulocyte reference.")
    beta.setflags(write=False)
    return beta


def screen(x, missing):
    """Score binary detections, never treating unmeasured counterevidence as a zero."""
    gaps = missing.intersection(GENES)
    if (len(gaps) > 3 or gaps.intersection(VETO) or len(gaps.intersection(RECEPTORS)) > 1
            or "FCGR3B" in gaps):
        return pd.Series(np.nan, index=x.index), pd.Series(False, index=x.index)
    beta = coefficients()
    panel = x.reindex(columns=GENES, fill_value=0.)
    if gaps:
        panel = panel.copy()
        panel.loc[:, list(gaps)] = 0.
    if not np.isfinite(panel.to_numpy()).all() or (panel < 0).any().any():
        raise ValueError("Invalid expression in granulocyte reference.")
    seen = panel.gt(0)
    # Binary features: the worst possible unobserved contribution is the
    # sum of all negative missing coefficients, independent of depth.
    penalty = sum(min(0., w) for g, w in zip(GENES, beta[1:]) if g in gaps)
    score = pd.Series(expit(seen.to_numpy() @ beta[1:] + beta[0] + penalty), index=x.index)

    def hits(genes):
        return seen[genes].sum(axis=1)

    receptor = hits(RECEPTORS)
    # A shared inflammatory program is not a lineage. Require independent
    # features, including at least one relatively specific anchor.
    anchor = receptor + hits(["CAMP", "LTF", "BPI", "MMP8", "ELANE", "DEFA3"])
    support = receptor + hits(EFFECTORS) + hits(["CMTM2", "CYP4F3", "FFAR2", "MMP25", "G0S2", "ALPL"])
    specific = ((anchor >= 1) & (support >= 2)) | ((support >= 3) & seen.CSF3R & seen.CMTM2)
    competing = (hits(["CD14", "MS4A7", "CSF1R", "MAFB", "CD68", "VCAN", "FCN1", "CST3"]) >= 2)
    presentation = hits(["CD74", "HLA-DRA", "HLA-DPA1", "HLA-DRB1", "HLA-DPB1"])
    competing |= (presentation >= 2) | ((presentation >= 1) & (seen.FCN1 | seen.CD14 | seen.VCAN))
    phagocyte = lineage_scope.PANELS["mononuclear"]
    competing |= hits(phagocyte) + len(gaps.intersection(phagocyte)) >= 2
    competing |= hits(["CD79A", "CD3D", "CD3E", "NKG7", "GNLY", "CD1C", "FCER1A"]) > 0
    return score, score.ge(MIN_SUPPORT) & specific & ~competing


def dominant(x, score, missing):
    """Revisit dense, competing detections only on a fully measured contrast."""
    panels = lineage_scope.PANELS
    counter = panels["mononuclear"] + ["VCAN", "CD14", "FCN1", "CST3", "CD74"]
    adaptive = ["CD3D", "CD3E", "CD79A", "CD79B", "MZB1", "JCHAIN", "NKG7", "GNLY"]
    required = panels["receptors"] + panels["activation"] + panels["granules"] + counter + adaptive + panels["dc"]
    if missing.intersection(required):
        return pd.Series(False, index=x.index)
    receptors, activation = x[panels["receptors"]], x[panels["activation"]]
    opposition = x[counter]
    return (score.ge(.99) & receptors.FCGR3B.ge(2) & activation.CSF3R.ge(2)
            & (receptors.gt(1).sum(axis=1) >= 2) & (activation.gt(1).sum(axis=1) >= 2)
            & (x[panels["granules"]].gt(.5).sum(axis=1) >= 2)
            & (receptors.sum(axis=1) + activation.sum(axis=1) > 2 * opposition.sum(axis=1))
            & (opposition.max(axis=1) < 3) & (x[adaptive].max(axis=1) < 2)
            & ~x[panels["dc"]].gt(0).any(axis=1))


def summary(obs):
    scored = obs.granulocyte_support.notna()
    changed = obs.lineage_signal.eq("granulocyte_reference") & obs.transfer_reason.eq("granulocyte")
    withheld = obs.lineage_signal.isin(lineage_scope.EXTENDED) & obs.transfer_reason.eq("structural_evidence")
    partial = obs.panel_status.isin(["granulocyte_gap", "both_gaps"])
    return dict(version=VERSION, sha256=SHA256, scored=int(scored.sum()), revised=int(changed.sum()),
                limited=int((partial & changed).sum()),
                withheld=int(withheld.sum()))
