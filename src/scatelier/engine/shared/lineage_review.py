"""Conservative local review of broad cluster calls; never use reference labels."""

import numpy as np
import pandas as pd
from scipy import sparse

from .gene_sets import resolve_gene_sets

# Distinct features, not summed expression. Cytotoxic effectors alone do not
# distinguish T from NK. Shared antigen presentation is not a DC anchor.
RULES = {
    "T Cells": (("CD3D", "CD3E", "CD3G", "TRAC", "TRDC"), ("TRBC1", "TRBC2", "TRGC1", "CD5", "CD2")),
    "NK Cells": (("NCR1", "KLRF1", "KLRD1", "KLRK1"), ("GNLY", "FCGR3A", "XCL1", "XCL2", "NKG7")),
    "Dendritic Cells": (("CD1C", "CLEC10A", "CD1E", "CLEC9A", "XCR1"), ("FCER1A", "FLT3", "CD1A")),
    "Monocytes": (("FCN1", "VCAN", "S100A8", "S100A9", "S100A12"), ("CD14", "C5AR1", "CCR2", "FCGR3A")),
    "Macrophages": (("C1QA", "C1QB", "C1QC", "MARCO", "FOLR2"), ("MRC1", "CD163", "APOE", "MSR1")),
}
FAMILIES = (("T Cells", "NK Cells"), ("Dendritic Cells", "Monocytes", "Macrophages"))
MIN_HITS = {"T Cells": 2, "NK Cells": 3, "Dendritic Cells": 2, "Monocytes": 5, "Macrophages": 5}
CHECKS = {
    "Leukocyte": ["PTPRC", "LCP1", "CD53", "CD52"],
    "Myeloid": ["TYROBP", "FCER1G", "SPI1", "AIF1", "LST1"],
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "KRT7"],
    "Red cell": ["ALAS2", "GYPA", "SLC4A1", "AHSP"],
}
CONTEXT = {
    "CD3": ["CD3D", "CD3E", "CD3G"],
    "T core": ["CD3D", "CD3G"],
    "T support": ["CD8B", "TRAT1", "TRAC", "CD5"],
    "Innate": ["TYROBP", "FCER1G", "NCR1", "KLRF1"],
    "NK support": ["KLRD1", "GNLY", "FCGR3A"],
    "Resident": ["TREM2", "MERTK", "GPNMB", "VSIG4", "FOLR2", "LYVE1", "LPL"],
    "Phagocyte": ["MSR1", "APOE", "MRC1", "MARCO", "FABP4"],
    "Recruitment": ["FCN1", "S100A12", "VCAN", "CLEC12A", "LILRB2"],
}


def _context_support(supported, core, detected, panels, frame):
    """Require both the candidate and competing programs to be measurable."""
    def score(name):
        values = detected[panels[name]].sum(axis=1)
        frame.loc[values.index, name + " hits"] = values
        return values

    if "T Cells" in supported:
        if not all(len(panels.get(key, ())) >= 2 for key in ("T core", "T support", "Innate", "NK support")):
            return
        cd3, extra, innate = score("T core"), score("T support"), score("Innate")
        # A cytotoxic program is not itself an NK-specific signal. Require
        # repeated co-detection in this cluster before relaxing the veto.
        paired = cd3.gt(0) & extra.gt(0)
        grouped = paired.groupby(frame.loc[core.index, "cluster"])
        mixed = grouped.transform("mean").ge(.1) & grouped.transform("sum").ge(5)
        sparse_t = innate.eq(0) & score("NK support").lt(2) & core["NK Cells"].lt(2) & (
            paired | (cd3.gt(0) & core["T Cells"].ge(2)))
        strong_t = score("CD3").ge(2) & extra.ge(2) & innate.le(1)
        corroborated = mixed & (sparse_t | strong_t)
        supported.loc[corroborated, "T Cells"] = True
        supported.loc[corroborated, "NK Cells"] = False
    else:
        if not all(len(panels.get(key, ())) >= 3 for key in ("Resident", "Phagocyte", "Recruitment")):
            return
        resident, uptake, recruited = score("Resident"), score("Phagocyte"), score("Recruitment")
        mono, mac = "Monocytes", "Macrophages"
        # Multiple complement subunits are not independent resident programs.
        initial = frame.loc[core.index, "initial"]
        incoming = initial.eq(mono)
        supported[mono] |= incoming & supported[mac] & resident.eq(0) & recruited.ge(2)
        differentiated = (incoming & resident.ge(2) & uptake.ge(2) & core[mac].ge(1)
                          & recruited.le(1) & core["Dendritic Cells"].eq(0))
        # Veto only a new override, not a call already supported by the
        # original macrophage panel. Preserve existing dual-signature ties.
        blocked = differentiated & core[mono].ge(3)
        supported[mono] |= blocked & ~supported[mac]
        supported.loc[differentiated, mac] = True
        supported.loc[differentiated & ~blocked, mono] = False


def _check_dominant_lineage(matrix, data, frame, panels):
    # Abundant ambient transcripts may win a relative cluster score. Require
    # independent absolute evidence and a cluster majority before switching.
    for source, counter in (("Alveolar Type 2", "Epithelial"), ("Erythroid", "Red cell")):
        mask = frame.initial.eq(source)
        if not mask.any():
            continue
        required = ("Leukocyte", "Myeloid", "Macrophages", counter)
        if any(len(panels.get(k, ())) < minimum for k, minimum in zip(required, (2, 3, 5, 2))):
            continue
        hits = {}
        for key in required:
            values = matrix[:, data.var_names.get_indexer(panels[key])][mask.to_numpy()]
            values = values.toarray() if sparse.issparse(values) else np.asarray(values)
            if not np.isfinite(values).all() or (values < 0).any():
                return
            hits[key] = (values > 0).sum(axis=1)
            frame.loc[mask, key] = hits[key]
        supported = pd.Series((hits["Leukocyte"] >= 2) & (hits["Myeloid"] >= 3)
                              & (hits["Macrophages"] >= 5), index=frame.index[mask])
        eligible = supported & (hits[counter] < 2)
        groups = eligible.groupby(frame.loc[mask, "cluster"])
        revise = eligible & groups.transform("mean").gt(.5) & groups.transform("sum").ge(3)
        frame.loc[supported.index[supported], "decision"] = "conflict"
        frame.loc[revise.index[revise], ["final", "decision"]] = ["Macrophages", "revised"]


def review_lineages(data, clusters, initial, *, cluster_labels=None):
    """Flag discordance without erasing a call solely because programs overlap."""
    if not initial.index.equals(data.obs_names) or not clusters.index.equals(initial.index):
        raise ValueError("Lineage review needs aligned cell identifiers.")
    genes = {label: list(anchor + support) for label, (anchor, support) in RULES.items()}
    panels, coverage = resolve_gene_sets(data.var, {**genes, **CHECKS, **CONTEXT}, minimum=1)
    anchors, _ = resolve_gene_sets(data.var, {k: list(v[0]) for k, v in RULES.items()}, minimum=1)
    matrix = data.layers["lognorm"] if "lognorm" in data.layers else data.X
    frame = pd.DataFrame({"cluster": clusters, "initial": initial, "final": initial, "decision": "unchanged"})
    frame = frame.astype(str)
    frame.attrs["coverage"] = coverage
    for family in FAMILIES:
        mask = initial.isin(family)
        if family == FAMILIES[1] and cluster_labels is not None:
            choices = cluster_labels[["best_label", "second_label"]]
            best = pd.to_numeric(cluster_labels.best_score, errors="coerce")
            runner_up = pd.to_numeric(cluster_labels.second_score, errors="coerce")
            close = (choices.isin(["Macrophages", "Monocytes"]).all(axis=1)
                     & choices.best_label.ne(choices.second_label)
                     & best.ge(runner_up) & runner_up.gt(0)
                     & (best - runner_up).lt(.1 * best))
            mask |= initial.eq("Unknown") & clusters.isin(cluster_labels.loc[close, "cluster"].astype(str))
        if not mask.any():
            continue
        # An unmeasured opposing panel is not negative evidence.
        ready = all(anchors.get(key) and len(panels.get(key, ())) >= MIN_HITS[key] for key in family)
        ready = ready and all(len(anchors.get(key, ())) >= 2 for key in family if key != "Dendritic Cells")
        if not ready:
            frame.loc[mask, "decision"] = "limited_panel"
            continue
        context = ("CD3", "T core", "T support", "Innate", "NK support") if family == FAMILIES[0] else (
            "Resident", "Phagocyte", "Recruitment")
        ids = list(dict.fromkeys(g for key in (*family, *context) for g in panels.get(key, ())))
        values = matrix[:, data.var_names.get_indexer(ids)][mask.to_numpy()]
        values = values.toarray() if sparse.issparse(values) else np.asarray(values)
        if not np.isfinite(values).all() or (values < 0).any():
            frame.loc[mask, "decision"] = "limited_panel"
            continue
        detected = pd.DataFrame(values > 0, index=initial.index[mask], columns=ids)
        hits = pd.DataFrame({k: detected[panels[k]].sum(axis=1) for k in family})
        core = pd.DataFrame({k: detected[anchors[k]].sum(axis=1) for k in family})
        supported = hits.ge(pd.Series({key: MIN_HITS[key] for key in family})) & core.ge(2)
        if family == FAMILIES[0]:
            # Effectors are shared. Do not force a switch on dual signatures.
            supported["NK Cells"] &= core["T Cells"].eq(0) | supported["T Cells"]
            supported["NK Cells"] |= (initial.loc[hits.index].eq("NK Cells") & supported["T Cells"]
                                      & hits["NK Cells"].ge(3) & hits["NK Cells"].ge(hits["T Cells"]))
        else:
            dc = "Dendritic Cells"
            supported[dc] |= core[dc].ge(1) & hits[dc].ge(3)
            # A DC anchor vetoes automatic removal of a cluster DC label.
            supported[dc] |= initial.loc[hits.index].eq(dc) & core[dc].gt(0)
        _context_support(supported, core, detected, panels, frame)
        # A close cluster score is not a license to assign unknown cells.
        # Retain the hit counts and flag the tie for independent review.
        tied = initial.loc[hits.index].eq("Unknown")
        supported.loc[tied, :] = False
        count = supported.sum(axis=1)
        frame.loc[mask, "decision"] = "cluster_only"
        for key in family:
            frame.loc[mask, key] = hits[key]
            frame.loc[mask, key + " anchors"] = core[key]
            selected = supported.index[supported[key] & count.eq(1)]
            if family == FAMILIES[0]:
                # Rare isolated CD3/NK co-detections can be ambient or doublets.
                fraction = supported[key].groupby(frame.loc[hits.index, "cluster"]).transform("mean")
                isolated = selected[(fraction.loc[selected] < .05) & initial.loc[selected].ne(key)]
                frame.loc[isolated, "decision"] = "isolated"
                selected = selected.difference(isolated, sort=False)
            frame.loc[selected, "final"] = key
            frame.loc[selected, "decision"] = np.where(initial.loc[selected].eq(key), "supported", "revised")
        disputed = supported.index[count.gt(1)]
        frame.loc[disputed, "decision"] = "conflict"
        frame.loc[tied.index[tied], "decision"] = "conflict"
    _check_dominant_lineage(matrix, data, frame, panels)
    return frame
