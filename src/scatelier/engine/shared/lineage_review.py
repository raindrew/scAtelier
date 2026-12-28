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


def review_lineages(data, clusters, initial):
    """Flag discordance without erasing a call solely because programs overlap."""
    if not initial.index.equals(data.obs_names) or not clusters.index.equals(initial.index):
        raise ValueError("Lineage review needs aligned cell identifiers.")
    genes = {label: list(anchor + support) for label, (anchor, support) in RULES.items()}
    panels, coverage = resolve_gene_sets(data.var, {**genes, **CHECKS}, minimum=1)
    anchors, _ = resolve_gene_sets(data.var, {k: list(v[0]) for k, v in RULES.items()}, minimum=1)
    matrix = data.layers["lognorm"] if "lognorm" in data.layers else data.X
    frame = pd.DataFrame({"cluster": clusters, "initial": initial, "final": initial, "decision": "unchanged"})
    frame = frame.astype(str)
    frame.attrs["coverage"] = coverage
    for family in FAMILIES:
        mask = initial.isin(family)
        if not mask.any():
            continue
        # An unmeasured opposing panel is not negative evidence.
        ready = all(anchors.get(key) and len(panels.get(key, ())) >= MIN_HITS[key] for key in family)
        ready = ready and all(len(anchors.get(key, ())) >= 2 for key in family if key != "Dendritic Cells")
        if not ready:
            frame.loc[mask, "decision"] = "limited_panel"
            continue
        ids = list(dict.fromkeys(g for key in family for g in panels[key]))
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
    _check_dominant_lineage(matrix, data, frame, panels)
    return frame
