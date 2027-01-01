"""Cell-intrinsic proposals. No cluster, graph, donor or imported label as input."""

import numpy as np
import pandas as pd

from .gene_sets import resolve_gene_sets
from .lineage_review import CHECKS, CONTEXT

VERSION = "cell-first-v1"
T_CHECK = {"CD3": CONTEXT["CD3"], "receptor": ["TRBC1", "TRBC2", "TRAC", "TRDC", "TRGC1"],
           "innate": CONTEXT["Innate"]}
PANELS = {**T_CHECK, "NK": ["NCR1", "KLRF1", "GNLY", "XCL1", "XCL2"],
          "recruitment": CONTEXT["Recruitment"], "resident": CONTEXT["Resident"],
          "myeloid": CHECKS["Myeloid"], "leukocyte": CHECKS["Leukocyte"],
          "epithelial": CHECKS["Epithelial"]}


def detections(data, matrix, panels):
    groups, _ = resolve_gene_sets(data.var, panels, minimum=2)
    return {name: np.asarray((matrix[:, data.var_names.get_indexer(genes)] > 0).sum(axis=1)).ravel()
            for name, genes in groups.items()}


def t_support(hits):
    return (hits["CD3"] >= 2) & (hits["receptor"] >= 1) & (hits["innate"] == 0)


def propose(hits, support, anchors, eligible):
    """Return a unique proposal or abstain. A missing counter-panel is not a zero."""
    result = pd.Series("", index=eligible.index, dtype=object)
    if not {"leukocyte", "epithelial"} <= hits.keys():
        return result
    clear = (eligible & anchors[["Dendritic Cells", "B Cells", "Plasma Cells"]].max(axis=1).eq(0)
             & (hits["epithelial"] < 2) & (hits["leukocyte"] >= 1))
    if {"CD3", "receptor", "innate", "NK"} <= hits.keys():
        lymph = clear & anchors[["Monocytes", "Macrophages"]].max(axis=1).eq(0)
        result.loc[lymph & t_support(hits)] = "T Cells"
        nk = (lymph & anchors["T Cells"].eq(0) & (hits["receptor"] == 0)
              & (hits["NK"] >= 1) & (hits["innate"] >= 1)
              & anchors["NK Cells"].ge(1) & support["NK Cells"].ge(3))
        result.loc[nk] = "NK Cells"
    if {"recruitment", "resident", "myeloid"} <= hits.keys():
        mono = (clear & anchors[["T Cells", "NK Cells", "Macrophages"]].max(axis=1).eq(0)
                & (hits["myeloid"] >= 2) & anchors["Monocytes"].ge(2)
                & (hits["recruitment"] >= 2) & (hits["resident"] == 0) & support["Monocytes"].ge(4))
        result.loc[mono] = "Monocytes"
    return result
