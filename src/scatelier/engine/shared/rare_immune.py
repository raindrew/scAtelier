"""Optional human immune review. See docs/RARE_IMMUNE.md for scope and evidence."""

import numpy as np
import pandas as pd
from scipy.sparse import issparse

from scatelier.engine.shared import (
    annotation_reliability, dc2_atlas, dc2_audit, embedding_atlas, immune_transfer, myeloid, myeloid_consensus,
    assay_panels, granulocyte_reference, lineage_scope, myeloid_state, state_mapping,
)
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.input_profile import infer_species

RULESET = "immune-review-v1"
PANELS = {
    "cDC1": "CLEC9A XCR1 CADM1 BATF3 WDFY4",
    "cDC2": "CD1C FCER1A CLEC10A CD1E CD1A FLT3",
    "migratory": "LAMP3 CCR7 FSCN1 CCL19 CCL22",
    "pDC": "CLEC4C LILRA4 IL3RA GZMB TCF4 IRF7",
    "APC": "HLA-DRA HLA-DPA1 CD74 HLA-DPB1",
    "monocyte": "C5AR1 FCGR1A CD14 FCN1 S100A8 S100A9 VCAN LILRB2 FCGR3A MS4A7",
    "macrophage": "APOE C1QA C1QB C1QC MARCO MRC1 FABP4 LPL",
    "B": "CD79A MS4A1 CD79B CD19",
    "mast": "TPSAB1 TPSB2 CPA3 HDC MS4A2 KIT",
    "plasma": "MZB1 JCHAIN TNFRSF17 SDC1 XBP1 PRDM1 DERL3",
}
GENES = tuple(dict.fromkeys(" ".join(PANELS.values()).split()))
REVIEW_COLUMNS = ("rare_rule", "rare_markers")
_DC_FINE = ("DC", "DC1", "DC2", "Migratory DCs")
_TARGETS = {"cDC1": "DC", "cDC2": "DC", "migratory": "DC", "pDC": "pDC",
            "mast": "Mast cells", "plasma": "Plasma cells"}


def _decide(x, broad, fine, absent, disabled):
    """Per-cell log1p CP10K. Never use study, cluster, donor or neighboring labels."""
    panels = {k: x[v.split()] for k, v in PANELS.items()}
    hits = {k: panel.gt(0).sum(axis=1) for k, panel in panels.items()}
    strength = {k: panel.sum(axis=1) for k, panel in panels.items()}

    def upper_hits(key):
        return hits[key] + absent[key]

    def candidate(target, subtypes):
        return broad.prediction.eq(target) | broad.runner_up.eq(target) | fine.prediction.isin(subtypes)

    myeloid = broad.label.isin(["Unknown", "Macrophages", "Monocytes", "Mono-mac", "MNP",
                               "DC precursor", "pDC precursor"])
    conventional = myeloid & candidate("DC", _DC_FINE) & (hits["APC"] >= 2)
    # DC3 can express monocyte markers. Flag close calls without vetoing a DC.
    conflict = (broad.label.eq("DC") & broad.runner_up.eq("Monocytes") & (broad.score_gap < .25)
                & (hits["monocyte"] >= 5) & x.CD14.gt(0) & ~fine.label.isin(["DC1", "Migratory DCs"]))
    supported = {
        "cDC1": conventional & (x.CLEC9A.gt(0) | x.XCR1.gt(0)) & (hits["cDC1"] >= 3),
        "cDC2": (conventional & (hits["cDC2"] >= 2) & (strength["cDC2"] >= 3)
                 & (x.CD1C.gt(0) | x.CLEC10A.gt(0)) & (upper_hits("monocyte") < 6)
                 & (fine.prediction.eq("DC2") | (hits["cDC2"] >= 3))
                 & (upper_hits("macrophage") < 3) & (upper_hits("B") < 2) & (upper_hits("mast") < 2)),
        "migratory": conventional & x.LAMP3.gt(0) & (hits["migratory"] >= 3),
        "pDC": (myeloid & candidate("pDC", ["pDC"]) & (hits["APC"] >= 2)
                & x.CLEC4C.gt(0) & x.LILRA4.gt(0) & (hits["pDC"] >= 4)),
        "mast": (broad.label.isin(["Unknown", "ILC", "Granulocytes"]) & candidate("Mast cells", ["Mast cells"])
                 & (hits["mast"] >= 3) & (strength["mast"] >= 9) & (x.TPSAB1.gt(0) | x.TPSB2.gt(0))),
        "plasma": (broad.label.isin(["Unknown", "B cells", "B-cell lineage"]) & candidate("Plasma cells", ["Plasma cells"])
                   & (hits["plasma"] >= 3) & (strength["plasma"] >= 6) & x.MZB1.gt(0)
                   & (x.JCHAIN.gt(0) | x.TNFRSF17.gt(0))),
    }
    matches = pd.DataFrame(supported)
    for key in disabled.intersection(matches.columns):
        matches[key] = False
    # If multiple programs qualify, do not break ties by panel ordering.
    single = matches.sum(axis=1).eq(1)
    result = pd.DataFrame({"cell_type": broad.label.astype(object), "rare_rule": "", "rare_markers": ""})
    for key, target in {**_TARGETS, "monocyte": "DC"}.items():
        if key in disabled:
            continue
        mask = conflict if key == "monocyte" else single & matches[key]
        if not mask.any():
            continue
        result.loc[mask, "cell_type"] = target
        result.loc[mask, "rare_rule"] = key
        genes = panels[key].columns.to_numpy()
        result.loc[mask, "rare_markers"] = [";".join(genes[row]) for row in panels[key].loc[mask].to_numpy() > 0]
    return result


def _granulocyte_scope(data, symbols):
    if infer_species(data) != "human":
        return "unconfirmed_species"
    if lineage_scope.status(set(lineage_scope.GENES).difference(symbols)) != "supported":
        return "limited_panel"
    if any(not keep.all() for _, keep in assay_panels.panels(data)):
        return "limited_panel"
    return "supported"


def _review_granulocytes(frame, result, fine, missing):
    # Without the independent atlas veto, never recover Unknown or override
    # another rare call. Preserve the classifier outputs and marker evidence.
    named = result.cell_type.isin(["Monocytes", "Macrophages", "Mono-mac", "MNP"])
    eligible = named & result.rare_rule.eq("") & ~fine.label.isin([*_DC_FINE, "pDC"])
    if not eligible.any():
        return
    subset = frame.loc[eligible]
    _, supported, _, signal, _ = immune_transfer.granulocyte_evidence(
        subset, result.cell_type[eligible], missing, pd.Series(False, index=subset.index))
    for key in ("granulocyte", "granulocyte_reference"):
        ids = subset.index[supported & signal.eq(key)]
        if ids.empty:
            continue
        genes = pd.Index(granulocyte_reference.GENES if key == "granulocyte_reference" else
                         [g for k in ("receptors", "activation", "granules") for g in lineage_scope.PANELS[k]])
        result.loc[ids, "cell_type"] = "Granulocytes"
        result.loc[ids, "rare_rule"] = key
        result.loc[ids, "rare_markers"] = [";".join(genes[row]) for row in subset.loc[ids, genes].to_numpy() > 0]


def refine(data, symbols, source, broad, fine, block_size=4096, *, tissue="general", mapped=None, transfer=None,
           deep_reference=False):
    if not (data.obs_names.is_unique and broad.index.equals(data.obs_names) and fine.index.equals(data.obs_names)):
        raise ValueError(t("Model output does not match the cell IDs. No labels applied."))
    genes = GENES if tissue == "general" else tuple(dict.fromkeys(GENES + myeloid.GENES + dc2_audit.GENES))
    scope = _granulocyte_scope(data, symbols) if transfer is None and tissue == "general" else None
    if scope == "supported":
        genes = tuple(dict.fromkeys(genes + lineage_scope.GENES + granulocyte_reference.GENES))
    if transfer is not None:
        if not transfer.index.equals(data.obs_names) or tissue != "general" or mapped is not None:
            raise ValueError(t("Model output does not match the cell IDs. No labels applied."))
        genes = tuple(dict.fromkeys(genes + immune_transfer.GENES + myeloid_state.GENES))
    indices = symbols.get_indexer(genes)
    absent_genes = {name for name, i in zip(genes, indices) if i < 0}
    missing = [name for name in GENES if name in absent_genes]
    info = {"ruleset": RULESET, "panels": dict(PANELS), "missing_markers": " ".join(missing)}
    if scope:
        info["granulocyte_scope"] = scope
        if scope == "supported":
            info.update(granulocyte_version=granulocyte_reference.VERSION,
                        granulocyte_sha256=granulocyte_reference.SHA256,
                        granulocyte_missing=" ".join(sorted(absent_genes.intersection(granulocyte_reference.GENES))))
    if transfer is not None:
        info["transfer"] = immune_transfer.describe(absent_genes)
        info["axis"] = myeloid_state.describe(absent_genes)
        info["reliability"] = annotation_reliability.describe(absent_genes)
        info["consensus"] = myeloid_consensus.describe()
        if deep_reference:
            deep, info["embedding"] = embedding_atlas.map_cells(data, symbols, source)
    if tissue != "general":
        info["myeloid"] = myeloid.describe(tissue, [g for g in myeloid.GENES if g in absent_genes])
        info["dc2_audit"] = dc2_audit.describe(absent_genes)
        info["dc2_atlas"] = dc2_atlas.describe(absent_genes)
    # Filtering can remove an entire lineage's markers. Disable only rules
    # depending on that panel, including those using it as negative evidence.
    absent = {key: len(set(panel.split()).intersection(missing)) for key, panel in PANELS.items()}
    weak = {key for key, panel in PANELS.items() if absent[key] > 0.4 * len(panel.split())}
    disabled = weak.intersection({*_TARGETS, "monocyte"})
    if "APC" in weak:
        disabled.update(("cDC1", "cDC2", "migratory", "pDC"))
    if "monocyte" in weak or absent["macrophage"] >= 3 or absent["B"] >= 2 or absent["mast"] >= 2:
        disabled.add("cDC2")
    if disabled.issuperset(_TARGETS) and transfer is None:
        raise ValueError(t("Insufficient human marker coverage. Check gene symbols or use the unmodified reference."))
    matrix = data.layers.get("counts", data.layers.get("lognorm", data.X))
    blocks = []
    for start in range(0, data.n_obs, block_size):
        sl = slice(start, start + block_size)
        block = matrix[sl]
        subset = block[:, indices[indices >= 0]]
        x = np.zeros((block.shape[0], len(genes)), dtype=np.float64)
        x[:, indices >= 0] = subset.toarray() if issparse(subset) else subset
        if source == "counts_to_log1p_cp10k":
            totals = np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
            x = np.log1p(x * (1e4 / np.maximum(totals, 1))[:, None])
        frame = pd.DataFrame(x, index=broad.index[sl], columns=genes)
        result = _decide(frame, broad.iloc[sl], fine.iloc[sl], absent, disabled)
        if scope == "supported":
            _review_granulocytes(frame, result, fine.iloc[sl], absent_genes)
        if transfer is not None:
            immune_transfer.review(frame, result, broad.iloc[sl], fine.iloc[sl], transfer.iloc[sl], absent_genes)
            myeloid_state.review(frame, result, info["axis"])
            annotation_reliability.assess(frame, result, broad.iloc[sl], fine.iloc[sl], info["reliability"])
            coverage = 0. if info["reliability"]["scope_missing"] else info["axis"]["coverage"]
            myeloid_consensus.review(frame, result, fine.iloc[sl], broad.iloc[sl], coverage)
            if deep_reference:
                embedding_atlas.review(frame, result, broad.iloc[sl], deep.iloc[sl], absent_genes)
            immune_transfer.flag_sparse(frame, result)
        if tissue != "general":
            myeloid.apply_review(frame, result, fine.iloc[sl], tissue, missing=absent_genes,
                                  allow_cross="cDC2" not in disabled)
            if mapped is not None:
                state_mapping.review(frame, result, fine.iloc[sl], mapped.iloc[sl], absent_genes,
                                     enabled="cDC2" not in disabled, cross_tissue=tissue == "cross_tissue")
            dc2_audit.review(frame, result, fine.iloc[sl], absent_genes)
        blocks.append(result)
    info["disabled_rules"] = " ".join(sorted(disabled))
    return pd.concat(blocks), info
