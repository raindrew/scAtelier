"""Optional human immune transfer. Model scores share RNA and are not independent votes."""

import pandas as pd

from . import granulocyte_reference, lineage_scope
from .i18n import t
from .lineage_review import CHECKS, CONTEXT, RULES

VERSION = "immune-transfer-v1"
MODEL = "Human_Lung_Atlas.pkl"
PINS = {
    "Immune_All_High.pkl": "a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448",
    "Immune_All_Low.pkl": "290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502",
    MODEL: "6b0730537f4fee9f9a6195891a72635d1a3b9e21cade7a7481b2b14808070fdd",
}
PANELS = {
    "leukocyte": CHECKS["Leukocyte"], "epithelial": CHECKS["Epithelial"],
    "stromal": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "vascular": ["VWF", "KDR", "CLDN5", "EMCN", "CDH5"],
    "myeloid": CHECKS["Myeloid"], "recruitment": CONTEXT["Recruitment"],
    "mono": list(RULES["Monocytes"][0]), "resident": list(RULES["Macrophages"][0]) + CONTEXT["Resident"][:4],
    "phagocyte": CONTEXT["Phagocyte"], "dc": list(RULES["Dendritic Cells"][0]),
    "nk": ["GNLY", "KLRD1", "NCR1", "KLRF1", "XCL1", "XCL2"],
    "innate": CONTEXT["Innate"], "cd3": CONTEXT["CD3"],
    "tcr": ["TRBC1", "TRBC2", "TRAC", "TRDC", "TRGC1"],
    "patrolling": ["FCGR3A", "MS4A7", "LST1", "LILRB2", "CD14"],
    "b": ["CD79A", "CD79B", "MS4A1", "CD19", "MZB1"],
}
CORE = tuple(dict.fromkeys(g for genes in PANELS.values() for g in genes))
GENES = tuple(dict.fromkeys(CORE + lineage_scope.GENES + granulocyte_reference.GENES))
COLUMNS = ("transfer_before", "transfer_prediction", "transfer_score", "transfer_gap",
           "transfer_reason", "transfer_markers", *lineage_scope.COLUMNS, "granulocyte_support")
NK = ("NK cells", "CD16+ NK cells", "CD16- NK cells", "Cycling NK cells")
MONO = ("Monocytes", "Classical monocytes", "Non-classical monocytes", "Cycling monocytes")
REJECT = ("outside_scope", "weak_support", "structural_evidence")


def _disabled(missing):
    return {key for key, genes in PANELS.items() if len(set(genes) - missing) < .6 * len(genes)}


def describe(missing):
    disabled = _disabled(missing)
    if "leukocyte" in disabled or len(set(CORE) - missing) < .4 * len(CORE):
        raise ValueError(t("Insufficient human marker coverage. Check gene symbols or use the unmodified reference."))
    return dict(version=VERSION, panels={k: " ".join(v) for k, v in PANELS.items()},
                granulocyte_version=granulocyte_reference.VERSION, granulocyte_sha256=granulocyte_reference.SHA256,
                lineage_version=lineage_scope.VERSION, panel_status=lineage_scope.status(missing),
                lineage_panels={k: " ".join(v) for k, v in lineage_scope.PANELS.items()},
                disabled=" ".join(sorted(disabled)),
                missing=" ".join(sorted(missing.intersection(GENES))), model=MODEL)


def granulocyte_evidence(x, before, missing, lymphoid):
    """Shared panel, competing-lineage and low-RNA checks; no label changes."""
    detected = x.gt(0)
    coverage, program, granulocyte = lineage_scope.screen(x, missing)
    signal = program.mask(granulocyte, "granulocyte")
    score, supplemental = granulocyte_reference.screen(x, missing)
    adaptive = lineage_scope.PANELS["adaptive"]
    supplemental &= ~granulocyte & program.eq("") & ~detected[adaptive].any(axis=1)
    supplemental &= not missing.intersection(adaptive)
    disputed = program.eq("granulocyte_review")
    if disputed.any() and coverage == "supported":
        supplemental.loc[disputed] = granulocyte_reference.dominant(x.loc[disputed], score[disputed], missing)
    supplemental &= ~(before.eq("Unknown") & lymphoid)
    if coverage in ("granulocyte_gap", "both_gaps"):
        # An incomplete receptor panel requires independent leukocyte evidence
        # and no competing tissue program, even at sub-refusal levels.
        tissue = [g for key in lineage_scope.STRUCTURAL for g in lineage_scope.PANELS[key]]
        immune = lineage_scope.PANELS["immune"] + lineage_scope.PANELS["myeloid"]
        supplemental &= (detected[immune].sum(axis=1) >= 2) & ~detected[tissue].any(axis=1)
        supplemental &= coverage != "both_gaps"
    # A single direct marker plus inflammatory context should not overturn
    # a named phagocyte when the same cell carries counterevidence.
    direct = granulocyte_reference.RECEPTORS + granulocyte_reference.EFFECTORS
    disputed = (supplemental & before.isin(["Monocytes", "Macrophages", "Mono-mac", "MNP"])
                & detected[direct].sum(axis=1).lt(2) & detected[granulocyte_reference.VETO].any(axis=1))
    signal.loc[disputed] = "granulocyte_review"
    supplemental &= ~disputed
    signal.loc[supplemental] = "granulocyte_reference"
    granulocyte |= supplemental
    return program, granulocyte, coverage, signal, score


def review(x, result, broad, fine, atlas, missing):
    detected = x.gt(0)
    disabled = _disabled(missing)
    hits = {name: detected[genes].sum(axis=1) * int(name not in disabled) for name, genes in PANELS.items()}

    def absent(*names):
        return all(not missing.intersection(PANELS[name]) for name in names)

    before = result.cell_type.copy()
    result["transfer_before"] = before
    result["transfer_prediction"] = atlas.prediction
    result["transfer_score"] = atlas.confidence
    result["transfer_gap"] = atlas.score_gap
    result["transfer_reason"] = "retained"
    result["transfer_markers"] = ""

    def assign(mask, label, reason, *names):
        mask = mask & result.transfer_reason.eq("retained") & before.ne(label)
        if not mask.any():
            return
        result.loc[mask, "cell_type"] = label
        result.loc[mask, "transfer_reason"] = reason
        if not names:
            return
        genes = pd.Index(dict.fromkeys(g for name in names for g in PANELS[name]))
        result.loc[mask, "transfer_markers"] = [
            ";".join(genes[row]) for row in detected.loc[mask, genes].to_numpy()
        ]

    structural = (hits["epithelial"] >= 3) | (hits["stromal"] >= 3) | (hits["vascular"] >= 3)
    outside = before.isin(["Epithelial cells", "Fibroblasts", "Endothelial cells"])
    max_immune = hits["leukocyte"] + len(missing.intersection(PANELS["leukocyte"]))
    # Keep a single structural signal from vetoing a supported immune call.
    structural_atlas = atlas.label.str.match(r"^(AT[12]|EC |Basal|Club|Ciliated|Hillock|Alveolar fibro|Peribronchial)")
    protected = ((hits["myeloid"] >= 2) | (hits["cd3"] >= 2) | (hits["b"] >= 1)
                 | (hits["nk"] >= 2) | result.rare_rule.ne(""))
    structural_hit = structural & (max_immune <= 1) & ~protected & (structural_atlas | fine.label.eq("Unknown"))
    assign(outside | structural_hit,
           "Unknown", "outside_scope", "epithelial", "stromal", "vascular")
    lymphoid = atlas.prediction.str.contains("T cells|NK cells|B cells")
    program, granulocyte, coverage, signal, score = granulocyte_evidence(x, before, missing, lymphoid)
    result["panel_status"] = coverage
    result["lineage_signal"] = signal
    result["granulocyte_support"] = score
    lineage = ((before.isin(["B cells", "B-cell lineage", "Plasma cells"]) & hits["b"].gt(0))
               | (before.eq("T cells") & (hits["cd3"].gt(0) | hits["tcr"].gt(0)))
               | (before.isin(["NK cells", "ILC"]) & hits["nk"].gt(0)))
    scoped = (program.isin(lineage_scope.STRUCTURAL) & ~lineage & result.rare_rule.eq("")
              & result.transfer_reason.eq("retained"))
    scoped &= ~(program.eq("erythroid") & before.str.startswith("Erythro"))
    # Protect even unassigned structural cells from downstream myeloid recovery.
    result.loc[scoped, "transfer_reason"] = "structural_evidence"
    result.loc[scoped & before.eq("Unknown"), "transfer_reason"] = "scope_hold"
    result.loc[scoped, "cell_type"] = "Unknown"
    revise = (granulocyte & result.rare_rule.eq("") & result.transfer_reason.eq("retained")
              & before.isin(["Monocytes", "Macrophages", "Mono-mac", "MNP", "Unknown"]))
    revise &= ~fine.label.isin(["DC1", "DC2", "Migratory DCs", "pDC"])
    result.loc[granulocyte & ~revise, "lineage_signal"] = "granulocyte_review"
    result.loc[revise, "transfer_reason"] = "granulocyte"
    result.loc[revise, "cell_type"] = "Granulocytes"
    for key in result.lineage_signal[revise | scoped].unique():
        mask = (revise | scoped) & result.lineage_signal.eq(key)
        panels = ("receptors", "activation", "granules") if key == "granulocyte" else (key,)
        if key == "granulocyte_reference":
            genes = pd.Index(granulocyte_reference.GENES)
        else:
            genes = pd.Index(g for k in panels for g in lineage_scope.PANELS[k])
        result.loc[mask, "transfer_markers"] = [
            ";".join(genes[row]) for row in detected.loc[mask, genes].to_numpy()
        ]
    supported = atlas.confidence.ge(.75) & atlas.score_gap.ge(.2)
    mapped = atlas.label.where(supported, "Unknown")
    unknown = before.eq("Unknown")
    ilc = before.eq("ILC")
    receptor = (hits["cd3"] >= 2) & (hits["tcr"] >= 1)
    innate = (hits["nk"] >= 1) & (hits["innate"] >= 1)
    assign(ilc & receptor & mapped.isin(["CD4 T cells", "CD8 T cells"]) & ~innate & absent("innate", "nk")
           & ~fine.label.isin(NK),
           "T cells", "t_receptor", "cd3", "tcr")
    # ILC is not synonymous with NK. Never treat NKT as an NK subtype.
    nk = fine.label.isin(NK)
    extra = mapped.eq("NK cells") & innate & ~receptor & absent("cd3", "tcr")
    strong_nk = (mapped.eq("NK cells") & (x[PANELS["nk"]].sum(axis=1) >= 5)
                 & (x[PANELS["innate"]].sum(axis=1) >= 3) & (x[PANELS["cd3"]].sum(axis=1) < 1.5)
                 & absent("cd3") & ~fine.label.eq("NKT cells") & ~receptor)
    assign((ilc & ((nk & ("nk" not in disabled)) | (extra & fine.label.eq("Unknown")) | strong_nk))
           | (unknown & nk & extra),
           "NK cells", "nk_support", "nk", "innate")

    myeloid = (hits["myeloid"] >= 2) & (hits["dc"] == 0) & absent("dc")
    ambiguous = unknown | before.isin(["Mono-mac", "MNP"])
    mono = (hits["mono"] >= 2) & (hits["recruitment"] >= 1)
    resident = (hits["resident"] >= 2) & (hits["phagocyte"] >= 1)
    nonresident = (hits["resident"] == 0) & absent("resident")
    recruited = (hits["mono"] >= 3) & (hits["recruitment"] >= 2) & (hits["phagocyte"] == 0)
    nonresident |= recruited & (hits["resident"] <= 1) & absent("resident", "phagocyte")
    patrol = mapped.eq("Non-classical monocytes") & detected.FCGR3A & (hits["patrolling"] >= 3)
    assign((ambiguous | before.eq("Macrophages")) & myeloid & (mono | patrol) & nonresident
           & (mapped.isin(MONO) | fine.label.isin(MONO)),
           "Monocytes", "recruitment", "mono", "recruitment", "patrolling")
    mac = mapped.str.contains(r"\bMph\b|macrophages", case=False) | fine.label.str.lower().str.endswith("macrophages")
    assign((ambiguous | before.eq("Monocytes")) & myeloid & resident & ~mono & mac & absent("mono", "recruitment"),
           "Macrophages", "resident", "resident", "phagocyte")

    # Deep libraries can detect both programs. Compare their log-CP10K
    # strengths rather than vetoing every detectable recruitment transcript.
    if absent("resident", "phagocyte", "mono", "recruitment", "dc"):
        def strength(name):
            return x[PANELS[name]].sum(axis=1)

        tissue = strength("resident") + strength("phagocyte")
        incoming = strength("mono") + strength("recruitment")
        anchors = x[list(RULES["Macrophages"][0])].gt(.5).sum(axis=1)
        eligible = ((ambiguous | (before.isin(["Monocytes", "DC"]) & mac)) & result.rare_rule.eq("")
                    & ~atlas.prediction.isin(["DC1", "DC2", "Migratory DCs", "Plasmacytoid DCs"])
                    & ~fine.label.isin(["DC1", "DC2", "Migratory DCs", "pDC"]))
        dominant = ((anchors >= 2) & (strength("myeloid") >= 2) & (strength("resident") > 2)
                    & (hits["resident"] + hits["phagocyte"] >= 6)
                    & (hits["phagocyte"] >= 1) & (tissue >= 5) & (tissue > 1.25 * incoming)
                    & (strength("recruitment") < 5) & (tissue > 3 * strength("dc"))
                    & (x[PANELS["dc"]].max(axis=1) < 1.5))
        assign(eligible & dominant, "Macrophages", "resident_dominant", "resident", "phagocyte")

    dc = before.eq("DC") | (ambiguous & (hits["myeloid"] >= 1))
    for subtype, anchors in (("DC1", ["CLEC9A", "XCR1"]), ("DC2", ["CD1C", "CLEC10A"])):
        agree = mapped.eq(subtype) & (fine.label.eq(subtype) | (before.eq("DC") & fine.label.isin(["DC", "Unknown"])))
        complete = absent("resident", "mono", "dc", "phagocyte", "recruitment")
        assign(dc & agree & detected[anchors].any(axis=1) & ~resident & ~mono & complete,
               subtype, "dc_support", "dc")
    weak = (broad.confidence.lt(.65) & broad.score_gap.lt(.1) & fine.label.eq("Unknown")
            & mapped.eq("Unknown") & result.rare_rule.eq(""))
    assign(weak, "Unknown", "weak_support")


def flag_sparse(x, rows):
    """Flag a lack of distinguishing RNA after all label changes, never revise a call on absence."""
    anchors = [g for key in ("monocyte", "mononuclear", "recruitment", "receptors")
               for g in lineage_scope.PANELS[key]]
    myeloid = rows.cell_type.isin(["Monocytes", "Macrophages"]) & rows.lineage_signal.eq("")
    rows.loc[myeloid & ~x[anchors].gt(0).any(axis=1), "lineage_signal"] = "sparse_myeloid"
