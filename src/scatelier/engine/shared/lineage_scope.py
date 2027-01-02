"""Conservative RNA scope checks before monocyte/macrophage transfer."""

import numpy as np
import pandas as pd

VERSION = "lineage-scope-v1"
PANELS = {
    "presentation": "HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1".split(),
    "monocyte": ["CD14"],
    "recruitment": ["VCAN", "FCN1"],
    "dc": ["CD1C", "FCER1A"],
    "receptors": "FCGR3B CXCR1 CXCR2 CEACAM8".split(),
    "activation": "CSF3R VNN2 MME PROK2 FPR1".split(),
    "granules": "LTF CAMP BPI MMP8 ELANE MPO".split(),
    "mononuclear": "CSF1R MAFB MS4A7 LILRB1 CD68 CD163 C1QA C1QB CD86 HLA-DRA".split(),
    "immune": "PTPRC LCP1 CD53 CD52 CD37 CD48 CORO1A LAPTM5 ARHGAP15".split(),
    "adaptive": "CD3D CD3E TRAC TRBC2 CD79A CD79B MZB1 JCHAIN NKG7 GNLY".split(),
    "myeloid": "TYROBP FCER1G SPI1 AIF1 LST1".split(),
    "epithelium": "EPCAM KRT8 KRT18 KRT19 KRT7 MUC1 CDH1 TACSTD2 CLDN4".split(),
    "basal": "KRT5 KRT14 KRT17 KRT6A KRT13 KRT15 KRT1 KRT10 SFN".split(),
    "vascular": "VWF KDR CLDN5 EMCN CDH5 RAMP2 PLVAP EGFL7 ESAM ADGRL4 CLEC4G".split(),
    "matrix": "COL1A1 COL1A2 COL3A1 DCN LUM COL6A1 COL6A2 COL6A3".split(),
    "mural": "ACTA2 TAGLN RGS5 PDGFRB MYH11 CSPG4".split(),
    "hepatic": "ALB APOA1 APOA2 TTR FGA FGB FGG ASGR1 FABP1".split(),
    "intestinal": "FABP2 KRT20 VIL1 CA1 GUCA2A MUC2 ALDOB".split(),
    "alveolar": "SFTPA1 SFTPA2 SFTPB SFTPC SCGB1A1".split(),
    "contractile": "TNNT2 ACTC1 MYH6 MYH7 TNNI3 MYBPC3 TTN RYR2 PLN MYL2 MYL7 TCAP".split(),
    "neuronal": "SNAP25 SYT1 STMN2 RBFOX3 MAP2 TUBB3 NEFL NEFM NEFH ELAVL3 SYP SLC17A7 GAD1 GAD2 GRIA2".split(),
    "glial": "MBP PLP1 MOG MAG MOBP OLIG1 OLIG2 SOX10 CLDN11 SLC1A2 SLC1A3 GFAP AQP4".split(),
    "erythroid": "AHSP ALAS2 CA1 SLC4A1 GYPA KLF1 HBD EPB42".split(),
    "inflammation": ["S100A8", "S100A9"],
}
EXTENDED = ("contractile", "neuronal", "glial", "erythroid")
STRUCTURAL = ("epithelium", "basal", "vascular", "matrix", "mural", "hepatic", "intestinal", "alveolar", *EXTENDED)
GENES = tuple(dict.fromkeys(g for panel in PANELS.values() for g in panel))
COLUMNS = ("lineage_signal", "panel_status")
STATES = ("supported", "granulocyte_gap", "structural_gap", "both_gaps")


def status(missing):
    def covered(key):
        return sum(g not in missing for g in PANELS[key]) / len(PANELS[key])

    gran = (covered("receptors") < 1 or covered("activation") < .6 or covered("mononuclear") < .8
            or covered("presentation") < .5 or covered("recruitment") < 1 or "CD14" in missing)
    tissue = covered("immune") < .75 or any(covered(k) < .6 for k in ("vascular", "matrix", "epithelium"))
    return STATES[int(gran) + 2 * int(tissue)]


def screen(x, missing):
    """Compare coherent programs. Neither S100A8/A9 nor low RNA alone identifies granulocytes."""
    coverage = status(missing)
    hits, strength = {}, {}
    for key, panel in PANELS.items():
        present = x.loc[:, [g for g in panel if g not in missing]]
        hits[key] = present.gt(0).sum(axis=1)
        strength[key] = present.sum(axis=1)

    immune = strength["immune"] + strength["adaptive"] + strength["myeloid"]
    protect = ((hits["adaptive"] >= 2) | (hits["immune"] >= 2) | (hits["mononuclear"] >= 2)
               | (hits["myeloid"] >= 3))
    # Compare each tissue program separately; pooling unrelated ambient RNAs
    # would suppress genuine immune cells in dissociated tissues.
    tissue = pd.Series("", index=x.index)
    if coverage not in ("structural_gap", "both_gaps"):
        for key in STRUCTURAL:
            strong = (hits[key] >= 3) & (strength[key] >= 4) & (strength[key] > 2 * immune)
            if key in EXTENDED:
                unavailable = len(missing.intersection(PANELS["mononuclear"]))
                protectors = ("immune", "myeloid", "adaptive", "inflammation", "activation")
                if unavailable > 1 or any(missing.intersection(PANELS[k]) for k in protectors):
                    continue
                strong &= (hits["myeloid"] <= 1) & hits["adaptive"].eq(0) & hits["receptors"].eq(0)
                strong &= (hits["mononuclear"] + unavailable < 2) & (hits["activation"] == 0)
                strong &= hits["inflammation"].eq(0)
                if unavailable:
                    strong &= hits["immune"].eq(0) & (hits[key] >= 4)
            if key in ("basal", "matrix"):
                strong &= (hits[key] >= 4) & hits["immune"].eq(0) & hits["adaptive"].eq(0)
            if key == "basal":
                strong &= (hits[key] >= 5) & hits["myeloid"].eq(0)
            if key in ("hepatic", "alveolar"):
                strong &= (hits[key] >= 4) & (hits["myeloid"] <= 1)
            tissue.loc[strong & ~protect & tissue.eq("")] = key

    receptors = hits["receptors"]
    potential = hits["mononuclear"] + len(missing.intersection(PANELS["mononuclear"]))
    candidate = (receptors >= 2) & ((hits["activation"] >= 1) | (hits["granules"] >= 3))
    neut = candidate & (hits["presentation"] < 2) & ~(hits["monocyte"].gt(0) & hits["mononuclear"].gt(0))
    neut &= hits["recruitment"] < 2
    neut &= (strength["receptors"] + strength["activation"] > 2 * strength["mononuclear"])
    neut &= (potential <= 2) & (hits["adaptive"] < 2) & (hits["mononuclear"] <= 1)
    neut &= (hits["myeloid"] + hits["immune"] >= 2) | (receptors >= 3)
    neut &= hits["dc"] + len(missing.intersection(PANELS["dc"])) < 2
    if coverage in ("granulocyte_gap", "both_gaps"):
        neut[:] = False
    tissue.loc[candidate & ~neut & tissue.eq("")] = "granulocyte_review"
    return coverage, tissue, neut & tissue.eq("")


def summary(obs):
    result = {k: int(obs.panel_status.eq(k).sum()) for k in STATES}
    return dict(version=VERSION, **result,
                granulocytes=int(obs.transfer_reason.eq("granulocyte").sum()),
                review=int(obs.lineage_signal.eq("granulocyte_review").sum()),
                sparse=int(obs.lineage_signal.eq("sparse_myeloid").sum()),
                withheld=int(obs.transfer_reason.eq("structural_evidence").sum()),
                protected=int(obs.transfer_reason.eq("scope_hold").sum()))


def valid(info, comp, rejected, limited=0):
    if not isinstance(info, dict) or info.get("version") != VERSION:
        return False
    values = [info.get(k) for k in (*STATES, "granulocytes", "withheld", "protected", "review", "sparse")]
    return (all(isinstance(n, (int, np.integer)) and not isinstance(n, (bool, np.bool_))
                and 0 <= n <= sum(comp.values()) for n in [*values, rejected])
            and sum(info[k] for k in STATES) == sum(comp.values())
            and 0 <= limited <= min(info["granulocytes"], info["granulocyte_gap"] + info["both_gaps"])
            and info["granulocytes"] <= min(comp.get("Granulocytes", 0),
                                            info["supported"] + info["structural_gap"] + limited)
            and info["withheld"] <= rejected
            and sum(values[len(STATES):]) <= sum(comp.values())
            and info["sparse"] <= comp.get("Monocytes", 0) + comp.get("Macrophages", 0)
            and rejected + info["protected"] <= comp.get("Unknown", 0))
