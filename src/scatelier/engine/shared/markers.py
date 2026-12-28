"""Project-curated exploratory presets with content hashes and explicit scope.

These are not consensus tables or validated reference labels. Scientific
background and resource limitations are recorded by resource_provenance().
"""

# ============================================================
# Broad exploratory cell-type markers
# ============================================================
canonical_markers = {
    "B Cells":           ["MS4A1","CD79A","CD79B","BANK1","FCRL1","VPREB3","TNFRSF13C","PAX5"],
    "Plasma Cells":      ["IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGKC","IGLC2","IGLC3","JCHAIN","MZB1","SDC1"],
    "T Cells CD4+":      ["CD3D","CD3E","CD4","IL7R","TRAC","TRBC1","TRBC2","LTB","ICOS","ITK"],
    "NK Cells":          ["NKG7","GNLY","KLRF1","KLRD1","NCR1","GZMB","XCL1","XCL2","KIR2DL4"],
    "Macrophages TAM-Complement": ["C1QA","C1QB","C1QC","CCL3","CCL4","IL1B","CD163","FOLR2","CXCL8","CD14"],
    "Macrophages TAM-APC":        ["HLA-DRA","HLA-DRB1","CD74","AIF1","LYZ","MNDA","FCER1G","CD86","TYROBP","LST1"],
    "Macrophages TREM2+":         ["TREM2","SPP1","APOE","CTSD","C1QA","C1QB","C1QC","GPNMB"],
    "Neutrophils":       ["S100A8","S100A9","FCN1","AQP9","CXCR2","EREG","CD300E","CSF3R"],
    "DCs cDC2":          ["CD1C","CD1E","FCER1A","CLEC10A","G0S2"],
    "DCs cDC1":          ["CLEC9A","XCR1","IDO1","TACSTD2","DNASE1L3","BATF3"],
    "pDCs":              ["CLEC4C","LILRA4","CRYM","IRF7","TCF4"],
    "Mast Cells":        ["KIT","TPSAB1","CPA3","HDC","MS4A2"],
    "Endothelial Cells": ["PECAM1","CDH5","CLDN5","VWF","RAMP2","ACKR1","SELE","SELP"],
    "Fibroblasts":       ["DCN","LUM","COL1A1","COL1A2","FAP","SFRP2","PDGFRA","THY1"],
    "Pericytes SMC":     ["RGS5","MYH11","ACTA2","ENPEP","GUCY1A2","CSPG4","PDGFRB"],
    "Schwann Cells":     ["S100B","GPM6B","PLP1","MPZ","PRX","NCAM1","NGFR","CADM2","NRXN1","CRYAB","PMP2","SOX10","GFRA3","TGFBI"],
    "Proliferating":     ["MKI67","TOP2A","BIRC5","UBE2C","AURKB","PCNA"],
}


# ============================================================
# Immune-only panel: broad lineages, not an atlas or a trained classifier.
# Avoid immunoglobulin abundance alone as evidence of antibody secretion.
immune_markers = {
    "B Cells": [*canonical_markers["B Cells"], "CD19", "CD22"],
    "Plasma Cells": ["PRDM1", "XBP1", "MZB1", "JCHAIN", "SDC1", "TNFRSF17", "DERL3"],
    "T Cells": ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD247"],
    "NK Cells": ["KLRD1", "KLRF1", "GNLY", "NCR1", "XCL1", "XCL2", "NKG7"],
    "Monocytes": ["CD14", "VCAN", "FCN1", "LST1", "LYZ", "FCGR3A", "MS4A7", "CTSS"],
    "Dendritic Cells": ["CD1C", "FCER1A", "CLEC10A", "CD1E", "CLEC9A", "XCR1"],
    "pDCs": ["CLEC4C", "LILRA4", "IL3RA", "GZMB", "TCF4"],
    "Platelets": ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1"],
}

# Broad, exploratory candidates, not an exhaustive atlas or orthology map.
multi_tissue_markers = {
    **immune_markers,
    **{k: canonical_markers[k] for k in ("Mast Cells", "Endothelial Cells", "Fibroblasts", "Pericytes SMC")},
    "Neutrophils": ["CSF3R", "FCGR3B", "CEACAM8", "CXCR2", "MPO", "ELANE", "LTF"],
    "Macrophages": ["C1QA", "C1QB", "C1QC", "APOE", "CSF1R", "MRC1", "CD68", "ADGRE1"],
    "Erythroid": ["HBA1", "HBA2", "HBB", "HBA-A1", "HBA-A2", "HBB-BT", "ALAS2", "GYPA"],
    "Epithelial Cells": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "KRT7"],
    "Ciliated Cells": ["FOXJ1", "TPPP3", "CAPS", "PIFO", "RSPH1", "DNAH5"],
    "Club Cells": ["SCGB1A1", "SCGB3A1", "SCGB3A2", "CYP2F1", "CYP2F2"],
    "Alveolar Type 1": ["AGER", "PDPN", "CAV1", "AQP5", "HOPX", "CLIC5"],
    "Alveolar Type 2": ["SFTPA1", "SFTPA2", "SFTPB", "SFTPC", "SFTPD", "ABCA3", "NAPSA"],
    "Acinar Cells": ["PRSS1", "PRSS2", "CPA1", "CPB1", "CTRB1", "PNLIP", "REG1A", "AMY2A", "CELA3A"],
    "Ductal Cells": ["KRT19", "KRT7", "CFTR", "SPP1", "MUC1", "SOX9"],
    "Alpha Cells": ["GCG", "TTR", "LOXL4", "ARX", "MAFB", "IRX2"],
    "Beta Cells": ["INS", "INS1", "INS2", "IAPP", "G6PC2", "PCSK1", "PDX1", "SLC30A8", "MAFA"],
    "Delta Cells": ["SST", "HHEX", "RBP4", "GHSR"],
    "PP Cells": ["PPY", "PYY", "CARTPT", "TSPAN8"],
    "Excitatory Neurons": ["SLC17A7", "SLC17A6", "CAMK2A", "SATB2", "CUX1", "TBR1", "NEUROD6"],
    "Inhibitory Neurons": ["GAD1", "GAD2", "SLC32A1", "DLX1", "DLX2", "SLC6A1"],
    "Astrocytes": ["AQP4", "GJA1", "ALDH1L1", "SLC1A3", "SLC1A2", "GFAP"],
    "Oligodendrocytes": ["MOG", "MBP", "MOBP", "CNP", "PLP1", "CLDN11"],
    "Oligodendrocyte Precursors": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2", "VCAN"],
    "Schwann Cells": ["MPZ", "PRX", "PMP22", "EGR2", "SOX10"],
    "Microglia": ["P2RY12", "TMEM119", "HEXB", "CX3CR1", "SALL1"],
}

# Schwannoma major lineage markers (curated from project plan)
# ============================================================
schwannoma_primary_labels = [
    "Schwann", "Fibroblast", "Endothelial", "Pericyte_SMC",
    "Macrophage_Myeloid", "T_NK", "B_Plasma",
]
schwannoma_auxiliary_labels = [
    "Perineurial", "Mast", "Neutrophil", "Cycling", "Epithelial_Mucosa",
]

schwannoma_major_markers = {
    "Schwann": ["SOX10","S100B","PLP1","MPZ","PMP22","ERBB3","NGFR","L1CAM","NCAM1","CADM2","CHL1","NRXN1","LAMA2"],
    "Fibroblast": ["COL1A1","COL1A2","DCN","LUM","COL3A1","PDGFRA","FBLN1","C7","CXCL12","MMP2"],
    "Endothelial": ["PECAM1","VWF","KDR","FLT1","EMCN","CLDN5","RAMP2","ESAM"],
    "Pericyte_SMC": ["RGS5","PDGFRB","CSPG4","ACTA2","TAGLN","MYH11","MCAM","NOTCH3"],
    "Perineurial": ["SLC2A1","CLDN1","MME","KRT18","KRT19","MUC1","ITGA6","LAMA2","DES"],
    "Macrophage_Myeloid": ["PTPRC","LYZ","CD68","CD14","LST1","AIF1","C1QA","C1QB","CSF1R","TYROBP","VSIG4"],
    "T_NK": ["PTPRC","CD3D","CD3E","TRAC","IL7R","CD8A","NKG7","GNLY","KLRD1","GZMB"],
    "B_Plasma": ["MS4A1","CD79A","CD79B","MZB1","JCHAIN","XBP1","IGHG1"],
    "Mast": ["TPSAB1","TPSB2","CPA3","KIT","MS4A2","HDC"],
    "Neutrophil": ["S100A8","S100A9","FCGR3B","CSF3R","CXCR2"],
    "Cycling": ["MKI67","TOP2A","UBE2C","STMN1","HMGB2","PCNA"],
    "Epithelial_Mucosa": ["KRT8","KRT18","KRT19","KRT1","EPCAM","SLPI","MUC1"],
}

# ============================================================
# Exploratory Schwann-cell states; exact literature derivation unverified
# ============================================================
sc_subtype_markers = {
    "Stress_SC":       ["JUN","JUNB","FOS","FOSB","EGR1","DUSP1","ATF3","HSPA1B"],
    "nmSC":            ["NRXN1","SCN7A","NCAM1","LAMA2","CHL1","GFRA3","CADM2"],
    "myeSC":           ["PRX","MPZ","MBP","NCMAP","MAL","ERBB4","MLIP","EGR2"],
    "IFN_Response_SC": ["ISG15","IFI44L","IFIT1","IFIT3","MX1","OAS1"],
    "MHC_II_SC":       ["CD74","HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1"],
    "Hypoxia_SC":      ["VEGFA","LOX","H19","HILPDA","ADM","PGK1","ENO1"],
    "Cycling_SC":      ["MKI67","TOP2A","CENPF","ASPM","NUSAP1"],
    "Injury_like_SC":  ["NGFR","RUNX2","GAP43","SPP1","TGFBI","CSF1"],
    "TGFBI_SC":        ["TGFBI","FN1","TGFBR1","SERPINE1","COL1A1"],
    "SERPINA3_SC":     ["SERPINA3","SOX2","NGFR","GAP43"],
    "ABCA8_myeSC":     ["ABCA8","EGR2","MPZ","MBP"],
    "trSC":            ["PMP2","FABP7","MAL"],
    "ECM_SC":          ["COL1A1","COL1A2","COL3A1","FN1","TNC"],
    "NOVhi_SC":        ["CCN3"],
    "FBXW7_SC":        ["FBXW7"],
}

# ============================================================
# Functional module gene sets (14 modules)
# ============================================================
module_sets = {
    "EMT":        ["VIM","FN1","CDH2","SNAI1","SNAI2","TWIST1","ZEB1","ZEB2","COL1A1","COL1A2","COL3A1","ACTA2"],
    "Hypoxia":    ["VEGFA","HIF1A","LDHA","PGK1","ENO1","SLC2A1","BNIP3","BNIP3L","HK2","ADM","LOX","H19"],
    "IFN_Response": ["ISG15","IFIT1","IFIT2","IFIT3","MX1","MX2","OAS1","OAS2","OASL","STAT1","IRF7","IFI44L"],
    "TNFA_Signaling": ["NFKBIA","NFKB1","JUN","JUNB","FOS","FOSB","ATF3","TNFAIP3","CXCL1","CXCL2","CXCL3","CCL2"],
    "OxPhos":     ["NDUFA1","NDUFA2","NDUFS1","SDHA","SDHB","UQCRC1","COX5A","COX6C","ATP5A1","ATP5B"],
    "Glycolysis": ["HK2","GPI","PFKL","ALDOA","GAPDH","PGK1","PGAM1","ENO1","PKM","LDHA"],
    "ECM_Remodeling": ["COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","FN1","TNC","MMP2","MMP14","TIMP1","SPP1"],
    "Antigen_Presentation": ["HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","CD74","CIITA"],
    "TGFB_Signaling": ["TGFB1","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4","TGFBI","SERPINE1","ACTA2"],
    "Neural_Features": ["NRXN1","NLGN1","CADM2","NCAM1","NGF","NGFR","GDNF","GFRA3","SCN7A","CHL1","LAMA2"],
    "Cytokine_Activity": ["CSF1","CSF1R","CCL2","CCL3","CCL5","CXCL12","CXCR4","IL6","TNF","IL1B","IL1R1"],
    "NGF_Signaling": ["NGF","NGFR","NTRK1","BDNF","GDNF","GFRA1","GFRA3","RET"],
    "Complement_Activation": ["C1QA","C1QB","C1QC","C2","C3","C4A","C4B","CFB","CFD","CFH"],
    "MHCII_Processing": ["HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","CD74","CTSS","CD86"],
}

# ============================================================
# Cell cycle genes
# ============================================================
S_GENES = [
    "MCM5","PCNA","TYMS","FEN1","MCM2","MCM4","RRM1","UNG","GINS2","MCM6",
    "CDCA7","DTL","PRIM1","UHRF1","CENPU","HELLS","RFC2","RPA2","NASP",
    "RAD51AP1","GMNN","WDR76","SLBP","CCNE2","UBR7","POLD3","MSH2","ATAD2",
    "RAD51","RRM2","CDC45","CDC6","EXO1","TIPIN","DSCC1","BLM","CASP8AP2",
    "USP1","CLSPN","POLA1","CHAF1B","BRIP1","E2F8",
]

G2M_GENES = [
    "HMGB2","CDK1","NUSAP1","UBE2C","BIRC5","TPX2","TOP2A","NDC80","CKS2",
    "NUF2","CKS1B","MKI67","TMPO","CENPF","TACC3","FAM64A","SMC4","CCNB2",
    "CKAP2L","CKAP2","AURKB","BUB1","KIF11","ANP32E","TUBB4B","GTSE1","KIF20B",
    "HJURP","CDCA3","HN1","CDC20","TTK","CDC25C","KIF2C","RANGAP1","NCAPD2",
    "DLGAP5","CDCA2","CDCA8","ECT2","KIF23","HMMR","AURKA","PSRC1","ANLN",
    "LBR","CKAP5","CENPE","CTCF","NEK2","G2E3","GAS2L3","CBX5","CENPA",
]

# ============================================================
# Exploratory T-cell states; not a published consensus table
# ============================================================
t_cell_markers = {
    "CD4_Naive":       ["CCR7","SELL","TCF7","LEF1","IL7R"],
    "CD4_Treg":        ["FOXP3","IL2RA","CTLA4","TNFRSF18","IKZF2"],
    "CD4_Th1":         ["IFNG","TBX21","STAT1","CXCR3"],
    "CD4_Th2":         ["GATA3","IL4","IL5","IL13","CCR4"],
    "CD4_Th17":        ["RORC","IL17A","IL17F","CCR6"],
    "CD4_Tfh":         ["BCL6","CXCR5","PDCD1","ICOS","IL21"],
    "CD8_Naive":       ["CCR7","SELL","TCF7","LEF1","CD8A"],
    "CD8_Tem":         ["GZMK","CCL5","NKG7","CX3CR1"],
    "CD8_Trm":         ["ITGAE","CD69","CXCR6","NR4A1"],
    "CD8_Exhausted":   ["PDCD1","HAVCR2","LAG3","TIGIT","TOX"],
    "CD8_Cytotoxic":   ["GZMB","PRF1","GNLY","NKG7","KLRD1"],
    "MAIT":            ["TRAV1-2","SLC4A10","KLRB1","ZBTB16"],
    "gdT":             ["TRDC","TRGC1","TRGC2","KLRC1"],
    "Proliferating_T": ["MKI67","TOP2A","STMN1","PCNA"],
    "ISGhi_T":         ["ISG15","IFIT1","IFIT3","MX1"],
}

# ============================================================
# Exploratory myeloid states; not a verbatim atlas reference
# ============================================================
myeloid_markers = {
    "TAM_C1qhi":        ["C1QA","C1QB","C1QC","APOE","TREM2","SPP1"],
    "TAM_MHCIIhi":      ["HLA-DRA","HLA-DRB1","CD74","AIF1","FCER1G"],
    "TAM_Proliferating": ["MKI67","TOP2A","PCNA","BIRC5"],
    "TAM_ISGhi":        ["ISG15","IFIT1","IFIT3","MX1"],
    "TAM_Hypoxia":      ["VEGFA","HILPDA","ADM","BNIP3"],
    "TAM_CXCL8hi":      ["CXCL8","CCL3","CCL4","IL1B"],
    "Mono_Classical":   ["CD14","VCAN","S100A8","S100A9"],
    "Mono_NonClassical": ["FCGR3A","ITGAL","CX3CR1"],
    "cDC1":             ["CLEC9A","XCR1","BATF3","IDO1"],
    "cDC2":             ["CD1C","FCER1A","CLEC10A"],
    "pDC":              ["CLEC4C","LILRA4","IRF7","TCF4"],
    "mregDC":           ["LAMP3","CCR7","FSCN1","CCL22"],
    "Neutrophil":       ["S100A8","S100A9","FCN1","CSF3R"],
    "Mast":             ["KIT","TPSAB1","CPA3","HDC"],
}


def resource_provenance(*names):
    """Bind each preset to its actual contents without inventing a literature source."""
    import hashlib
    import json

    collections = {
        "multi_tissue_markers": multi_tissue_markers,
        "immune_markers": immune_markers,
        "canonical_markers": canonical_markers, "schwannoma_major_markers": schwannoma_major_markers,
        "sc_subtype_markers": sc_subtype_markers, "module_sets": module_sets,
        "t_cell_markers": t_cell_markers, "myeloid_markers": myeloid_markers,
        "cell_cycle": {"S": S_GENES, "G2M": G2M_GENES},
    }
    result = {}
    for name in names or collections:
        values = collections[name]
        result[name] = {"genes": values,
            "sha256": hashlib.sha256(json.dumps(values, sort_keys=True, separators=(",", ":")).encode()).hexdigest(),
            "status": "literature_linked_preset" if name == "cell_cycle" else "project_curated_exploratory",
            "scope": "Exploratory preset, not a validated reference atlas or authoritative cell identity.",
            "references": ["https://doi.org/10.1126/science.aad0501",
                           "https://scanpy.readthedocs.io/en/stable/how-to/cell-cycle.html"] if name == "cell_cycle" else [],
            "limitations": "Static symbols may include historical aliases. Exact derivation and any modifications to published tables have not been verified."}
    if "multi_tissue_markers" in result:
        result["multi_tissue_markers"]["background"] = [
            "https://azimuth.hubmapconsortium.org/references/human_pancreas/",
            "https://azimuth.hubmapconsortium.org/references/mouse_motorcortex/",
            "https://azimuth.hubmapconsortium.org/references/human_lung_v2/",
        ]
    return result
