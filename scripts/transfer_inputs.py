"""Verified public inputs for the held-out assistant suite. No downloads or project scanning."""

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.input_profile import input_profile


SUITE = Path(__file__).with_name("assistant_transfer_v1.json")
SUITE_SHA = "82305663866e83192f117860c17f3f1ede9f3195ba7923ca8a5c7f6be7cb6099"
SOURCES = {
    "brain": ("neuron_1k_v3_filtered_feature_bc_matrix.h5",
              "78166dda24a6103f6b690e0e5a392d89f9da429b84ee265ee4a0f4621f607695"),
    "glioma": ("GSE84465_GBM_All_data.csv.gz",
               "6431e67742c1f380412a29909bd9c9d297ee5a4966f9d43cdcd0ebff2eebc11e"),
    "islet": ("GSE85241_cellsystems_dataset_4donors_updated.csv.gz",
              "2f253ffb1f6d54f6bb259e862195f5c20ea3f13e00471b9864ff92773658f513"),
    "melanoma": ("GSE72056_melanoma_single_cell_revised_v2.txt.gz",
                 "c1417602bec11b18bc421d899a5ceb1fd64dbb1fab5f5f20f1f186e347e7d12b"),
}


def questions():
    raw = SUITE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SUITE_SHA:
        raise ValueError("Transfer suite changed; freeze a new version first.")
    return json.loads(raw)


def require(condition, description):
    if not condition:
        raise ValueError("Transfer mismatch: " + description)


def verify_files(folder):
    files = {}
    for dataset, (name, digest) in SOURCES.items():
        path = folder / name
        with path.open("rb") as handle:
            require(hashlib.file_digest(handle, "sha256").hexdigest() == digest, dataset)
        files[dataset] = path
    return files


def counts(data):
    x = data.X
    total = np.asarray(x.sum(axis=1)).ravel()
    genes = np.asarray((x > 0).sum(axis=1)).ravel()
    mt = data.var_names.str.upper().str.startswith("MT-")
    pct = 100 * np.asarray(x[:, mt].sum(axis=1)).ravel() / np.maximum(1, total) if mt.any() else None
    return total, genes, pct


def expected_flags(data, dataset):
    total, genes, pct = counts(data)
    if dataset == "brain":
        return (total >= 800) & (total <= 50000) & (genes >= 350) & (genes <= 8100) & (pct <= 15)
    require(dataset == "glioma" and pct is None, "unexpected QC dataset")
    return (total >= 20000) & (genes >= 900)


def load_inputs(folder):
    import scanpy as sc

    paths = verify_files(folder)
    # These two processed matrices are evidence for interpretation, never count inputs.
    meta = pd.read_csv(paths["melanoma"], sep="\t", index_col=0, nrows=3)
    tumor, code, subtype = (row for _, row in meta.iterrows())
    proportions = code.eq(2).groupby(tumor).mean()
    require(meta.columns.is_unique and code.value_counts().to_dict() == {0: 132, 1: 3256, 2: 1257}
            and len(proportions) == 19 and round(100 * proportions.mean(), 2) == 26.24
            and proportions.eq(0).sum() == 4 and code[subtype.eq(1)].value_counts().to_dict()
            == {0: 24, 1: 2040, 2: 4}, "melanoma label cross-tab")
    islet = pd.read_csv(paths["islet"], sep="\t", index_col=0)
    require(islet.shape == (19140, 3072) and islet.columns.is_unique
            and islet.columns.str.split("-").str[0].value_counts().tolist() == [768] * 4
            and islet.columns.str.split("_").str[0].nunique() == 32
            and (islet.to_numpy() % 1 != 0).sum() == 12442034
            and islet.loc["INS__chr11"].gt(0).sum() == 1572, "islet summary")
    del islet
    brain = sc.read_10x_h5(paths["brain"])
    brain.var_names_make_unique()
    brain.obs["assay"] = "10x"
    brain.obs["species"] = "mouse"
    _, genes, pct = counts(brain)
    require(brain.shape == (1301, 31053) and (genes < 350).sum() == 82 and (pct > 15).sum() == 224
            and ((genes < 350) & (pct > 15)).sum() == 54, "brain overlap")
    frame = pd.read_csv(paths["glioma"], sep=" ", index_col=0)
    glioma = ad.AnnData(sparse.csr_matrix(frame.to_numpy().T), obs=pd.DataFrame(index=frame.columns),
                       var=pd.DataFrame(index=frame.index))
    del frame
    glioma.obs["assay"] = "Smart-seq2"
    glioma.obs["species"] = "human"
    total, genes, pct = counts(glioma)
    require(glioma.shape == (3589, 23465) and pct is None and (total > 50000).sum() == 3545
            and (genes > 8100).sum() == 2, "glioma caps")
    contexts = {}
    for key, data in [("E1", brain), ("E2", glioma)]:
        require(data.obs_names.is_unique and data.var_names.is_unique, "duplicate identifiers")
        context = AnalysisContext(adata=data)
        context.mark_complete("s01_load", {"metrics": {"n_cells": data.n_obs, "n_genes": data.n_vars},
                                           "artifacts": {"input_profile": input_profile(data)}})
        contexts[key] = context
    return contexts
