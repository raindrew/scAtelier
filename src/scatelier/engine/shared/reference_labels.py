"""Read-only CellTypist inference and diagnostics; never broadcast a vote to every cell."""

from hashlib import sha256
from importlib.metadata import version
import os
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy.sparse import issparse

from scatelier.engine.shared import (
    annotation_reliability, embedding_atlas, immune_transfer, myeloid_consensus, myeloid_state, state_mapping,
)
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.myeloid import COLUMNS as MYELOID_COLUMNS
from scatelier.engine.shared.rare_immune import REVIEW_COLUMNS

IMMUNE_MODELS = ("Immune_All_High.pkl", "Immune_All_Low.pkl")
MODEL_NAMES = (*IMMUNE_MODELS, "Developing_Human_Thymus.pkl", "Human_Colon_Atlas.pkl",
               "Human_Lung_Atlas.pkl", "Human_Fetal_Lung.pkl")
EVIDENCE_COLUMNS = ("celltypist_prediction", "celltypist_max_score", "celltypist_confidence",
                    "celltypist_label", "celltypist_cluster_agreement", "celltypist_subtype",
                    "celltypist_subtype_score", "celltypist_subtype_prediction",
                    "celltypist_runner_up", "celltypist_score_gap", *REVIEW_COLUMNS, *MYELOID_COLUMNS,
                    *state_mapping.COLUMNS, *immune_transfer.COLUMNS, *myeloid_state.COLUMNS,
                    *annotation_reliability.COLUMNS, *myeloid_consensus.COLUMNS, *embedding_atlas.COLUMNS)


def missing_models(params):
    if params.get("method", "score_cluster") == "score_cluster" and params.get("graph_reference") is True:
        return missing_models({"method": "celltypist", "celltypist_model": IMMUNE_MODELS[1]})
    if params.get("method") not in {"pbmc_reference", "rare_immune", "celltypist", "immune_transfer"}:
        return []
    folder = Path(os.environ.get("CELLTYPIST_FOLDER", Path.home() / ".celltypist")) / "data" / "models"
    names = [params.get("celltypist_model", IMMUNE_MODELS[1])] if params["method"] == "celltypist" else IMMUNE_MODELS
    if params["method"] == "immune_transfer":
        names = (*names, immune_transfer.MODEL)
    if (params["method"] == "rare_immune" and params.get("state_mapping")
            and params.get("immune_tissue", "general") != "general"):
        names = (*names, state_mapping.MODEL)
    return [name for name in names if name in (*MODEL_NAMES, state_mapping.MODEL) and not (folder / name).is_file()]


def _symbols(var):
    ids = var.index.astype(str)
    if not ids.is_unique:
        raise ValueError(t("Reference annotation requires unique feature IDs."))
    if not ids.str.match(r"^ENS[A-Z]*G\d+").any():
        return ids
    for key in ("gene_symbols", "gene_symbol", "gene_names", "feature_name", "symbol"):
        if key in var:
            sym = var[key].astype("string").str.strip()
            use = sym.notna() & sym.ne("") & ~sym.duplicated(keep=False) & ~sym.isin(ids)
            return pd.Index(np.where(use, sym, ids))
    return ids


def _input_block(data, start, stop, symbols, counts):
    matrix = data.layers.get("counts", data.layers.get("lognorm", data.X))
    x = matrix[start:stop].astype(np.float32, copy=True)
    values = x.data if issparse(x) else x
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(t("CellTypist requires non-negative finite counts or log1p CP10K."))
    work = anndata.AnnData(x, obs=pd.DataFrame(index=data.obs_names[start:stop]),
                          var=pd.DataFrame(index=symbols))
    if counts:
        import scanpy as sc
        sc.pp.normalize_total(work, target_sum=1e4)
        sc.pp.log1p(work)
    elif (values.size and values.max() > 9.211) or not np.allclose(
        np.asarray(np.expm1(x).sum(axis=1)).ravel(), 1e4, rtol=0.01
    ):
        raise ValueError(t("CellTypist requires non-negative finite counts or log1p CP10K."))
    return work


def _aligned(frame, ids):
    frame = frame.copy(deep=False)
    frame.index = frame.index.astype(str)
    if not frame.index.is_unique or not frame.columns.is_unique or len(frame) != len(ids) or not ids.isin(frame.index).all():
        raise ValueError(t("Model output does not match the cell IDs. No labels applied."))
    return frame.reindex(ids)


def predict(data, model, threshold, majority_voting=False, block_size=2048, *, expected_sha256=None):
    import warnings
    # CellTypist 1.7 imports Scanpy's deprecated version property at import time.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=r"`__version__` is deprecated.*scanpy",
                                category=FutureWarning, module=r"celltypist\.classifier$")
        import celltypist
        from celltypist import models

    if block_size <= 0:
        raise ValueError("Invalid inference block size.")
    if model not in (*MODEL_NAMES, state_mapping.MODEL):
        raise ValueError(t("Choose a supported CellTypist model."))
    if not 0 <= threshold <= 1 or not data.n_obs or not data.obs_names.is_unique:
        raise ValueError(t("Use unique cell IDs and a model threshold between 0 and 1."))
    path = Path(models.get_model_path(model))
    if not path.is_file():
        models.download_models(force_update=False, model=model)
    symbols = _symbols(data.var)
    counts = "counts" in data.layers
    if not counts and "lognorm" not in data.layers:
        # Determine the input scale once, not independently for each chunk.
        x = data.X.data if issparse(data.X) else data.X
        counts = True
        if not np.issubdtype(x.dtype, np.integer):
            for start in range(0, len(x), block_size):
                block = x[start:start + block_size]
                if not np.equal(block, np.floor(block)).all():
                    counts = False
                    break
    info = {"model": model, "celltypist_version": version("celltypist"),
            "sklearn_runtime": version("scikit-learn"),
            "input": "counts_to_log1p_cp10k" if counts else "lognorm" if "lognorm" in data.layers else "X",
            "min_confidence": threshold, "majority_voting": majority_voting}
    if path.is_file():
        info["model_sha256"] = sha256(path.read_bytes()).hexdigest()
    if expected_sha256 is not None and info.get("model_sha256") != expected_sha256:
        raise ValueError(t("Unexpected reference version. Check the model before annotating."))
    if model == state_mapping.MODEL and info.get("model_sha256") != state_mapping.SHA256:
        raise ValueError(t("Unexpected blood state model version. Check the reference or disable state mapping."))
    # Keep the legacy explicit majority-vote helper whole. Voting on arbitrary
    # chunks would change the neighborhood graph and the predicted labels.
    if majority_voting:
        block_size = data.n_obs
    # Reuse one local model across batches; do not reload the weights per block.
    from sklearn.exceptions import InconsistentVersionWarning

    # Keep sklearn's warning visible and attach the training version to this run.
    notices = []
    try:
        with warnings.catch_warnings(record=True) as notices:
            warnings.simplefilter("always", InconsistentVersionWarning)
            classifier = models.Model.load(str(path))
    finally:
        for notice in notices:
            if isinstance(notice.message, InconsistentVersionWarning):
                info["sklearn_training"] = notice.message.original_sklearn_version
            warnings.warn_explicit(notice.message, notice.category, notice.filename, notice.lineno)
    blocks = []
    for start in range(0, data.n_obs, block_size):
        stop = min(data.n_obs, start + block_size)
        work = _input_block(data, start, stop, symbols, counts)
        ids = work.obs_names.copy()
        empty = np.asarray(work.X.sum(axis=1)).ravel() == 0
        prediction = celltypist.annotate(work, model=classifier, majority_voting=majority_voting)
        labels = _aligned(prediction.predicted_labels, ids)
        raw = labels["predicted_labels"].astype("string").fillna("Unknown").astype(object)
        voted = labels["majority_voting"] if majority_voting and "majority_voting" in labels else raw
        assigned = voted.astype("string").fillna("Unknown").astype(object)
        probability = getattr(prediction, "probability_matrix", None)
        info["probability_available"] = probability is not None
        scores = np.full(len(ids), np.nan)
        maxima = scores.copy()
        diagnostics = {}
        if model == state_mapping.MODEL:
            values, coverage = state_mapping.evidence(work, classifier, _aligned(prediction.decision_matrix, ids))
            info.update(state_version=state_mapping.VERSION, feature_coverage=coverage,
                        stability_folds=state_mapping.FOLDS)
            diagnostics.update(values.items())
        if probability is not None:
            prob = _aligned(probability, ids)
            col = prob.columns.get_indexer(assigned)
            matched = col >= 0
            scores[matched] = prob.to_numpy()[np.flatnonzero(matched), col[matched]]
            maxima = prob.max(axis=1).to_numpy(dtype=float)
            if prob.shape[1] > 1:
                matrix = prob.to_numpy(dtype=float, copy=True)
                best = prob.columns.get_indexer(raw)
                rows = np.flatnonzero(best >= 0)
                matrix[rows, best[rows]] = -np.inf
                order = matrix.argmax(axis=1)
                diagnostics["runner_up"] = prob.columns.to_numpy()[order]
                diagnostics["score_gap"] = maxima - matrix[np.arange(len(ids)), order]
            assigned.loc[~np.isfinite(scores) | (scores < threshold) | (scores > 1)] = "Unknown"
        elif not majority_voting:
            raise ValueError(t("CellTypist returned no model scores. No labels applied."))
        assigned.loc[empty] = "Unknown"
        blocks.append(pd.DataFrame({"prediction": raw, "label": assigned, "confidence": scores,
                                    "max_score": maxima, **diagnostics}, index=ids))
    return pd.concat(blocks), info


def subtype_review(broad, subtype, *, include_counts=False):
    """Flag unusual label pairs within this run, never infer a biological hierarchy."""
    pairs = pd.DataFrame({"broad": broad, "subtype": subtype})
    pairs = pairs.loc[~pairs.isin(["Unknown", ""]).any(axis=1)].dropna()
    counts = pairs.value_counts(sort=False).rename("cells").reset_index()
    totals = counts.groupby("subtype", observed=True)["cells"].transform("sum")
    majority = counts[(counts.cells >= 3) & (2 * counts.cells > totals)]
    usual = pairs.subtype.map(majority.set_index("subtype").broad)
    unusual = usual[usual.notna() & usual.astype(str).ne(pairs.broad.astype(str))]
    if not include_counts:
        return unusual
    counts["pct"] = (100 * counts.cells / totals).round(2)
    counts["usual"] = counts.index.isin(majority.index)
    return unusual, counts.sort_values(["subtype", "cells", "broad"], ascending=[True, False, True])


def cluster_summary(clusters, labels):
    """Strict majority including abstentions. Minority labels remain in per-cell output."""
    counts = (pd.DataFrame({"cluster": clusters.astype(str), "label": labels.astype(str)})
              .value_counts(sort=False).rename("cells").reset_index())
    counts["total"] = counts.groupby("cluster")["cells"].transform("sum")
    counts["fraction"] = counts.cells / counts.total
    known = counts[counts.label != "Unknown"].sort_values("cells", ascending=False)
    best = known.drop_duplicates("cluster").set_index("cluster")
    mapping = {key: "Unknown" for key in counts.cluster.unique()}
    mapping.update(best.loc[best.fraction > .5, "label"].to_dict())
    counts["mixed"] = counts.cluster.isin(known.loc[
        (known.cells >= 3) & (known.fraction >= .05), "cluster"
    ].value_counts().loc[lambda values: values >= 2].index)
    agreement = clusters.astype(str).map(best.fraction.to_dict()).fillna(0.0)
    return mapping, agreement, counts
