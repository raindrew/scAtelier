"""Per-cell corroboration across graphs. No feedback from revised or imported labels."""

import anndata as ad
import pandas as pd
import scanpy as sc
from sklearn import config_context

from .annotation import score_cluster_level
from . import cell_first
from .cell_first import T_CHECK
from .lineage_qc import programs
from .lineage_review import review_lineages
from .neighborhood_review import FAMILIES
from .scanpy_inputs import compute_neighbors

VERSION = "graph-consensus-v1"
GRAPHS = ((13, 151), (20, 157), (26, 163))
REFERENCE_SHA256 = "290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502"
REFERENCE_TYPES = {
    "T Cells": ("Tem/Temra cytotoxic T cells", "Tem/Trm cytotoxic T cells", "Trm cytotoxic T cells",
                "Tcm/Naive cytotoxic T cells", "Tcm/Naive helper T cells", "Tem/Effector helper T cells",
                "Regulatory T cells", "gamma-delta T cells", "CRTAM+ gamma-delta T cells"),
    "NK Cells": ("CD16+ NK cells", "CD16- NK cells", "NK cells", "Cycling NK cells"),
    "Monocytes": ("Monocytes", "Classical monocytes", "Non-classical monocytes"),
    "Macrophages": ("Macrophages", "Alveolar macrophages", "Intermediate macrophages"),
}


def rebuild(data, markers, basis, progress=None):
    """Caller verified the S08 coordinates and cell order in neighborhood review."""
    rep, dims = basis["representation"], basis["n_pcs"]
    work = ad.AnnData(X=data.layers.get("lognorm", data.X),
                      obs=pd.DataFrame(index=data.obs_names), var=data.var.copy())
    work.obsm[rep] = data.obsm[rep][:, :dims].copy()
    calls = {}
    with config_context(working_memory=128):
        for k, seed in GRAPHS:
            if progress:
                progress.check_cancelled()
            compute_neighbors(work, n_neighbors=k, n_pcs=dims, use_rep=rep,
                              random_state=seed, transformer="sklearn")
            sc.tl.leiden(work, adjacency=work.obsp["connectivities"], resolution=basis["resolution"],
                         flavor="igraph", n_iterations=2, directed=False, random_state=seed)
            clusters = work.obs.leiden.astype(str)
            if not 2 <= clusters.nunique() <= 200:
                raise ValueError("Graph review needs 2–200 clusters per graph.")
            mapping, _, details, _ = score_cluster_level(
                work, markers, return_details=True, require_enrichment=True)
            calls[f"graph_k{k}"] = review_lineages(
                work, clusters, clusters.map(mapping), cluster_labels=details).final
    return pd.DataFrame(calls, index=data.obs_names)


def reference_labels(calls):
    """Only exact fine classes; ILC, NKT, mono-mac and precursors cannot arbitrate."""
    mapping = {fine: broad for broad, labels in REFERENCE_TYPES.items() for fine in labels}
    score, gap = calls.confidence, calls.score_gap
    valid = (score.between(.75, 1) & gap.between(.25, score) & calls.label.eq(calls.prediction)
             & score.eq(calls.max_score))
    return calls.label.map(mapping).where(valid).fillna("")


def _eligible(obs):
    fields = ["predicted_doublet", "doublet_candidate", "doublet_watch", "doublet_recovered", "qc_rna_review"]
    if "doublet_status" not in obs or not set(fields).issubset(obs):
        return pd.Series(False, index=obs.index)
    return obs.doublet_status.eq("tested").fillna(False) & obs[fields].eq(False).fillna(False).all(axis=1)


def reconcile(data, frame, audit, best, second, graphs, reference=None):
    """Use the same policy for each cell, without consulting any evaluation labels."""
    index = data.obs_names
    if (not index.is_unique or not all(x.index.equals(index) for x in (frame, audit, best, second, graphs))
            or list(graphs.columns) != [f"graph_k{k}" for k, _ in GRAPHS]
            or graphs.isna().any().any() or graphs.eq("").any().any()
            or (reference is not None and not reference.index.equals(index))):
        raise ValueError("Unaligned graph or reference evidence.")
    matrix = data.layers.get("lognorm", data.X)
    measured = programs(data, matrix)
    if measured is None:
        raise ValueError("Incomplete lineage panel.")
    signal, support, anchors = measured
    eligible = _eligible(data.obs)
    hits = cell_first.detections(data, matrix, cell_first.PANELS)
    proposal = cell_first.propose(hits, support, anchors, eligible)
    result = frame.join(graphs)
    result["cell_proposal"] = proposal
    result["before_graph"] = frame.after
    trials = frame.filter(regex=r"^seed_[0-9]+$")
    if trials.shape[1] != 5 or not trials.columns.is_unique:
        raise ValueError("Missing partition votes.")
    if reference is not None:
        ref = reference_labels(reference)
        result["reference_family"] = ref
        result["reference_call"] = reference.prediction
        result["reference_score"] = reference.confidence
        result["reference_margin"] = reference.score_gap
    for pair in FAMILIES:
        within = frame.after.isin(pair)
        tied = frame.after.eq("Unknown") & best.isin(pair) & second.isin(pair) & best.ne(second)
        open_call = (within & audit.decision.eq("cluster_only")) | tied
        allowed = eligible & frame.decision.isin(["kept", "review"]) & audit.decision.ne("limited_panel")
        for label in pair:
            other = pair[1] if label == pair[0] else pair[0]
            strong = signal.eq(label) & anchors[label].ge(2) & anchors[other].eq(0)
            veto = anchors["Dendritic Cells"].gt(0) | anchors.drop(columns=list(pair)).ge(2).any(axis=1)
            count = graphs.eq(label).sum(axis=1)
            # No positive cluster pair: require nested neighborhoods and
            # corroboration on this graph, with no competing known vote.
            sparse = (frame.after.eq("Unknown") & best.fillna("").eq("") & frame.local_label.eq(label)
                      & trials.eq(label).sum(axis=1).ge(3) & trials.isin([label, "Unknown"]).all(axis=1)
                      & count.eq(len(GRAPHS)))
            if reference is None:
                select = (open_call | sparse) & strong & count.eq(len(GRAPHS))
            else:
                select = (open_call | sparse) & strong
                if label == "T Cells" and T_CHECK.keys() <= hits.keys():
                    # Cytotoxic T cells can co-express NK effectors. Require
                    # receptor RNA plus an independent classifier in that case.
                    select |= (within & audit.decision.isin(["cluster_only", "conflict"])
                               & count.eq(len(GRAPHS)) & cell_first.t_support(hits))
                select &= ref.eq(label) & count.ge(2) & graphs.isin(pair).all(axis=1)
            change = allowed & select & ~veto & frame.after.ne(label)
            result.loc[change, "after"] = label
            result.loc[change, "decision"] = "cross_graph" if reference is None else "reference_graph"

    # Keep the graph-only counterfactual. Never replace an earlier correction.
    result["before_cell"] = result.after
    unresolved = (frame.decision.isin(["kept", "review"]) & result.after.eq(frame.after)
                  & audit.decision.isin(["cluster_only", "conflict", "unchanged"]))
    if reference is not None:
        unresolved &= ref.eq(proposal)
    from_unknown = frame.after.eq("Unknown") & graphs.eq(proposal, axis=0).sum(axis=1).ge(2)
    for pair in FAMILIES:
        candidate = proposal.isin(pair) & graphs.isin([*pair, "Unknown"]).all(axis=1)
        # A known pair needs cell evidence, not a cluster majority. Abstentions
        # need additional positive corroboration before assigning a new label.
        change = unresolved & candidate & (frame.after.isin(pair) | from_unknown) & proposal.ne(frame.after)
        result.loc[change, "after"] = proposal[change]
        result.loc[change, "decision"] = "cell_first"

    votes = graphs.eq(result.after, axis=0).sum(axis=1)
    result["graph_votes"] = votes
    opposed = ((signal.ne("") & signal.ne(result.after)) | (proposal.ne("") & proposal.ne(result.after))
               | frame.decision.eq("conflict")
               | audit.decision.isin(["conflict", "isolated", "limited_panel"]))
    if "doublet_status" in data.obs:
        opposed |= ~eligible
    if reference is not None:
        result["reference_conflict"] = ref.ne("") & result.after.ne("Unknown") & ref.ne(result.after)
        opposed |= result.reference_conflict
    result["graph_confidence"] = "low"
    result.loc[votes.ge(2) & ~opposed & result.after.ne("Unknown"), "graph_confidence"] = "moderate"
    strong = votes.eq(len(GRAPHS)) & signal.eq(result.after) & eligible & ~opposed
    if reference is not None:
        strong &= ref.eq(result.after)
    result.loc[strong, "graph_confidence"] = "high"
    return result


def review(data, markers, frame, audit, details, use_reference, progress=None):
    """Only called after a successful neighborhood review on intact S08 coordinates."""
    from .reference_labels import predict, IMMUNE_MODELS

    basis = data.uns["leiden"]["scatelier_basis"]
    graphs = rebuild(data, markers, basis, progress)
    reference = None
    info = {}
    if use_reference:
        # CellTypist can raise a plain Exception for unavailable models.
        try:
            reference, info = predict(data, IMMUNE_MODELS[1], .75, expected_sha256=REFERENCE_SHA256)
        except Exception as exc:
            raise ValueError("Unable to score the immune graph reference.") from exc
    labels = details.set_index(details.cluster.astype(str))
    best = audit.cluster.map(labels.best_label.where(labels.best_score.gt(0)))
    second = audit.cluster.map(labels.second_label.where(labels.second_score.gt(0)))
    result = reconcile(data, frame, audit, best, second, graphs, reference)
    result["votes"] = frame.filter(regex=r"^seed_[0-9]+$").eq(result.after, axis=0).sum(axis=1)
    return result, info
