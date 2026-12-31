"""Review broad RNA labels against alternate partitions of the same graph."""

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .annotation import score_cluster_level
from .annotation_state import cluster_basis
from .gene_sets import resolve_gene_sets
from .lineage_qc import B_ANCHORS
from .lineage_review import RULES, review_lineages
from .utils import validate_fuzzy_graph

VERSION = "partition-review-v1"
TRIALS = ((13, .8), (37, .9), (71, 1.), (101, 1.1), (137, 1.2))
B_TYPES = ("B Cells", "Plasma Cells")


def resolve(data, markers, audit, details, votes):
    """Require repeated support and evidence in the actual cell. Never vote away a rare anchor."""
    if (not votes.index.equals(audit.index) or not votes.index.equals(data.obs_names)
            or votes.shape[1] != len(TRIALS) or not votes.columns.is_unique or not votes.index.is_unique):
        raise ValueError("Partition votes must align with the same cells.")
    original = audit.final
    frame = votes.copy()
    frame["before"] = original
    frame["after"] = original
    frame["decision"] = "kept"
    frame["candidate"] = ""
    panels, _ = resolve_gene_sets(data.var, markers, minimum=1)
    anchors, _ = resolve_gene_sets(data.var, {**{k: list(g[0]) for k, g in RULES.items()}, **B_ANCHORS}, minimum=1)
    matrix = data.layers.get("lognorm", data.X)
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if values.size and (not np.isfinite(values.min()) or not np.isfinite(values.max()) or values.min() < 0):
        raise ValueError("Partition review requires finite nonnegative expression.")

    def hits(label, resources=panels):
        ids = data.var_names.get_indexer(resources.get(label, []))
        return np.asarray((matrix[:, ids] > 0).sum(axis=1)).ravel()

    # A minority cluster may be merged at lower resolutions. Never override
    # explicit lineage evidence or convert one assigned family into another.
    groups = (("T Cells", "NK Cells"), ("Monocytes", "Macrophages"))
    accepted = original.ne("Unknown")
    positive_pair = details.best_score.gt(0) & details.second_score.gt(0)
    anchor_hits = {label: hits(label, anchors) for label in anchors}
    t_hits = anchor_hits.get("T Cells", np.zeros(data.n_obs, dtype=int))
    # Do not turn a competing lineage into a stable label by pooling it
    # into a broader category. Preserve the call and expose the conflict.
    b_votes = votes.isin(B_TYPES).sum(axis=1)
    conflict = (b_votes.ge(2) | original.isin(B_TYPES)) & (t_hits >= 2)
    frame.loc[conflict, "decision"] = "conflict"
    abstentions = votes.eq("Unknown").sum(axis=1)
    families = {label: pair for pair in groups for label in pair}
    for label, family in families.items():
        if not all(k in panels and len(anchors.get(k, [])) >= 2 for k in family):
            continue
        count = votes.eq(label).sum(axis=1)
        # Three concordant calls plus two abstentions are usable only with
        # strong individual evidence in an otherwise unresolved cluster.
        if count.max() < 3:
            continue
        panel_hits = hits(label)
        unanimous = count.add(abstentions).eq(len(TRIALS))
        winning = count.ge(4) | (count.eq(3) & unanimous & ~accepted & (panel_hits >= 3))
        if not winning.any():
            continue
        frame.loc[winning, "candidate"] = label
        different = winning & original.ne(label)
        if not different.any():
            continue
        # An abstention is not an opposing vote. Do not fill unknowns
        # across lineage boundaries even when a trial merged two populations.
        contenders = positive_pair & details.best_label.isin(family) & details.second_label.isin(family)
        eligible = ~accepted & unanimous & audit.cluster.isin(details.loc[contenders, "cluster"].astype(str))
        myeloid = family == ("Monocytes", "Macrophages")
        if not myeloid:
            eligible |= original.isin(family) & audit.decision.eq("cluster_only")
        # Unknown myeloid ties are recorded as "conflict" even without
        # competing cell evidence. Check the actual opposing program.
        update = different & eligible & (panel_hits >= 2) & audit.decision.ne("limited_panel")
        opposing = np.zeros(data.n_obs, dtype=bool)
        for other, n in anchor_hits.items():
            if other != label:
                veto = (other == "Dendritic Cells" or (myeloid and other in family)
                        or (label, other) == ("NK Cells", "T Cells"))
                opposing |= n >= (1 if veto else 2)
        frame.loc[update & opposing, "decision"] = "conflict"
        update &= ~opposing & ~conflict & (anchor_hits[label] >= (1 if label == "T Cells" else 2))
        frame.loc[update, "after"] = label
        frame.loc[update, "decision"] = "consensus"

    frame["votes"] = votes.eq(frame.after, axis=0).sum(axis=1)
    split = votes.ne(original, axis=0).any(axis=1)
    frame.loc[split & frame.decision.eq("kept"), "decision"] = "review"
    return frame


def partition_review(data, markers, audit, details):
    """Only reuse the intact graph/partition recorded by in-memory S08."""
    from ..modules.s08_clustering import _graph_digests
    import scanpy as sc

    graph = data.obsp.get("connectivities")
    info = data.uns.get("leiden")
    if (not isinstance(info, dict) or graph is None or "leiden" not in data.obs
            or not 500 <= data.n_obs <= 50000):
        return None
    basis = info.get("scatelier_basis")
    if not isinstance(basis, dict) or basis.get("cells") != cluster_basis(data, "leiden")["sha256"]:
        return None
    resolution = basis.get("resolution")
    if (not isinstance(resolution, (float, np.floating)) or not .1 <= resolution <= 3
            or getattr(graph, "nnz", 5000001) > 5000000
            or basis.get("graph") != _graph_digests(graph)["weighted_graph_sha256"]):
        return None
    validate_fuzzy_graph(graph, data.n_obs)
    # No expression copy: only the trial labels live in the temporary object.
    work = ad.AnnData(X=data.layers.get("lognorm", data.X),
                      obs=pd.DataFrame(index=data.obs_names), var=data.var.copy())
    votes = {}
    for seed, factor in TRIALS:
        sc.tl.leiden(work, adjacency=graph, resolution=resolution * factor, flavor="igraph",
                     n_iterations=2, directed=False, random_state=seed)
        clusters = work.obs.leiden.astype(str)
        if clusters.nunique() > 200:
            return None
        mapping, _, labels, _ = score_cluster_level(
            work, markers, return_details=True, require_enrichment=True)
        trial = review_lineages(work, clusters, clusters.map(mapping), cluster_labels=labels)
        votes[f"seed_{seed}"] = trial.final
    from .neighborhood_review import evidence, reconcile
    trials = pd.DataFrame(votes)
    frame = resolve(data, markers, audit, details, trials)
    try:
        local = evidence(data, basis)
        if local is None:
            return frame
        labels = details.set_index(details.cluster.astype(str))
        best = audit.cluster.map(labels.best_label.where(labels.best_score.gt(0)))
        second = audit.cluster.map(labels.second_label.where(labels.second_score.gt(0)))
        result = reconcile(frame, audit, best, second, local)
        result["votes"] = trials.eq(result.after, axis=0).sum(axis=1)
        return result
    except (ValueError, KeyError, TypeError, IndexError, RuntimeError, ArithmeticError, MemoryError, ImportError):
        frame.attrs["neighborhood_failed"] = True
        return frame
