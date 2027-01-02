import hashlib

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.shared import lineage_qc as qc
from scatelier.engine.shared import neighborhood_review as nr
from scatelier.engine.shared.stable_review import review_mask

T, NK = nr.FAMILIES[0]


@pytest.fixture
def capture():
    genes = sorted({g for pair in qc.RULES.values() for panel in pair for g in panel}
                   | {g for k, v in qc.B_ANCHORS.items() for g in v + qc.multi_tissue_markers[k]})
    x = np.zeros((2000, len(genes)))
    for g in ["NCR1", "KLRF1", "GNLY"]:
        x[:200, genes.index(g)] = 1
        x[1000:1100, genes.index(g)] = 1
    x[0, genes.index("CD3D")] = 1
    data = ad.AnnData(sparse.csr_matrix(x), var=pd.DataFrame(index=genes))
    data.uns["scatelier_qc"] = dict(method="adaptive", batch_key="sample", mt_available=True,
                                    n_mads=5., mad_scale=1.4826)
    o = data.obs
    o["sample"] = np.repeat(["a", "b"], 1000)
    o["pct_counts_mt"] = np.tile([8., 10., 12.], 667)[:2000]
    ids = o.index[np.arange(len(o)) % 1000 < 20]
    o.loc[ids, "pct_counts_mt"] = 17.
    o.loc["1", "pct_counts_mt"] = 18.1
    o["qc_pass"] = ~o.index.isin(ids)
    o["qc_adaptive_only"] = ~o.qc_pass
    o["qc_reason"] = np.where(o.qc_pass, "", "pct_counts_mt")
    o["total_counts"] = 1600
    o["n_genes_by_counts"] = 750
    o.loc["2", "qc_adaptive_only"] = False
    o.loc["3", "qc_reason"] = "pct_counts_mt;total_counts"
    o.loc["4", "n_genes_by_counts"] = 499
    return data


def test_mt_signal_uses_within_library_and_excludes_tiny_groups():
    table = pd.DataFrame(dict(rna_proxy=["A", "B", "C"], cells=[100, 100, 6],
                              adaptive_mt_only=[25, 18, 5], mt_loss_pct=[25., 18., 83.3],
                              library_mt_loss_pct=[23., 4., 4.]))
    assert qc.loss_signal(table) == dict(proxy="B", cells=100, flagged=18, library_pct=4.)
    assert not qc.loss_signal(table.drop(index=1))


def test_same_capture_loss_and_quality_gates_do_not_rescue_at_qc(capture):
    o = capture.obs
    before = o.copy()
    table = qc.assess(capture, capture.X)
    assert set(table["sample"]) == {"a", "b"}
    assert table.set_index("sample").loc["a", "cells"] == 199
    assert table.set_index("sample").loc["b", "cells"] == 100
    assert o.index[qc.lineage_mask(capture, "sample")].tolist() == list(map(str, range(5, 20)))
    assert not qc.lineage_mask(capture, "other").any()
    assert not review_mask(capture, "sample").any()
    pd.testing.assert_frame_equal(o[before.columns], before)


@pytest.mark.parametrize("reason", ["missing", "uniform", "manual", "constant", "no_mt"])
def test_proxies_abstain(capture, reason):
    o = capture.obs
    if reason == "missing":
        capture = capture[:, ~capture.var_names.isin(qc.RULES[T][0])].copy()
    if reason == "uniform":
        o.loc[o.index[300:500], ["qc_pass", "qc_adaptive_only", "qc_reason"]] = [False, True, "pct_counts_mt"]
    if reason == "manual":
        capture.uns["scatelier_qc"]["method"] = "manual"
    if reason == "constant":
        o.loc[o.qc_pass, "pct_counts_mt"] = 10.
    if reason == "no_mt":
        capture.uns["scatelier_qc"]["mt_available"] = False
    qc.assess(capture, capture.X)
    assert not qc.lineage_mask(capture, "sample").any()


def test_neighborhood_requires_exact_representation_and_excludes_self(capture):
    x = np.random.default_rng(2).normal(size=(len(capture), 4))
    capture.obsm["X_pca"] = x
    basis = dict(representation="X_pca", n_pcs=4, coordinates_sha256=hashlib.sha256(x.tobytes()).hexdigest())
    result = nr.evidence(capture, basis)
    assert result.index.equals(capture.obs_names)
    assert nr.evidence(capture, dict(basis, representation="BBKNN")) is None
    capture.obsm["X_pca"][0, 0] += 1
    assert nr.evidence(capture, basis) is None


def test_both_scales_require_own_evidence_and_no_opposing_anchors():
    n = 40
    proxy = pd.Series([NK] * 10 + [""] * 30)
    ids = np.tile(np.arange(31), (n, 1))
    dist = ids.copy()
    ids[0, 0] = 39
    ids[1, [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18]] = [*range(12, 19), *range(7)]
    dist[2, 12] = dist[2, 11]
    anchors = pd.DataFrame(0, index=proxy.index, columns=list(qc.RULES))
    anchors[NK] = 1
    anchors.loc[3, T] = 1
    anchors.loc[4, "Dendritic Cells"] = 1
    support = anchors * 2
    support.loc[5, NK] = 1
    result = nr.summarize(proxy, support, anchors, dist, ids)
    assert result.local_label.iloc[:6].eq("").all()
    assert result.local_label.iloc[6:].eq(NK).all()
    assert result.loc[6, ["near_support", "wide_support"]].tolist() == [10, 10]


def test_local_review_preserves_consensus_and_assigned_myeloid():
    mono, mac = nr.FAMILIES[1]
    labels = [T, T, T, T, mono, "Unknown", "Unknown", "Unknown"]
    frame = pd.DataFrame(dict(before=labels, after=labels,
                              decision=["kept", "conflict", "consensus"] + ["review"] * 5))
    audit = pd.DataFrame(dict(decision=["cluster_only"] * 3 + ["supported"] + ["conflict"] * 4))
    best = pd.Series([T] * 4 + [mono] * 4)
    second = pd.Series([NK] * 4 + [mac, mac, T, mac])
    local = pd.DataFrame(dict(local_label=[NK] * 4 + [mac] * 3 + [NK]))
    result = nr.reconcile(frame, audit, best, second, local)
    assert result.after.tolist() == [NK, T, T, T, mono, mac, "Unknown", "Unknown"]
    with pytest.raises(ValueError):
        nr.reconcile(frame, audit, best, second, local.iloc[::-1])
