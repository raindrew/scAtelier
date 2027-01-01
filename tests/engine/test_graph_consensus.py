"""Adversarial evidence and abstention checks without a remote model."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules.s10_annotation import S10Annotation
from scatelier.engine.progress import AnalysisCancelled, ProgressTracker
from scatelier.engine.research_evidence import step_line
from scatelier.engine.shared import cell_first, graph_consensus as cg
from scatelier.engine.shared.lineage_qc import B_ANCHORS
from scatelier.engine.shared.lineage_review import RULES
from scatelier.engine.shared.markers import multi_tissue_markers
from scatelier.engine.shared.reference_labels import missing_models

T, NK, U, MONO, MAC = "T Cells", "NK Cells", "Unknown", "Monocytes", "Macrophages"


def inputs(genes="CD3D CD3G TRAC", label=NK, votes=(T, T, T), reason="cluster_only"):
    symbols = sorted({g for panels in RULES.values() for panel in panels for g in panel}
                     | {g for table in (cell_first.PANELS, B_ANCHORS, multi_tissue_markers) for panel in table.values() for g in panel})
    x = sparse.csr_matrix([[int(g in genes.split()) for g in symbols]])
    data = ad.AnnData(x, var=pd.DataFrame(index=symbols))
    obs = data.obs
    obs["doublet_status"] = "tested"
    for key in ("predicted_doublet", "doublet_watch", "doublet_candidate", "doublet_recovered", "qc_rna_review"):
        obs[key] = False
    index = data.obs_names
    frame = pd.DataFrame({f"seed_{i}": [votes[0]] for i in range(5)}, index=index)
    frame["decision"] = "review"
    frame["after"] = label
    frame["local_label"] = ""
    audit = pd.DataFrame({"decision": reason}, index=index)
    graphs = pd.DataFrame([votes], index=index, columns=[f"graph_k{k}" for k, _ in cg.GRAPHS])
    return data, frame, audit, pd.Series(T, index=index), pd.Series(NK, index=index), graphs


def model(label="Tem/Trm cytotoxic T cells", score=.9, gap=.5):
    return pd.DataFrame(dict(label=label, prediction=label, confidence=score, score_gap=gap, max_score=score), index=["0"])


def test_independent_graph_support_and_rna_vetoes():
    args = inputs()
    data, frame, *_ = args
    data.obs["reference_label"] = data.obs["cell_type"] = "Epithelial Cells"
    row = cg.reconcile(*args).iloc[0]
    assert (row.before_graph, row.after, row.decision, row.graph_votes, row.graph_confidence) == (
        NK, T, "cross_graph", 3, "high")
    assert frame.after.iloc[0] == NK
    for kw in (dict(votes=(T, NK, T)), dict(genes="CD3D"), dict(genes="CD3D CD3G TRAC CD1C"),
               dict(genes="CD3D CD3G TRAC KLRD1"), dict(reason="supported"), dict(reason="isolated"),
               dict(label="Dendritic Cells"), dict(label="B Cells")):
        row = cg.reconcile(*inputs(**kw)).iloc[0]
        assert row.after == row.before_graph
    for decision in ("consensus", "neighborhood", "conflict"):
        frame["decision"] = decision
        assert cg.reconcile(*args).after.iloc[0] == NK


@pytest.mark.parametrize("genes,original,expected", [
    ("PTPRC CD3D CD3G TRAC KLRD1 NKG7", NK, T),
    ("PTPRC NCR1 GNLY KLRD1 NKG7", T, NK),
    ("PTPRC TYROBP SPI1 FCN1 VCAN S100A9 CD14", MAC, MONO),
])
def test_cell_proposal_is_independent_of_majority_and_metadata(genes, original, expected):
    args = inputs(genes, original, (original,) * 3)
    data, frame, _, _, _, graphs = args
    data.obs["reference_label"] = data.obs["cell_type"] = "B Cells"
    data.obs["leiden"] = "0"
    first = cg.reconcile(*args).iloc[0]
    assert (first.before_cell, first.after, first.cell_proposal) == (original, expected, expected)
    assert (first.decision, first.graph_votes, first.graph_confidence) == ("cell_first", 0, "low")
    data.obs["leiden"] = "987"
    data.obs["reference_label"] = expected
    graphs.iloc[0, 0] = "B Cells"
    rejected = cg.reconcile(*args).iloc[0]
    assert rejected.cell_proposal == expected and rejected.after == original
    graphs.iloc[0, 0] = original
    for decision in ("consensus", "neighborhood", "conflict"):
        frame["decision"] = decision
        assert cg.reconcile(*args).after.iloc[0] == original


def test_cell_proposals_keep_disagreement_visible_and_respect_reference():
    genes = "PTPRC CD3D CD3G TRAC"
    args = inputs(genes, NK, (NK,) * 3, reason="conflict")
    assert cg.reconcile(*args, reference=model()).after.iloc[0] == T
    for evidence in (model("CD16+ NK cells"), model(score=.5), model("NKT cells")):
        assert cg.reconcile(*args, reference=evidence).after.iloc[0] == NK
    for extra in ("TYROBP", "CD19", "CD1C", "EPCAM KRT8", "VCAN"):
        row = cg.reconcile(*inputs(genes+" "+extra, NK, (NK,) * 3)).iloc[0]
        assert not row.cell_proposal and row.after == NK
    for field in ("predicted_doublet", "doublet_watch", "doublet_recovered", "doublet_candidate", "qc_rna_review"):
        args[0].obs[field] = True
        assert not cg.reconcile(*args).cell_proposal.iloc[0]
        args[0].obs[field] = False
    data = args[0][:, ~args[0].var_names.isin(cg.T_CHECK["innate"])].copy()
    assert not cg.reconcile(data, *args[1:]).cell_proposal.iloc[0]


def test_unknown_needs_positive_corroboration_but_proposal_does_not():
    args = inputs("PTPRC CD3D CD3G TRAC", U, (T, U, U), reason="unchanged")
    args[3].iloc[0] = args[4].iloc[0] = ""
    before = cg.reconcile(*args).iloc[0]
    assert before.cell_proposal == T and before.after == U
    args[-1].iloc[0, 1] = T
    after = cg.reconcile(*args).iloc[0]
    assert after.decision == "cell_first" and after.after == T


@pytest.mark.parametrize("field", ["doublet_watch", "doublet_candidate", "predicted_doublet",
                                   "qc_rna_review", "doublet_recovered", "doublet_status"])
def test_risk_or_missing_test_never_changes_a_label(field):
    args = inputs()
    for value in (True, pd.NA):
        args[0].obs[field] = value
        assert cg.reconcile(*args, reference=model()).after.iloc[0] == NK
    del args[0].obs[field]
    assert cg.reconcile(*args).after.iloc[0] == NK


def test_reference_can_break_a_split_or_veto_but_not_vote_alone():
    args = inputs(votes=(T, NK, T))
    assert cg.reconcile(*args).after.iloc[0] == NK
    assert cg.reconcile(*args, reference=model()).decision.iloc[0] == "reference_graph"
    for evidence in (model("ILC"), model("NKT cells"), model("Mono-mac"), model(score=.74),
                     model(gap=.249), model(gap=np.nan), model(gap=.99), model(score=np.inf)):
        assert cg.reconcile(*inputs(), reference=evidence).after.iloc[0] == NK
    result = cg.reconcile(*inputs(), reference=model("Classical monocytes")).iloc[0]
    assert result.after == NK and result.reference_conflict and result.graph_confidence == "low"
    assert cg.reconcile(*inputs(votes=(T, T, "B Cells")), reference=model()).after.iloc[0] == NK
    dual = dict(genes="CD3D CD3G TRAC KLRD1 KLRK1 NKG7", reason="conflict")
    assert cg.reconcile(*inputs(**dual)).after.iloc[0] == NK
    assert cg.reconcile(*inputs(**dual), reference=model()).after.iloc[0] == T
    for kw in (dict(votes=(T, T, NK)), dict(genes=dual["genes"] + " NCR1"),
               dict(genes="CD3D CD3G KLRD1 KLRK1 NKG7")):
        assert cg.reconcile(*inputs(**{**dual, **kw}), reference=model()).after.iloc[0] == NK


def test_unknown_requires_local_support_or_a_measured_pair():
    args = inputs(label=U, reason="conflict")
    assert cg.reconcile(*args).after.iloc[0] == T
    args[3].iloc[0] = ""
    assert cg.reconcile(*args).after.iloc[0] == U
    args[1]["local_label"] = T
    assert cg.reconcile(*args).after.iloc[0] == T
    args[1]["seed_2"] = NK
    assert cg.reconcile(*args).after.iloc[0] == U
    # A DC or even one competing myeloid anchor vetoes a proposed correction.
    for extra in ("", " CD1C", " C1QA"):
        args = inputs(genes="FCN1 VCAN S100A8 S100A9"+extra, label=MAC, votes=(MONO,)*3)
        assert cg.reconcile(*args).after.iloc[0] == (MAC if extra else MONO)


def test_misaligned_or_missing_evidence_is_not_a_vote():
    with pytest.raises(ValueError):
        cg.reconcile(*inputs(), reference=model().set_axis(["unrelated"]))
    for bad in (inputs()[-1].iloc[:, :2], inputs()[-1].replace(T, ""), inputs()[-1].set_axis(["other"])):
        with pytest.raises(ValueError):
            cg.reconcile(*inputs()[:-1], bad)
    data = inputs()[0]
    data.obsm["X_pca"] = np.ones((1, 2))
    with pytest.raises(AnalysisCancelled):
        cg.rebuild(data, {}, dict(representation="X_pca", n_pcs=2), ProgressTracker("test", cancelled=lambda: True))


def test_reference_opt_in_checks_species_and_missing_weights(tmp_path, monkeypatch):
    monkeypatch.setenv("CELLTYPIST_FOLDER", str(tmp_path))
    params = dict(method="score_cluster", graph_reference=True)
    assert missing_models(params) == ["Immune_All_Low.pkl"]
    assert missing_models({"method": "score_cluster"}) == []
    data = inputs()[0]
    data.obs["leiden"] = "0"
    for species in ("mouse", "unknown"):
        data.obs["species"] = species
        assert not S10Annotation().run(data, params, str(tmp_path)).success
    assert not S10Annotation().run(data, dict(graph_reference="true"), str(tmp_path)).success


def test_reference_failure_preserves_previous_labels_and_metadata(tmp_path, monkeypatch):
    a, b = inputs()[0], inputs("MS4A1 CD79A CD22")[0]
    data = ad.AnnData(sparse.vstack([a.X, b.X] * 250, format="csr"), var=a.var.copy())
    data.obs["species"] = "human"
    data.obs["leiden"] = ["0", "1"] * 250
    data.obs["cell_type"] = "Reviewed"
    data.uns["leiden"] = {"scatelier_basis": {}}
    data.uns["scatelier_annotation"] = {"method": "apply"}
    called = []

    def unavailable(*args, **kwargs):
        called.append(kwargs["expected_sha256"])
        raise Exception("Model unavailable")

    monkeypatch.setattr("scatelier.engine.shared.partition_review.partition_review",
                        lambda *args: pd.DataFrame({"before_local": data.obs.cell_type}))
    monkeypatch.setattr(cg, "rebuild", lambda *args: None)
    monkeypatch.setattr("scatelier.engine.shared.reference_labels.predict", unavailable)
    result = S10Annotation().run(data, dict(method="score_cluster", graph_reference=True), str(tmp_path))
    assert not result.success and called == [cg.REFERENCE_SHA256]
    assert data.uns["scatelier_annotation"] == {"method": "apply"}
    assert data.obs.cell_type.eq("Reviewed").all()


def test_methods_and_assistant_reject_miscounted_graph_evidence():
    step = "s10_annotation"
    info = dict(method="score_cluster", composition={U: 1, T: 4}, unassigned_cells=1,
                partition_version="partition-review-v1", partition_changes=2, partition_conflicts=1,
                partition_disputed=0, neighborhood_version="neighborhood-v1", neighborhood_changes=1,
                graph_version=cg.VERSION, graph_changes=1, graph_reference=True, graph_reference_conflicts=1,
                graph_reference_sha256=cg.REFERENCE_SHA256, graph_high=2, graph_low=2)
    assert "CellTypist" in step_line(step, info)
    current = dict(info, cell_version=cell_first.VERSION, cell_changes=1, cell_proposals=4,
                   partition_changes=3, partition_disputed=0)
    assert "1" in step_line(step, current)
    for bad in (dict(cell_changes=2), dict(cell_changes=0, cell_proposals=6),
                dict(cell_version="other"), dict(cell_proposals=0)):
        with pytest.raises(ValueError):
            step_line(step, {**current, **bad})
    snap = dict(step_results={step: dict(status="warning", artifacts=info)}, completed_steps=[step])
    for lang in ("zh", "en"):
        text = render_methods(snap, {}, lang=lang)
        assert "13/151" in text and "Immune_All_Low" in text and cg.REFERENCE_SHA256 in text
    for bad in (dict(graph_low=0), dict(graph_changes=2), dict(graph_high=4), dict(graph_reference=False),
                dict(graph_reference_conflicts=2), dict(graph_reference_sha256="x")):
        with pytest.raises(ValueError):
            step_line(step, {**info, **bad})
