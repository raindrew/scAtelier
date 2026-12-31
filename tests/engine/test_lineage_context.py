"""Guard the boundary between independent validation and RNA-only decisions."""

import runpy
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.research_evidence import mt_limits
from scatelier.engine.shared.lineage_review import CONTEXT, RULES, review_lineages
from scatelier.engine.shared.qc import recommend_qc, retention_audit

audit = runpy.run_path(str(Path(__file__).parents[2] / "scripts/check_lineage_context.py"))


def test_receptor_audit_uses_ids_not_order_and_rejects_dual_evidence(tmp_path):
    paths = [tmp_path / name for name in ("t.csv", "b.csv")]
    for path, pairs in zip(paths, [
        [("a", "TRA"), ("a", "TRB"), ("b", "TRA"), ("b", "TRB"), ("d", "TRA"), ("x", "TRB")],
        [("c", "IGH"), ("c", "IGL"), ("b", "IGK"), ("d", "TRB")],
    ], strict=True):
        frame = pd.DataFrame(pairs, columns=["barcode", "chain"])
        frame["productive"] = ~frame.barcode.eq("d")
        frame.assign(is_cell=True, high_confidence=True, full_length=True).to_csv(path, index=False)
    ids = pd.Index(["c", "a", "b", "d", "absent"])
    ref, outside = audit["receptors"](paths, ids)
    assert ref.tolist() == ["B", "T", "", "", ""] and outside == 1
    qc = pd.DataFrame({"qc_pass": ["False"] + ["True"] * 4}, index=ids)
    calls = pd.DataFrame({"final": ["Unknown", "T Cells"]}, index=["b", "a"])
    kept = pd.Series(ids.isin(calls.index), index=ids).astype(str)
    stats = audit["evaluate"](ref, qc, calls, kept).set_index("label")
    assert stats.loc["B", "inputs"] == stats.loc["T", "matches"] == 1
    assert stats.loc["B", "retained"] == 0
    with pytest.raises(ValueError, match="contain all calls"):
        audit["evaluate"](ref, qc, calls.rename(index={"b": "outside"}), kept)
    with pytest.raises(ValueError, match="retained cells"):
        audit["evaluate"](ref, qc, calls.iloc[:1], kept)


def test_protein_audit_does_not_impute_missing_hash_or_score_ambiguous_cells():
    targets = "CD3 CD5 CD8 CD56 CD335 CD94 CD14 CD64 CD206 CD163 CD169".split()
    frame = pd.DataFrame(0, index=list("abcdefghi"), columns=targets + [str(i) for i in range(181)])
    frame.loc[list("abcd"), ["CD3", "CD5", "CD8"]] = 80
    frame.loc[["c", "e"], ["CD14", "CD64"]] = 80
    frame.loc["f", ["CD56", "CD335"]] = 80
    frame.loc["g", ["CD206", "CD163"]] = 80
    hashes = pd.Series("Singlet", index=list("ihgfecba"))
    hashes["b"] = "Doublet"
    labels = audit["protein"](frame, hashes, 1.)
    assert labels.tolist() == ["CD8", "", "", "", "mono", "NK", "mac", "", ""]


def review(rows, labels, *, omit=(), choices=None, clusters=None):
    features = {g for pair in RULES.values() for genes in pair for g in genes}
    features.update(g for genes in CONTEXT.values() for g in genes)
    names = sorted(features.difference(omit))
    values = [[int(g in line.split()) for g in names] for line in rows]
    a = ad.AnnData(sparse.csr_matrix(values, dtype=float))
    a.var["gene_symbol"] = [g.lower() for g in names]
    a.obs["reference_label"] = "NK Cells"
    initial = pd.Series(labels, index=a.obs_names)
    group = pd.Series(clusters or "0", index=a.obs_names)
    result = review_lineages(a, group, initial, cluster_labels=choices)
    assert result.index.equals(a.obs_names)
    return result


def test_cytotoxicity_is_not_a_lineage_and_context_is_cluster_local():
    pair = "CD3D CD8B GNLY NKG7"
    strong = "CD3D CD3G CD8B TRAT1 KLRD1 KLRK1 GNLY FCGR3A NKG7"
    rows = [pair] * 5 + [strong, strong + " FCER1G TYROBP", "CD8B NKG7 GNLY", pair]
    result = review(rows, "NK Cells", clusters=["0"] * 8 + ["1"])
    assert result.final.tolist() == ["T Cells"] * 6 + ["NK Cells"] * 3
    assert result["T support hits"].iloc[0] == 1
    assert result.decision.iloc[6] == "conflict"
    assert review([pair] * 4, "NK Cells").final.eq("NK Cells").all()
    assert review([pair] * 5 + [""] * 46, "NK Cells").final.eq("NK Cells").all()
    limited = review([pair] * 6, "NK Cells", omit=CONTEXT["Innate"])
    assert limited.final.eq("NK Cells").all()


def test_myeloid_recruitment_and_conflicts_protect_original_label():
    resident = "C1QA TREM2 MERTK MSR1 APOE"
    rows = [resident, resident + " CD1C", resident + " FCN1 VCAN",
            resident + " S100A8 S100A9 VCAN", "C1QA C1QB C1QC MSR1 APOE VCAN FCN1",
            resident + " CD1C", "C1QA C1QB C1QC"]
    result = review(rows, ["Monocytes"] * 5 + ["Dendritic Cells", "Monocytes"])
    assert result.final.tolist() == ["Macrophages"] + ["Monocytes"] * 4 + ["Dendritic Cells", "Monocytes"]
    assert result.decision.iloc[3:5].eq("conflict").all()
    existing = resident + " C1QB C1QC S100A8 S100A9 VCAN"
    assert review([existing], "Monocytes").final.iloc[0] == "Macrophages"
    assert review([existing + " CD14 CCR2"], "Monocytes").decision.iloc[0] == "conflict"
    assert review([resident], "Monocytes", omit=CONTEXT["Recruitment"]).final.iloc[0] == "Monocytes"


def test_unassigned_close_scores_only_trigger_review_and_missing_scores_are_safe():
    choices = pd.DataFrame(dict(cluster=["0", "1"], best_label="Monocytes", second_label="Macrophages",
                                best_score=[1.0, None], second_score=[.95, None]))
    rows = ["C1QA TREM2 MERTK MSR1 APOE"] * 2
    result = review(rows, "Unknown", choices=choices, clusters=["0", "1"])
    assert result.final.eq("Unknown").all()
    assert result.decision.tolist() == ["conflict", "unchanged"]
    assert result["Resident hits"].iloc[0] == 2
    choices[["best_score", "second_score"]] = None
    assert review(rows, "Unknown", choices=choices).decision.eq("unchanged").all()


def skewed():
    a = ad.AnnData(np.ones((600, 1)))
    a.obs["sample"] = "A"
    a.obs["total_counts"] = 1200
    a.obs["n_genes_by_counts"] = 750
    a.obs["pct_counts_mt"] = [1] * 170 + [2] * 200 + [4] * 210 + [11] * 20
    a.obs["pct_counts_hb"] = 0
    return a


def test_mt_candidates_are_a_preview_and_do_not_learn_from_labels():
    a = skewed()
    a.obs["reference_label"] = ["T"] * 580 + ["Mono"] * 20
    a.obs.loc["580", "pct_counts_hb"] = 21
    a.obs.loc["581", "n_genes_by_counts"] = 719
    a.obs.loc["582", "total_counts"] = 800
    a.obs.loc["583", "pct_counts_mt"] = 16
    a.obs.loc["584", "n_genes_by_counts"] = 720
    summary, _ = recommend_qc(a, {})
    before = a.obs.qc_pass.copy()
    eligible = a.obs.qc_mt_candidate.copy()
    assert summary.mt_candidates.item() == 16
    assert a.obs.loc[eligible, "qc_reason"].eq("pct_counts_mt").all()
    assert not a.obs.qc_mt_kept.any()
    by_type, _ = retention_audit(a.obs, "sample")
    assert by_type.set_index("reference").loc["Mono", "mt_candidates"] == 16
    del a.obs["reference_label"]
    recommend_qc(a, {"qc_method": "adaptive_mt"})
    assert a.obs.qc_mt_kept.equals(eligible)
    assert (a.obs.qc_pass & ~before).equals(eligible)
    assert a.obs.loc[eligible, "qc_reason"].eq("").all()
    assert not a.obs.loc[eligible, ["qc_adaptive_only", "qc_boundary_review", "qc_mt_limit"]].any().any()
    recommend_qc(a, {"qc_method": "manual"})
    assert not a.obs.qc_mt_candidate.any() and not a.obs.qc_mt_kept.any()


@pytest.mark.parametrize("limits", [{"max_mt_percent": 10}, {"max_ncount": 1100}])
def test_review_respects_per_library_caps_and_never_pools_small_libraries(limits):
    a = ad.concat([skewed(), skewed(), skewed()[-499:]], index_unique="-")
    a.obs["sample"] = ["A"] * 600 + ["B"] * 600 + ["C"] * 499
    table, _ = recommend_qc(a, {"qc_method": "adaptive_mt", "_sample_qc_params": {"A": limits}})
    assert table.mt_kept.tolist() == [0, 20, 0]
    assert table.mt_candidates.tolist() == [0, 20, 0]


def test_methods_and_assistant_distinguish_initial_limits_from_review():
    data = dict(n_cells_before=600, n_flagged=1, qc_mt_kept=19, qc_method="adaptive_mt",
                qc_ranges={"pct_counts_mt": {"upper": [9.41, 9.41]}})
    snap = {"step_results": {"s02_qc": {"status": "success", "artifacts": data}},
            "completed_steps": ["s02_qc"]}
    assert "mt_review_cap" in mt_limits(data)
    for lang, message in (("en", "Initial limits"), ("zh", "复核前")):
        text = render_methods(snap, {}, lang=lang)
        assert all(key in text for key in ("0.60", "750", message))
    data.update(qc_method="adaptive", qc_mt_kept=0, qc_mt_candidates=19)
    assert "mt_review_cap" not in mt_limits(data)
    assert "remained flagged" in render_methods(snap, {}, lang="en")
