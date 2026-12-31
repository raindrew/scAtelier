"""Guard against optimistic decisions when either metadata or marker evidence is incomplete."""

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.agent import run_agent_skill
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.shared import i18n
from scatelier.engine.shared.decision_review import design_review, plan_warnings
from scatelier.engine.shared.lineage_review import CHECKS, RULES, review_lineages
from scatelier.engine.shared.qc import recommend_qc


@pytest.fixture(autouse=True)
def english(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")


def study():
    return pd.DataFrame({"donor": ["private-a", "private-b"] * 4, "condition": ["a", "b"] * 2 + ["b", "a"] * 2,
                         "sample": ["first", "second"] * 2 + ["second", "first"] * 2},
                        index=list("abcdefgh"))


def test_aggregate_design_distinguishes_donor_and_capture():
    data = anndata.AnnData(obs=study())
    summary, issues = design_review(data.obs)
    assert "Shared donors: 2" in summary
    assert "private" not in summary
    assert "paired" in issues[-1] and "Confirm" in issues[1]
    assert design_review(data.obs.assign(group="imported"))[0] == summary
    assert plan_warnings(data, "s07_batch", {}) == issues[:1]
    assert not plan_warnings(data, "s07_batch", {"batch_enabled": False})
    params = dict(paired_design=True, group_col="condition", replicate_col="donor")
    assert not plan_warnings(data, "s13_deg", params)
    data.obs.loc["a", "donor"] = "private-c"
    assert "incomplete" in plan_warnings(data, "s13_deg", params)[0]
    data.obs["donor"] = data.obs.condition
    assert any("two complete pairs" in s for s in plan_warnings(data, "s13_deg", params))


def test_ambiguous_missing_or_artificial_units_are_not_inferred():
    obs = study()
    for col in ["sample", "donor_id", "library"]:
        assert not design_review(obs, {"replicate_col": col})[0]
    assert not design_review(obs.assign(patient="other"))[0]
    assert not design_review(obs.assign(group=["first"] * 4 + ["second"] * 4))[0]
    assert not design_review(obs.assign(group="other"), {"group_col": "group"})[0]
    assert not design_review(obs, {"group_1": "a", "group_2": "absent"})[0]
    assert not design_review(obs.assign(donor=obs.index))[0]
    obs.loc["a", "donor"] = " Unknown "
    assert not design_review(obs)[0]
    assert any("exploratory" in s for s in design_review(obs, {"test_method": "wilcoxon"})[1])


def test_local_review_resets_and_rejects_stale_outcomes(monkeypatch):
    bridge = LLMBridge()
    context = AnalysisContext(adata=anndata.AnnData(obs=study()))
    for key, info in {
        "s02_qc": dict(n_cells_before=12, n_flagged=4, qc_rna_review=2, qc_mt_available=False,
                       qc_adaptive_only=1, qc_reason_counts={"total_counts": 4}),
        "s03_doublets": dict(untested_cells=4, qc_excluded=4),
        "s04_filter": dict(n_after=8, filter_doublets=True),
        "s10_annotation": dict(unassigned_cells=7, lineage_conflict=1, stable_version="stable-mt-v1",
                               stable_suggested=3, stable_tagged=1, stable_conflicts=2),
    }.items():
        context.step_results[key] = {"status": "warning", "artifacts": info}
        context.completed_steps.add(key)
    bridge.load_context(context)
    assert "private-a" not in bridge.ctx.to_summary()
    response = bridge.local_response("review my results")
    answer = run_agent_skill(response.action, bridge.ctx)
    assert "7 unassigned" in answer and "2 high-RNA" in answer
    assert "No cells were restored" in answer and "2 have doublet tags" in answer
    assert "counts 4" in answer and "independent labels" in answer
    assert "incomplete or disabled" not in answer and "MT% unavailable" in answer
    context.plugin_data["analysis_attempts"] = {"s10_annotation": {"status": "failed"}}
    monkeypatch.setattr(i18n, "_current_language", "zh")
    bridge.load_context(context)
    result = run_agent_skill(bridge.local_response("实验设计和结果可靠吗？").action, bridge.ctx)
    assert "未分配" not in result and "失败" in result and "供体" in result
    bridge.load_context(AnalysisContext())
    assert not bridge.ctx.review_notes
    assert "加载" in run_agent_skill(bridge.local_response("/review").action, bridge.ctx)


def test_high_rna_is_reviewable_but_not_exempt_from_hard_exclusions():
    obs = pd.DataFrame({"sample": "s", "total_counts": np.r_[np.arange(1200, 1228), 90000, 90000],
                        "n_genes_by_counts": 400, "pct_counts_mt": [1] * 29 + [50]},
                       index=[f"cell{i}" for i in range(30)])
    data = anndata.AnnData(obs=obs)
    recommend_qc(data, {})
    assert data.obs.qc_rna_review.sum() == 1 and data.obs.qc_pass.sum() == 29
    for settings in [{"max_ncount": 60000}, {"qc_method": "manual"}, {"qc_method": "strict_adaptive"},
                     {"_sample_qc_params": {"s": {"max_ncount": 50000}}}]:
        recommend_qc(data, settings)
        assert not data.obs.qc_rna_review.any() and data.obs.qc_pass.sum() == 28
    data.obs["total_counts"] = 90000
    recommend_qc(data, {"min_ncount": 60000})
    assert data.obs.qc_pass.sum() == 29


def panels(labels, expressed):
    names = sorted({g for pair in RULES.values() for group in pair for g in group}
                   | {g for group in CHECKS.values() for g in group})
    x = sparse.csr_matrix([[int(key in row.split()) for key in names] for row in expressed])
    a = anndata.AnnData(x, var=pd.DataFrame(index=names))
    return a, pd.Series(labels, index=a.obs_names)


def test_review_requires_opposing_panel_and_respects_alignment():
    d, initial = panels(["NK Cells"] * 3, ["CD3D CD3E NKG7", "CD3D NKG7 CD2", "KLRD1 KLRF1 NKG7"])
    clusters = pd.Series("0", index=d.obs_names)
    audit = review_lineages(d, clusters, initial)
    assert audit.final.tolist() == ["T Cells", "NK Cells", "NK Cells"]
    assert audit.decision.tolist() == ["revised", "cluster_only", "supported"]
    assert review_lineages(d[:, ["CD3D", "CD3E"]], clusters, initial).decision.eq("limited_panel").all()
    with pytest.raises(ValueError, match="aligned"):
        review_lineages(d, clusters, initial[::-1])


def test_conflict_retains_original_and_cannot_erase_dc_on_a_single_anchor():
    mac = "C1QA C1QB C1QC MRC1 CD163"
    d, calls = panels(["Monocytes", "Monocytes", "Dendritic Cells", "B Cells"],
                      ["CD1C CLEC10A", "CD1C CLEC10A " + mac, "CD1C " + mac, mac])
    audit = review_lineages(d, pd.Series("1", index=d.obs_names), calls)
    assert audit.decision.tolist() == ["revised", "conflict", "conflict", "unchanged"]
    assert audit.final.tolist() == ["Dendritic Cells", "Monocytes", "Dendritic Cells", "B Cells"]


def test_dual_t_and_nk_signatures_are_not_a_license_to_switch():
    markers = "CD3D CD3E KLRD1 KLRF1 GNLY"
    d, initial = panels(["NK Cells", "T Cells"], [markers, markers])
    audit = review_lineages(d, pd.Series("0", index=d.obs_names), initial)
    assert audit.final.tolist() == initial.tolist() and audit.decision.eq("conflict").all()


def test_cross_lineage_requires_cell_and_cluster_support():
    strong = "PTPRC LCP1 FCER1G TYROBP AIF1 C1QA C1QB C1QC MRC1 CD163"
    d, calls = panels(["Alveolar Type 2"] * 6, [strong] * 3 + [strong + " EPCAM KRT8", strong, ""])
    audit = review_lineages(d, pd.Series(list("000011"), index=d.obs_names), calls)
    assert audit.final.tolist() == ["Macrophages"] * 3 + ["Alveolar Type 2"] * 3
    assert audit.decision.tolist()[3:5] == ["conflict", "conflict"]
