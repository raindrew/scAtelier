"""Donor holdout, incomplete metadata and read-only sample-level interpretation."""

from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.methods import render_methods
from scatelier.engine.research_evidence import project_lines
from scatelier.engine.shared import annotation_advice as advice, annotation_reliability as review
from scatelier.engine.shared import i18n, immune_transfer, myeloid_state as axis, sample_reliability as audit
from scatelier.engine.shared.label_agreement import annotation_audit
from scatelier.engine.shared.project_insights import project_insights

STEP = "s10_annotation"


def profiles():
    n = 120
    labels = np.tile(review.ENDPOINTS, n // 2)
    called = labels.copy()
    called[::3] = labels[1::3]
    return pd.DataFrame(dict(
        sample=np.repeat([f"private{i}" for i in range(8)], 15),
        donor=np.repeat([f"subject{i}" for i in range(4)], 30),
        cell_type=called, protein_class=labels, reference=labels, match=labels == called,
        structural_signal=False, label_check="", gate_contrast=.01,
        label_support=.80, pooled_support=.96, celltypist_confidence=.99,
    ), index=[f"cell{i}" for i in range(n)])


def example():
    obs = profiles()
    stats, _ = audit.audit(obs, compare=True)
    return dict(method="immune_transfer", transfer_version="immune-transfer-v1",
                transfer_changed=0, transfer_rejected=0,
                axis_version=axis.VERSION, axis_sha256=axis.SHA256, axis_temperature=1.,
                reliability={**review.summarize(obs), "sample_review": stats,
                             "comparison": review.compare_support(obs)},
                label_comparison=annotation_audit(obs, "leiden", "immune_transfer"),
                axis_scored=len(obs), axis_conflict=0, axis_insufficient=0, axis_revised=0,
                axis_disagreed=0, axis_uncertain=0, unassigned_cells=0, n_cell_types=2,
                composition=obs.cell_type.value_counts().to_dict())


def test_excludes_all_libraries_of_held_donor_and_preserves_predictions():
    obs = profiles()
    before = obs.copy()
    stats, table = audit.audit(obs, compare=True)
    pd.testing.assert_frame_equal(obs, before)
    assert stats["samples"] == 8 and stats["compared"] == 0
    trial = stats["holdout"]
    assert trial["donors"] == trial["switched"] == trial["improved"] == 4
    assert trial["cells"] == table.tested.sum() == 120
    assert trial["candidate"] < trial["original"]
    _, candidate = audit.held_out(obs)
    np.testing.assert_allclose(candidate, .8 + (2 / 3 - .8) / 2)
    test = obs.donor.eq("subject0")
    obs.loc[test, "match"] = ~obs.loc[test, "match"]
    obs.loc[test, "reference"] = obs.loc[test, "reference"].map(dict(zip(review.ENDPOINTS, review.ENDPOINTS[::-1])))
    _, other = audit.held_out(obs.sample(frac=1, random_state=0))
    pd.testing.assert_series_equal(candidate[test], other.reindex(candidate[test].index))


def test_refuse_unjustified_transfer_and_keep_partial_samples():
    obs = profiles()
    for frame in (obs.drop(columns="donor"), obs.assign(donor=None),
                  obs.assign(patient="conflict"), obs.assign(donor="single"),
                  obs.assign(protein_class="Monocytes"), obs.iloc[:-11]):
        assert "holdout" not in audit.audit(frame, compare=True)[0]
    obs.loc["cell0", "sample"] = "Unknown"
    obs.loc["cell1", "donor"] = "NA"
    stats, table = audit.audit(obs, compare=True)
    assert stats["ungrouped"] == 1 and table.cells.sum() == 119
    assert "holdout" not in stats
    stats, table = audit.audit(obs.assign(sample="=test"), compare=False)
    assert table.index[0] == "'=test"
    assert "agreement" not in table and stats["outside"] == 0
    assert audit.audit(obs.drop(columns="sample"), compare=True)[1] is None


@pytest.mark.parametrize("label", review.ENDPOINTS)
def test_one_sided_reference_coverage_is_not_accuracy(label):
    obs = profiles().assign(protein_class=label)
    stats, table = audit.audit(obs, compare=True)
    assert table[label.lower()].sum() == stats[label.lower()] == len(obs)
    assert "holdout" not in stats
    data = example()
    data["label_comparison"] = annotation_audit(obs, "leiden", "immune_transfer")
    info = data["reliability"]
    info.update(sample_review=stats, comparison=review.compare_support(obs))
    assert advice.verify(data)
    assert "仅覆盖一类" in advice.sample_note(info, lambda en, zh: zh)
    assert "One class is missing" in advice.sample_note(info, lambda en, zh: en)
    stats[label.lower()] -= 1
    assert not advice.verify(data)


def test_mixed_evidence_uses_complete_panels_not_a_single_marker():
    x = pd.DataFrame(0., columns=immune_transfer.GENES, index=list("abcd"))
    x.loc["a", "KRT18"] = 10
    x.loc[["b", "c"], ["KRT18", "KRT8"]] = 3.
    x.loc["c", ["TYROBP", "PTPRC"]] = 4.
    x.loc["d", ["CDH5", "VWF"]] = 3.
    assert review.structural_signal(x, review.describe(set())).tolist() == [False, True, False, True]
    assert not review.structural_signal(x, review.describe({"PTPRC"})).any()
    assert review.structural_signal(x, review.describe({"KRT7"})).tolist() == [False, False, False, True]


def test_exact_match_and_within_family_audit_have_separate_denominators():
    obs = profiles().assign(sample="pooled")
    obs.loc[obs.index[:20], "structural_signal"] = True
    obs.loc[obs.index[:4], "protein_class"] = "external_class"
    obs.loc["cell4", "protein_class"] = ""
    stats, table = audit.audit(obs, compare=True)
    assert stats["outside"] == 4 and stats["gaps"] == stats["mixed"] == 1
    assert table.comparable.iloc[0] == 119 and table.tested.iloc[0] == 115
    assert stats["holdout"]["cells"] == 115
    assert "external_class" not in str(stats)


@pytest.mark.parametrize("field,bad", [
    ("trained", True), ("donors", 100), ("candidate", np.nan),
    ("cells", 121), ("switched", 5), ("worse", 2), ("original", -1),
])
def test_reject_inconsistent_saved_donor_evidence(field, bad):
    data = example()
    assert advice.verify(data)
    data["reliability"]["sample_review"]["holdout"][field] = bad
    assert not advice.verify(data)
    ctx = AnalysisContext()
    ctx.mark_complete(STEP, {"artifacts": data})
    assert project_lines(ctx)[STEP] == ""


@pytest.mark.parametrize("lang,question", [("zh", "我的髓系注释跨供体校准怎么样？"),
                                           ("en", "How reliable are my labels in donor holdout?")])
def test_assistant_and_methods_use_aggregate_evidence_only(monkeypatch, lang, question):
    monkeypatch.setattr(i18n, "_current_language", lang)
    data = example()
    ctx = AnalysisContext()
    ctx.mark_complete(STEP, {"artifacts": deepcopy(data)})
    bot = LLMBridge()
    bot.load_context(ctx)
    answer = bot.respond(question).reply
    trial = data["reliability"]["sample_review"]["holdout"]
    for text in [answer, project_insights(ctx)[0].finding, render_methods(ctx.to_dict(), {}, lang=lang)]:
        assert "Brier" in text and f"{trial['candidate']:.4f}" in text
        assert "private0" not in text and "subject0" not in text
