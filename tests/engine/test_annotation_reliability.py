"""Local auditing of retained labels, never exposure of project identifiers."""

from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.research_evidence import project_lines
from scatelier.engine.shared import annotation_advice, annotation_reliability as review, i18n, myeloid_state as axis
from scatelier.engine.shared.project_insights import project_insights

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
STEP = "s10_annotation"


def example():
    return dict(method="immune_transfer", axis_version=axis.VERSION, axis_sha256=axis.SHA256,
                reliability=dict(version=review.VERSION, sha256=review.SHA256,
                                 assessed=12, paired=10, gate=1, shift=2, low=3, scope=0),
                axis_scored=14, axis_conflict=1, axis_insufficient=1, axis_revised=1,
                axis_disagreed=2, axis_uncertain=4, unassigned_cells=1, n_cell_types=4,
                composition={"Monocytes": 8, "Macrophages": 6, "MNP": 2, "private": 1, "Unknown": 1})


def test_consensus_counts_reconcile_before_advice():
    from scatelier.engine.shared import myeloid_consensus as model

    record = example()
    stats = dict(version=model.VERSION, sha256=model.SHA256, evaluated=2, Monocytes=1, Macrophages=0, recovered=0)
    record["reliability"]["consensus"] = stats
    assert annotation_advice.verify(record)
    text = annotation_advice.advice(record, lambda en, zh: zh)
    assert "跨组织复核改判" in text[0] and "原支持度" in text[2]
    for key, value in (("evaluated", 0), ("evaluated", 4), ("Monocytes", True),
                       ("Macrophages", 1), ("sha256", "wrong")):
        record["reliability"]["consensus"] = {**stats, key: value}
        assert not annotation_advice.verify(record)


def test_paired_reference_pool_only_for_unchanged_matches():
    _, contrast = review.reference()
    panel = pd.DataFrame(np.tile(contrast.clip(min=0), (4, 1)), columns=review.GENES)
    panel[["PTPRC", "LCP1", "CD53", "CD52", "TYROBP", "FCER1G", "SPI1", "AIF1", "LST1"]] = 1.
    panel.loc[3] = 0
    rows = pd.DataFrame(dict(axis_before=["Monocytes", "Macrophages", "MNP", "Monocytes"],
                             cell_type=["Monocytes", "Macrophages", "Macrophages", "Monocytes"],
                             axis_prediction=["Macrophages"] * 4, axis_votes=5, axis_position=.99))
    broad = pd.DataFrame(dict(label=["Monocytes"] * 4, confidence=1.))
    fine = pd.DataFrame(dict(prediction=["Macrophages"] * 4, confidence=.97))
    original = rows.copy()
    review.assess(panel, rows, broad, fine, review.describe(set()))
    pd.testing.assert_frame_equal(rows[original.columns], original)
    assert rows.label_check[0] == "gate" and rows.label_check[1] != "gate"
    assert rows.label_check[3] == "scope"
    assert rows.pooled_support.isna().tolist() == [False, True, True, True]
    assert rows.gate_contrast.isna().tolist() == [False, False, True, True]
    assert rows.label_support[0] < rows.pooled_support[0] < 1
    assert review.summarize(rows)["assessed"] == 2 and review.summarize(rows)["scope"] == 1
    review.assess(panel, rows, broad, fine, review.describe({"CD163"}))
    assert rows.gate_contrast.isna().all() and not rows.label_check.eq("gate").any()
    with pytest.raises(ValueError, match="Misaligned"):
        review.assess(panel, rows, broad.iloc[::-1], fine, review.describe(set()))
    broad.loc[0, "confidence"] = np.inf
    with pytest.raises(ValueError, match="Invalid"):
        review.assess(panel, rows, broad, fine, review.describe(set()))


def test_invalid_digest(monkeypatch):
    review.reference.cache_clear()
    monkeypatch.setattr(review, "SHA256", "f" * 64)
    with pytest.raises(ValueError, match="checksum"):
        review.describe(set())


def test_no_unpaired_or_duplicate_sorted_training_samples():
    fit = runpy.run_path(str(SCRIPTS / "fit_label_reliability.py"))["paired_contrast"]
    frame = pd.DataFrame(np.ones((18, 30)), columns=review.GENES)
    frame["pair"] = np.repeat(range(9), 2)
    frame["gate"] = ["positive", "negative"] * 9
    frame.loc[::2, "CD163"] = 3
    assert fit(frame)[review.GENES.index("CD163")] > 0
    for bad in (frame.iloc[:-1], frame.assign(pair=0), frame.assign(CD163=np.inf)):
        with pytest.raises(ValueError):
            fit(bad)


@pytest.mark.parametrize("lang,question,phrase", [
    ("en", "Which annotations need review?", "not accuracy"),
    ("zh", "哪些注释需要复核？", "不是准确率"),
    ("zh", "本次巨噬细胞标签可靠吗？", "不是准确率"),
])
def test_offline_advice_and_evidence(lang, question, phrase, monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", lang)
    ctx = AnalysisContext()
    ctx.mark_complete(STEP, {"artifacts": example()})
    assert "6/12" in project_insights(ctx)[0].finding
    bridge = LLMBridge()
    bridge.load_context(ctx)
    answer = bridge.respond(question).reply
    assert "6/12" in answer and phrase in answer and "private" not in answer
    assert all(gene in answer for gene in ("CD163", "CCR2", "FCN1", "CD1C"))


@pytest.mark.parametrize("field,value", [("gate", True), ("paired", 0), ("shift", 11),
                                         ("low", -1), ("sha256", "private"), ("assessed", 14)])
def test_invalid_reliability_never_reported(field, value):
    data = example()
    data["reliability"][field] = value
    assert not annotation_advice.verify(data)
    ctx = AnalysisContext()
    ctx.mark_complete(STEP, {"artifacts": data, "metrics": {"reliability": example()["reliability"]}})
    assert project_lines(ctx)[STEP] == ""
    assert "6/12" not in project_insights(ctx)[0].finding
    assert annotation_advice.advice({}, lambda a, b: a) is None


def test_compare_aligns_string_ids_and_checks_denominators(tmp_path):
    compare = runpy.run_path(str(SCRIPTS / "check_label_reliability.py"))["compare"]
    ref, exported = tmp_path / "targets.csv", tmp_path / "export.csv"
    exported.write_text("cell_id,cell_type,axis_before,celltypist_label,label_check,celltypist_confidence,"
                        "label_support,pooled_support\n01,Monocytes,Monocytes,Monocytes,shift,.8,.2,.5\n"
                        "1,Macrophages,Macrophages,DC,,.9,.9,\n2,T,T,T,,1,,\n")
    ref.write_text("cell_id,target\n1,Macrophages\n2,unlabeled\n01,other\n")
    stats = compare(exported, ref)
    assert stats["assessed"] == 2 and stats["comparable"] == 1
    assert stats["review"] == {"n": 1, "disagreements": 1}
    assert stats["remaining"] == {"n": 1, "disagreements": 0}
    assert stats["scores"]["pooled_support"]["brier"] == .25
    ref.write_text("cell_id,target\n1,Macrophages\n2,unlabeled\n")
    with pytest.raises(ValueError, match="each cell"):
        compare(exported, ref)


def test_support_gap_uses_same_cells_only():
    from scatelier.engine.shared.label_agreement import annotation_audit

    data = example()
    cells = [k for k, n in data["composition"].items() for _ in range(n)]
    frame = pd.DataFrame(dict(cell_type=cells, pooled_support=[.9] * 10 + [np.nan] * 8,
                              protein_class=["Monocytes"] * 3 + ["Macrophages"] * 6 + [""] * 9))
    data["label_comparison"] = annotation_audit(frame, "leiden", "immune_transfer")
    sub = review.compare_support(frame)
    data["reliability"]["comparison"] = sub
    assert sub["n"] == 9 and sub["matches"] == 4
    message = annotation_advice.advice(data, lambda en, zh: en)[0]
    assert "90.0%" in message and "44.4%" in message and "Large support gap" in message
    assert "Small comparison set" in message
    for key, value in (("n", 10), ("expected", np.nan), ("expected", True), ("matches", 3)):
        data["reliability"]["comparison"] = {**sub, key: value}
        assert not annotation_advice.verify(data)
