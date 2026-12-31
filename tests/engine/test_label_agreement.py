"""Only withhold labels until after prediction; retain unscored and filtered strata."""
from pathlib import Path
import runpy

import pandas as pd
import pytest

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s10_annotation import S10Annotation
from scatelier.engine.research_evidence import project_lines
from scatelier.engine.shared.label_agreement import agreement_note, annotation_audit, score_labels
from scatelier.engine.shared import i18n

compare = runpy.run_path(str(Path(__file__).parents[2] / "scripts/check_annotation_agreement.py"))["compare"]


def test_empty_strata_and_complete_loss_are_not_successes():
    labels = pd.DataFrame({"label": ["X", "unassigned", "Unknown", "B", "X", "Excluded"],
                           "group": list("abbaca")}, index=list("123456"))
    decisions = pd.DataFrame({"retained": [True, True, True, True, False, False]}, index=labels.index)
    calls = pd.DataFrame({"cell_type": ["Unknown", "X", "X", "X"]}, index=list("4321"))
    summary, classes = compare(labels.iloc[::-1], decisions, calls)
    total, a, b, c = summary.itertuples(index=False)
    assert (total.total_cells, total.unscored, total.reference_coverage) == (6, 3, .5)
    assert (total.correct, total.assigned, total.input_cells, total.retained) == (1, 1, 3, 2)
    assert a.agreement == a.coverage == .5 and a.end_to_end == .5
    assert b.reference_coverage == 0 and pd.isna(b.end_to_end) and pd.isna(b.agreement)
    assert c.end_to_end == 0 and pd.isna(c.agreement)
    assert set(classes.label) == {"X", "B"}
    lost, _ = compare(labels, decisions.assign(retained=False), calls.iloc[:0])
    assert lost.iloc[0].end_to_end == 0 and pd.isna(lost.iloc[0].agreement)
    invalid, empty = compare(labels.assign(label="Excluded"), decisions, calls)
    assert invalid.input_cells.sum() == 0 and invalid.agreement.isna().all()
    assert empty.empty and "label" in empty


def test_no_positional_alignment_or_silent_many_to_many():
    truth = pd.Series(["A", "B", "A"], index=["01", "02", "03"])
    assert score_labels(truth, truth.iloc[::-1]).matched.all()
    with pytest.raises(ValueError, match="unique cell IDs"):
        score_labels(truth, truth.rename(index={"02": "2"}))
    with pytest.raises(ValueError, match="unique cell IDs"):
        score_labels(truth, truth.rename(index={"02": "03"}))


def test_conflict_and_circular_inputs_are_not_scored():
    obs = pd.DataFrame(dict(reference_label=["B", "T"], cell_type=["B", "T"]))
    assert annotation_audit(obs, "leiden", "apply") == {"status": "skipped"}
    assert annotation_audit(obs, "reference_label", "score_cluster") == {"status": "skipped"}
    assert annotation_audit(obs.assign(protein_class="B"), "leiden", "score_cluster") == {"status": "skipped"}


def test_audit_exposes_whole_class_loss_and_unknown_denominator(monkeypatch):
    monkeypatch.setattr(i18n, "_current_language", "en")
    obs = pd.DataFrame(dict(reference_label=["B", "T", "T", "T", None, "Excluded"],
                            cell_type=["Unknown", "T", "T", "Unknown", "B", "B"]))
    record = dict(label_comparison=annotation_audit(obs, "leiden", "score_cluster"),
                  composition={"Unknown": 2, "T": 2, "B": 2}, unassigned_cells=2)
    ctx = AnalysisContext()
    ctx.mark_complete("s10_annotation", {"artifacts": record})
    line = project_lines(ctx)["s10_annotation"]
    assert "4/6" in line and "2/4 (50.00%)" in line and "no matches: 1/2" in line
    assert "2 unassigned" in line and "not validated accuracy" in line
    for field, value in (("total", 7), ("eligible", 1), ("matched", True), ("assigned", 1),
                         ("no_match", 3), ("classes", -1)):
        bad = {**record, "label_comparison": dict(record["label_comparison"], **{field: value})}
        ctx.mark_complete("s10_annotation", {"artifacts": bad})
        assert project_lines(ctx)["s10_annotation"] == ""
        assert not agreement_note(bad, lambda en, zh: en)


def test_reference_does_not_change_calls_or_disclose_reference_values(mini_adata, tmp_path):
    data = mini_adata
    data.obs["leiden"] = ["a"]*50 + ["b"]*50
    data.X[:50, 6] = 1000
    data.X[50:, 7] = 1000
    params = {"method": "score_cluster", "marker_set": "custom",
              "custom_markers_json": '{"T":["CD3D"],"B":["CD79A"]}'}
    expected = S10Annotation().run(data.copy(), params, str(tmp_path / "a"))
    data.obs["protein_class"] = ["private_reference"]*50 + ["B"]*50
    actual = S10Annotation().run(data, params, str(tmp_path / "b"))
    assert expected.success and actual.success
    pd.testing.assert_series_equal(expected.adata.obs.cell_type, actual.adata.obs.cell_type)
    assert "label_comparison" not in expected.artifacts
    result = actual.artifacts["label_comparison"]
    assert (result["matched"], result["eligible"], result["no_match"]) == (50, 100, 1)
    assert "private_reference" not in str(result) + str(actual.messages)
