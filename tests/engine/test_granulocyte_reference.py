"""Regression guards for the additional RNA evidence and scope refusals."""

from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest

from scatelier.engine.shared import granulocyte_reference as ref, immune_transfer as transfer


def review(programs, missing=(), label="Monocytes"):
    x = pd.DataFrame(0., index=[f"cell{i}" for i in range(len(programs))], columns=transfer.GENES)
    for i, genes in enumerate(programs):
        x.loc[x.index[i], genes.split()] = 2.
    models = pd.DataFrame(dict(confidence=.95, label="Monocytes", prediction="Monocytes",
                               score_gap=.7), index=x.index)
    rows = pd.DataFrame(dict(cell_type=label, rare_rule=""), index=x.index)
    transfer.review(x, rows, models, models, models, set(missing))
    return x, rows


def test_reference_needs_multiple_signals_and_counterevidence_coverage():
    positive = "FCGR3B CSF3R S100A8 S100A9"
    x, rows = review([positive, "S100A8 S100A9 CXCL8 NAMPT", "FCGR3B",
                      positive + " HLA-DRA CD74", positive + " VCAN CD14", positive + " CD3E", ""])
    assert rows.cell_type.tolist() == ["Granulocytes"] + ["Monocytes"] * 6
    assert rows.lineage_signal.iloc[0] == "granulocyte_reference"
    assert ref.summary(rows)["revised"] == 1
    assert "FCGR3B" in rows.transfer_markers.iloc[0]
    # Shuffled order, magnitude and chunk size do not define a cohort threshold.
    expected = rows.granulocyte_support
    score = pd.concat([ref.screen((x * .2).iloc[i:i+1, ::-1], set())[0] for i in reversed(range(len(x)))])
    np.testing.assert_allclose(expected, score.reindex(expected.index), rtol=1e-12)
    for gene in ["CST3", "FCGR3B", "CD3E"]:
        _, partial = review([positive], [gene])
        assert partial.cell_type.iloc[0] == "Monocytes" and partial.granulocyte_support.isna().all()


def test_scope_needs_a_coherent_competing_program_and_preserves_immune_cells():
    glial = "MBP PLP1 MOBP"
    _, rows = review([glial, "ACTC1 MYH7 TNNI3", "SNAP25 SYT1 STMN2", "AHSP ALAS2 GYPA",
                      glial + " TYROBP LST1", glial + " PTPRC CD53", "MYH7 PLP1 SYT1", "HBD"])
    assert rows.cell_type.tolist() == ["Unknown"] * 4 + ["Monocytes"] * 4
    assert ref.summary(rows)["withheld"] == 4
    assert review([glial], ["PTPRC"])[1].cell_type.iloc[0] == "Monocytes"
    assert review([glial + " S100A8 S100A9"])[1].cell_type.iloc[0] == "Monocytes"
    assert review(["AHSP ALAS2 GYPA"], label="Erythroid")[1].cell_type.iloc[0] == "Erythroid"


def test_inflammatory_context_does_not_overturn_conflicting_phagocytes():
    sparse = "FCGR3B CYP4F3 S100A8 S100A9 NAMPT CST3"
    for label in ("Monocytes", "Macrophages"):
        _, rows = review([sparse, sparse + " CSF3R"], label=label)
        assert rows.granulocyte_support.ge(.9).all()
        assert rows.lineage_signal.tolist() == ["granulocyte_review", "granulocyte_reference"]
        assert rows.cell_type.tolist() == [label, "Granulocytes"]
        assert ref.summary(rows)["revised"] == 1


def test_missing_binary_inputs_use_the_lower_bound_and_require_independent_evidence():
    base = "FCGR3B CSF3R S100A8 S100A9"
    x, _ = review([base, base + " C1QC"])
    bound, _ = ref.screen(x.drop(columns=["C1QC"]), {"C1QC"})
    actual, _ = ref.screen(x, set())
    np.testing.assert_allclose(bound, actual.min())
    _, rows = review([base, base + " PTPRC CD53", base + " CD53 PTPRC ACTA2"], ["CEACAM8"])
    assert rows.cell_type.tolist() == ["Monocytes", "Granulocytes", "Monocytes"]
    assert ref.summary(rows)["limited"] == 1
    assert ref.screen(x, {"CXCR1", "CXCR2"})[0].isna().all()
    assert ref.screen(x, {"CAMP", "C1QC", "LTF", "MMP9"})[0].isna().all()


def test_disputed_detections_require_dominance_across_programs():
    dense = "FCGR3B CXCR2 CSF3R VNN2 PROK2 MME FPR1 LTF CAMP MMP8 S100A8 S100A9 FCN1 VCAN"
    _, rows = review([dense, dense + " GNLY", dense + " CD1C", dense + " CD14 CD74 CST3"])
    assert rows.lineage_signal.tolist() == ["granulocyte_reference"] + ["granulocyte_review"] * 3
    assert review([dense], {"CD79B"})[1].lineage_signal.iloc[0] == "granulocyte_review"


def test_invalid_measurements_and_changed_weights_fail_closed(monkeypatch):
    x = pd.DataFrame(0., index=[0], columns=ref.GENES)
    x["CD14"] = np.nan
    with pytest.raises(ValueError, match="Invalid expression"):
        ref.screen(x, set())
    monkeypatch.setattr(ref, "SHA256", "mismatch")
    ref.coefficients.cache_clear()
    with pytest.raises(ValueError, match="checksum"):
        ref.coefficients()


def test_sort_comparison_joins_exact_ids_and_excludes_precursors(tmp_path, monkeypatch):
    scripts = Path(__file__).resolve().parents[2] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    audit = runpy.run_path(str(scripts / "check_granulocyte_sorts.py"))["audit"]
    pre, post, truth = (tmp_path / key for key in ("pre.csv", "post.csv", "sort.csv"))
    pre.write_text("cell_id,cell_type\n01,Unknown\n02,Monocytes\n03,Unknown\n04,Unknown\n")
    post.write_text("cell_id,cell_type\n02,Monocytes\n04,Granulocytes\n01,Granulocytes\n03,Granulocytes\n")
    truth.write_text("cell_id,group,sort\n01,Neu,matureN\n02,Mo,claM\n03,Neu,proN\n04,unlabeled,unlabeled\n")
    result = audit(pre, post, truth)
    assert result["before"]["fn"] == result["gains"] == result["after"]["tp"] == 1
    assert result["after"]["fp"] == 0 and result["unscored_calls"] == 2
    assert result["unmatched"] == 1 and result["strata"]["proN"]["granulocytes"] == [0, 1]
    for change in ("1,Neu,matureN", "02,Neu,matureN", "01,B,matureN"):
        truth.write_text(f"cell_id,group,sort\n{change}\n02,Mo,claM\n03,Neu,proN\n04,unlabeled,unlabeled\n")
        with pytest.raises(ValueError):
            audit(pre, post, truth)
