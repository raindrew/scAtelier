"""Per-cell review contracts; no model downloads or patient records."""

import json
from pathlib import Path
import runpy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from scatelier.engine.methods import render_methods
from scatelier.engine.modules import s10_annotation as annotation
from scatelier.engine.shared.rare_immune import GENES, REVIEW_COLUMNS, RULESET, refine
from scatelier.engine.shared.reference_labels import IMMUNE_MODELS, missing_models


@pytest.fixture
def sample():
    programs = [
        "CD1C FCER1A CLEC10A HLA-DRA CD74",
        "TPSAB1 TPSB2 CPA3",
        "CD14 S100A8 S100A9 FCN1 VCAN",
        "CD1C HLA-DRA CD74",
        "CLEC9A XCR1 BATF3 HLA-DRA CD74",
        "CLEC4C LILRA4 GZMB TCF4 HLA-DRA CD74",
        "MZB1 JCHAIN XBP1",
        "CLEC9A XCR1 BATF3 HLA-DRA CD74 CD1C FCER1A CLEC10A",
        "CD1C FCER1A CLEC10A HLA-DRA CD74 APOE C1QA C1QB",
    ]
    genes = pd.Index(GENES)
    x = np.stack([genes.isin(p.split()) for p in programs]).astype(np.float32)
    a = ad.AnnData(x, var=pd.DataFrame(index=genes))
    a.obs["leiden"] = "0"
    labels = ["Macrophages", "Unknown", "DC", "Unknown", "Unknown", "Unknown", "B cells", "Unknown", "Macrophages"]
    runners = ["DC", "Mast cells", "Monocytes", "DC", "DC", "pDC", "Plasma cells", "DC", "DC"]
    b = pd.DataFrame(dict(label=labels, prediction=labels, runner_up=runners, score_gap=.1,
                          confidence=.65, max_score=.65), index=a.obs_names)
    f = b.copy()
    f["label"] = f["prediction"] = "DC2"
    return a, b, f


def test_granulocyte_review_needs_species_panel_and_unopposed_named_calls():
    from scatelier.engine.shared import immune_transfer
    genes = list(dict.fromkeys((*GENES, *immune_transfer.GENES)))
    x = pd.DataFrame(0., index=list("abcde"), columns=genes)
    x.loc[:, ["FCGR3B", "CSF3R", "S100A8", "S100A9"]] = 2.
    x.loc["e", ["HLA-DRA", "CD74"]] = 2.
    data = ad.AnnData(x)
    calls = pd.DataFrame(dict(label=["Monocytes", "Unknown", "T cells", "Monocytes", "Monocytes"],
                              prediction="Monocytes", runner_up="Unknown", score_gap=.3, confidence=.85), index=x.index)
    fine = calls.assign(label=["Unknown", "Unknown", "Unknown", "DC2", "Unknown"])

    def run():
        return refine(data, data.var_names, "lognorm", calls, fine, block_size=2)

    unchanged, info = run()
    assert info["granulocyte_scope"] == "unconfirmed_species" and unchanged.cell_type.equals(calls.label)
    data.obs["species"] = "human"
    rows, info = run()
    assert info["granulocyte_scope"] == "supported" and info["granulocyte_sha256"]
    assert rows.cell_type.tolist() == ["Granulocytes", "Unknown", "T cells", "Monocytes", "Monocytes"]
    assert rows.rare_rule.iloc[0] == "granulocyte_reference" and "FCGR3B" in rows.rare_markers.iloc[0]
    data.var["feature_is_filtered"] = data.var_names == "FCGR3B"
    unchanged, info = run()
    assert info["granulocyte_scope"] == "limited_panel" and unchanged.cell_type.equals(calls.label)


def test_review_is_cell_local_and_panel_specific(sample):
    a, b, f = sample
    calls, info = refine(a, a.var_names, "counts_to_log1p_cp10k", b, f, block_size=3)
    assert not info["disabled_rules"]
    assert calls.rare_rule.tolist() == ["cDC2", "mast", "monocyte", "", "cDC1", "pDC", "plasma", "", ""]
    assert calls.cell_type.tolist() == ["DC", "Mast cells", "DC", "Unknown", "DC", "pDC",
                                       "Plasma cells", "Unknown", "Macrophages"]
    x = np.log1p(a.X * (1e4 / a.X.sum(axis=1, keepdims=True)))
    a.layers["lognorm"] = csr_matrix(x)
    shuffled = a[::-1, ::-1].copy()
    test, _ = refine(shuffled, shuffled.var_names, "lognorm", b.iloc[::-1], f.iloc[::-1], block_size=1)
    pd.testing.assert_frame_equal(calls, test.iloc[::-1])


def test_missing_exclusion_evidence_does_not_help_a_call(sample):
    a, b, f = sample
    a = a[:, ~a.var_names.isin(["TPSAB1", "TPSB2", "HDC", "CPA3"])].copy()
    calls, info = refine(a, a.var_names, "counts_to_log1p_cp10k", b, f)
    assert set(info["disabled_rules"].split()) == {"mast", "cDC2"}
    assert calls.cell_type.iloc[:2].tolist() == ["Macrophages", "Unknown"]
    assert calls.rare_rule.iloc[4] == "cDC1"
    with pytest.raises(ValueError):
        refine(a, a.var_names, "counts_to_log1p_cp10k", b.iloc[::-1], f)
    with pytest.raises(ValueError):
        refine(a[:, :2], a.var_names[:2], "counts_to_log1p_cp10k", b, f)


def test_review_is_opt_in_auditable_and_reversible(sample, tmp_path, monkeypatch):
    a, b, f = sample
    monkeypatch.setenv("CELLTYPIST_FOLDER", str(tmp_path))
    params = {"method": "rare_immune"}
    assert missing_models(params) == list(IMMUNE_MODELS)

    def predict(data, name, *args):
        return (b if name == IMMUNE_MODELS[0] else f).copy(), {"model": name, "input": "counts_to_log1p_cp10k"}

    monkeypatch.setattr(annotation, "predict", predict)
    from scatelier.engine.progress import ProgressTracker
    updates = []
    progress = ProgressTracker("s10_annotation", callback=updates.append)
    step = annotation.S10Annotation()
    assert not step.run(a, dict(params, min_confidence=.1), str(tmp_path)).success
    assert "cell_type" not in a.obs
    result = step.run(a, params, str(tmp_path), progress)
    assert any("Downloading reference models" in event.message for event in updates)
    assert result.success, result.errors
    info = result.artifacts
    assert info["rare_adjusted"] == 5 and info["rare_conflicts"] == 1
    assert a.obs.celltypist_label.equals(b.label)
    assert a.obs.celltypist_subtype.iloc[:3].tolist() == ["Unknown", "Unknown", "DC2"]
    assert a.obs.celltypist_subtype_prediction.equals(f.prediction)
    folder = tmp_path / "10-annotation"
    changes = pd.read_csv(folder / "rare_review.csv")
    assert len(changes) == 6 and changes.rare_rule.eq("monocyte").sum() == 1
    assert json.loads((folder / "reference_model.json").read_text())["rare_review"]["ruleset"] == RULESET
    snapshot = {"completed_steps": [step.module_id],
                "step_results": {step.module_id: {"status": "success", "artifacts": info}}}
    for lang, expected in (("en", "reassigned 5"), ("zh", "调整 5")):
        text = render_methods(snapshot, {}, lang=lang)
        assert RULESET in text and expected in text
    result = step.run(a, {"method": "pbmc_reference"}, str(tmp_path / "ordinary"))
    assert result.success and a.obs.cell_type.equals(b.label)
    assert not set(REVIEW_COLUMNS).intersection(a.obs)
    assert "rare_review" not in a.uns["scatelier_annotation"]
    assert "rare_review.csv" not in result.artifacts["tables"]


def test_paired_audit_preserves_ids_unknowns_and_denominators(tmp_path):
    audit = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/validate_rare_immune.py"))["audit"]
    path = tmp_path / "calls.csv"
    ref = tmp_path / "reference.csv"
    path.write_text("cell_id,celltypist_label,cell_type\n01,DC,DC\n1,Unknown,pDC\na,Unknown,DC\nb,DC,DC\n")
    ref.write_text("cell_id,donor,target\nb,y,unlabeled\na,y,Other\n1,y,DC\n01,x,DC\n")
    report = audit(path, ref)
    assert report["cells"] == 4 and report["labeled"] == 3
    assert set(report["tasks"]) == {"DC"}
    dc = report["tasks"]["DC"]
    assert dc["original"]["fn"] == 1 and dc["original"]["macro_f1"] == .5
    assert dc["review"]["fp"] == 1 and dc["review"]["f1"] == .8
    assert dc["review"]["macro_f1"] == pytest.approx((1 + 2 / 3) / 2)
    for bad in ("cell_id,target\n1,DC\n1,DC\n", "cell_id,target\n1,DC\n"):
        ref.write_text(bad)
        with pytest.raises(ValueError):
            audit(path, ref)
