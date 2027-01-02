"""Cell-local reference transfer, missing evidence, refusal and project round trips."""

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
from scatelier.engine.shared import immune_transfer as transfer, myeloid_state, rare_immune
from scatelier.engine.shared.reference_labels import IMMUNE_MODELS, missing_models


@pytest.fixture
def example():
    programs = [
        ("KLRD1 TYROBP GNLY", "ILC", "Unknown", "NK cells"),
        ("CD3E CD3D TRAC GNLY", "ILC", "NKT cells", "NK cells"),
        ("LST1 TYROBP FCN1 VCAN", "Macrophages", "Classical monocytes", "Classical monocytes"),
        ("LST1 TYROBP C1QA C1QC MSR1", "Monocytes", "Macrophages", "Interstitial Mph perivascular"),
        ("CD1C FCER1A HLA-DRA", "DC", "DC", "DC2"),
        ("EPCAM KRT8 KRT18", "Macrophages", "Unknown", "AT2 proliferating"),
        ("CD79A EPCAM KRT8 KRT18", "B cells", "B cells", "AT1"),
        ("LST1", "Mono-mac", "Unknown", "Unknown"),
        ("PTPRC", "Unknown", "Unknown", "NK cells"),
        ("CLEC9A XCR1 HLA-DRA", "DC", "DC1", "DC1"),
        ("LST1 TYROBP C1QA C1QB C1QC TREM2 MRC1 APOE CD1C", "DC", "DC2", "DC2"),
        ("LST1 TYROBP C1QA C1QB C1QC TREM2 MRC1 APOE FCN1", "Monocytes", "Monocytes", "Classical monocytes"),
    ]
    genes = pd.Index(sorted(set(rare_immune.GENES + transfer.GENES)))
    matrix = csr_matrix(np.stack([genes.isin(row[0].split()) for row in programs]).astype(np.float32))
    a = ad.AnnData(matrix, var=pd.DataFrame(index=genes))
    a.layers["counts"] = matrix
    a.obs["leiden"] = "0"
    a.obs["species"] = "human"
    models = {}
    for i, model in enumerate(transfer.PINS, 1):
        labels = [row[i] for row in programs]
        models[model] = pd.DataFrame(dict(label=labels, prediction=labels, confidence=.92, max_score=.92,
                                          runner_up="Other", score_gap=.3), index=a.obs_names)
    models[IMMUNE_MODELS[0]].loc["7", ["confidence", "score_gap"]] = [.54, .04]
    return a, models


def test_evidence_alignment_order_and_rejection(example):
    a, models = example
    broad, fine, atlas = models.values()

    def evaluate(data, block, reference):
        return rare_immune.refine(data, data.var_names, "counts_to_log1p_cp10k", broad.loc[data.obs_names],
                                  fine.loc[data.obs_names], block, transfer=reference)[0]

    result = evaluate(a, 4, atlas)
    assert result.cell_type.tolist() == ["NK cells", "ILC", "Monocytes", "Macrophages", "DC2",
                                         "Unknown", "B cells", "Unknown", "Unknown", "DC1", "DC", "Monocytes"]
    assert result.transfer_before.equals(broad.label)
    assert result.transfer_reason.iloc[5:9].tolist() == ["outside_scope", "retained", "weak_support", "retained"]
    changed = a[::-1, ::-1].copy()
    changed.obs["leiden"] = changed.obs_names
    pd.testing.assert_frame_equal(result, evaluate(changed, 1, atlas.iloc[::-1]).iloc[::-1])
    with pytest.raises(ValueError):
        evaluate(a, 1, atlas.iloc[::-1])
    atlas.loc["0", "score_gap"] = .01
    assert evaluate(a, 12, atlas).cell_type.iloc[0] == "ILC"
    atlas.loc["0", "score_gap"] = .5
    trimmed = a[:, ~a.var_names.isin(["CD3E", "C1QA", "CLEC9A"])]
    assert evaluate(trimmed, 12, atlas).cell_type.iloc[[0, 2, 4]].tolist() == ["ILC", "Macrophages", "DC"]
    with pytest.raises(ValueError):
        evaluate(a[:, :4], 1, atlas)


def test_pinned_reference_is_opt_in_and_reversible(example, monkeypatch, tmp_path):
    a, models = example
    monkeypatch.setenv("CELLTYPIST_FOLDER", str(tmp_path))
    step = annotation.S10Annotation()
    params = {"method": "immune_transfer"}
    assert step.parameters()["method"].default == "score_cluster"
    assert missing_models(params) == list(transfer.PINS)
    assert missing_models({"method": "rare_immune"}) == list(IMMUNE_MODELS)
    requested = []

    def predict(data, name, threshold, *args, expected_sha256=None):
        requested.append((name, expected_sha256))
        return models[name].copy(), dict(model=name, input="counts_to_log1p_cp10k", model_sha256=transfer.PINS[name])

    monkeypatch.setattr(annotation, "predict", predict)
    for species in ["mouse", "unknown"]:
        a.obs["species"] = species
        assert not step.run(a, params, str(tmp_path)).success
    assert not requested
    a.obs["species"] = "human"
    a.obs["sample"] = ["A", "B"] * 6
    result = step.run(a, params, str(tmp_path))
    assert result.success, result.errors
    assert requested == list(transfer.PINS.items())
    assert result.artifacts["transfer_rejected"] == 2
    assert result.artifacts["unassigned_cells"] == 3
    assert result.artifacts["transfer_changed"] == 5
    assert a.obs.celltypist_subtype.iloc[3] == "Unknown"
    assert a.obs.celltypist_subtype_prediction.iloc[3] == "Macrophages"
    directory = tmp_path / "10-annotation"
    detail = pd.read_csv(directory / "celltypist_evidence.csv")
    assert detail.transfer_reason.tolist() == a.obs.transfer_reason.tolist()
    assert len(pd.read_csv(directory / "rare_review.csv")) == 7
    info = json.loads((directory / "reference_model.json").read_text())
    assert info["transfer_model"]["model_sha256"] == transfer.PINS[transfer.MODEL]
    assert info["rare_review"]["axis"]["sha256"] == myeloid_state.SHA256
    assert result.artifacts["axis_scored"] == result.artifacts["axis_revised"] == 0
    assert result.artifacts["axis_insufficient"] > 0
    assert result.artifacts["reliability"]["assessed"] == 0
    assert result.artifacts["reliability"]["sample_review"]["samples"] == 2
    assert pd.read_csv(directory / "sample_review.csv").cells.tolist() == [6, 6]
    assert "comparison" not in result.artifacts["reliability"]
    snapshot = {"completed_steps": [step.module_id],
                "step_results": {step.module_id: {"status": "success", "artifacts": result.artifacts}}}
    for lang, expected in (("zh", "拒识 2"), ("en", "2 were withheld")):
        methods = render_methods(snapshot, {}, lang=lang)
        assert expected in methods and "myeloid-axis-v1" in methods.lower()
        assert ("不是拟时序" if lang == "zh" else "not pseudotime") in methods
        assert "GSE246421" in methods
    a.write_h5ad(tmp_path / "checkpoint.h5ad")
    restored = ad.read_h5ad(tmp_path / "checkpoint.h5ad")
    assert restored.obs.cell_type.tolist() == a.obs.cell_type.tolist()
    assert restored.obs.axis_review.tolist() == a.obs.axis_review.tolist()
    assert not step.run(restored, dict(params, cluster_key="axis_before"), str(tmp_path)).success
    assert not step.run(restored, dict(params, cluster_key="transfer_before"), str(tmp_path)).success
    from scatelier.engine.shared import annotation_advice, embedding_atlas, scimilarity
    monkeypatch.setattr(scimilarity, "gene_order", lambda: a.var_names)
    monkeypatch.setattr(scimilarity, "_layers", lambda: pytest.fail("Panel cannot support inference"))
    fit = step.run(restored, dict(params, deep_reference=True), str(tmp_path / "deep"))
    assert fit.success and annotation_advice.verify(fit.artifacts)
    summary = fit.artifacts["reliability"]["embedding"]
    assert summary["panel"] == a.n_obs and summary["matched"] == 0
    assert restored.obs.cell_type.tolist() == a.obs.cell_type.tolist()
    assert restored.obs.deep_fit.eq("panel").all()
    snapshot["step_results"][step.module_id]["artifacts"] = fit.artifacts
    assert "未执行 SCimilarity" in render_methods(snapshot, {}, lang="zh")
    assert "模拟测序深度变化" in render_methods(snapshot, {}, lang="zh")
    assert "depth-augmented" in render_methods(snapshot, {}, lang="en")
    model = fit.artifacts["reliability"]["granulocyte_reference"]
    for key, value in {"scored": True, "revised": 1, "withheld": 1, "limited": 1, "sha256": "different"}.items():
        old = model[key]
        model[key] = value
        assert not annotation_advice.verify(fit.artifacts)
        model[key] = old
    assert annotation_advice.verify(fit.artifacts)
    assert not step.run(restored, dict(params, cluster_key="deep_label"), str(tmp_path)).success
    summary["matched"] = 1
    assert not annotation_advice.verify(fit.artifacts)
    summary["matched"] = 0
    summary["by_label"]["Monocytes"] = 1
    assert not annotation_advice.verify(fit.artifacts)
    summary["by_label"]["Monocytes"] = 0
    assert step.run(restored, {"method": "pbmc_reference"}, str(tmp_path / "plain")).success
    assert set(embedding_atlas.COLUMNS).isdisjoint(restored.obs)
    assert set(transfer.COLUMNS).isdisjoint(restored.obs)
    assert set(myeloid_state.COLUMNS).isdisjoint(restored.obs)
    assert "label_check" not in restored.obs and "pooled_support" not in restored.obs
    assert "structural_signal" not in restored.obs
    assert "endpoint_mean" not in restored.obs and "endpoint_min" not in restored.obs
    assert "transfer_model" not in restored.uns["scatelier_annotation"]


def test_panel_local_atlas_after_import(example, monkeypatch, tmp_path):
    from scatelier.engine.modules.s01_load import S01LoadData
    from scatelier.engine.shared import annotation_advice, embedding_atlas, scimilarity

    a, models = example
    samples = []
    for suffix, data in (("full", a[:6]), ("fixed", a[6:, a.var_names != "HLA-DRA"])):
        path = tmp_path / (suffix + ".h5ad")
        data.copy().write_h5ad(path)
        samples.append({"name": suffix, "path": str(path)})
    imported = S01LoadData().run(None, {"samples": samples}, str(tmp_path))
    assert imported.success, imported.errors
    data = imported.adata[::-1].copy()
    data.obs["sample"] = "renamed"

    def predict(part, name, *args, **kwargs):
        assert ("HLA-DRA" in part.var_names) == part.obs_names.str.startswith("full_").all()
        calls = models[name].loc[part.obs.source_barcode].copy()
        calls.index = part.obs_names
        return calls, dict(model=name, input="counts_to_log1p_cp10k", model_sha256=transfer.PINS[name])

    monkeypatch.setattr(annotation, "predict", predict)
    monkeypatch.setattr(scimilarity, "gene_order", lambda: a.var_names)
    monkeypatch.setattr(scimilarity, "_layers", lambda: pytest.fail("Too few expressed genes"))
    monkeypatch.setattr(embedding_atlas, "MIN_PANEL", a.n_vars)
    step = annotation.S10Annotation()
    result = step.run(data, {"method": "immune_transfer", "deep_reference": True}, str(tmp_path / "joint"))
    assert result.success, result.errors
    assert data.obs.deep_fit.tolist() == ["panel"] * 6 + ["shallow"] * 6
    assert annotation_advice.verify(result.artifacts)
    audit = result.artifacts["reliability"]
    assert audit["embedding"]["panel"] == 6
    assert audit["granulocyte_reference"]["scored"] == 6
    assert data.obs.granulocyte_support.notna().tolist() == [False] * 6 + [True] * 6
    assert len(data.uns["scatelier_annotation"]["rare_review"]["assays"]) == 2
    data.write_h5ad(tmp_path / "joint.h5ad")
    audit["embedding"]["panels"]["panel_0"]["cells"] = 7
    assert not annotation_advice.verify(result.artifacts)


def test_paired_audit_credits_existing_subtypes_and_keeps_denominators(tmp_path):
    compare = runpy.run_path(str(Path(__file__).resolve().parents[2] / "scripts/check_immune_transfer.py"))["compare"]
    evidence = tmp_path / "evidence.csv"
    reference = tmp_path / "target.csv"
    pd.DataFrame(dict(cell_id=["01", "02", "03", "04"], transfer_before=["ILC", "ILC", "DC", "T cells"],
                      transfer_reason=["nk_support", "nk_support", "retained", "weak_support"],
                      cell_type=["NK cells", "NK cells", "DC", "Unknown"],
                      celltypist_label=["ILC", "ILC", "DC", "T cells"],
                      celltypist_subtype_score=[.91, .49, .8, .3],
                      celltypist_subtype_prediction=["NK cells", "NK cells", "DC2", "T cells"])).to_csv(evidence, index=False)
    reference.write_text("cell_id,target\n04,T cells\n02,NK cells\n01,NK cells\n03,unlabeled\n")
    result = compare(evidence, reference)
    assert result["labeled"] == 3 and result["withheld"] == 1
    assert result["classes"]["NK cells"]["gained"] == 1
    assert result["classes"]["T cells"]["lost"] == 1
    for ids in ("01,NK cells\n01,NK cells", "1,NK cells", "01,"):
        reference.write_text("cell_id,target\n" + ids + "\n")
        with pytest.raises(ValueError):
            compare(evidence, reference)
