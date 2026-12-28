"""Regression checks for the optional human tissue references."""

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
from scatelier.engine.shared import myeloid
from scatelier.engine.shared.rare_immune import GENES, refine


def inputs():
    programs = [
        "CD1C FCER1A CLEC10A CD1E CD74 HLA-DRA LYZ CST3",
        "FCN1 S100A8 S100A9 VCAN CD14 LYZ",
        "C1QA C1QB C1QC APOE FOLR2 MRC1 MERTK",
        "CD1C CD74 HLA-DRA LYZ CST3 C1QA C1QB C1QC",
        "CD1C FCER1A CD74 HLA-DRA LYZ CST3 C1QA C1QB C1QC",
    ]
    genes = pd.Index(sorted(set(GENES + myeloid.GENES)))
    x = pd.DataFrame([genes.isin(p.split()) for p in programs], columns=genes,
                     index=["c1", "c2", "c3", "c4", "c5"], dtype=float)
    a = ad.AnnData(csr_matrix(x.values), var=pd.DataFrame(index=genes), obs=pd.DataFrame(index=x.index))
    a.obs["leiden"] = "0"
    return a, x


def calls(ids):
    return pd.DataFrame(dict(label="Unknown", prediction="B cells", runner_up="ILC",
                             score_gap=.1, confidence=.4, max_score=.4), index=ids)


@pytest.mark.parametrize("tissue", ["blood", "lung", "gut"])
def test_model_stable_across_chunk_size_and_id_order(tissue):
    a, x = inputs()
    broad = calls(x.index)
    result, info = refine(a, a.var_names, "counts_to_log1p_cp10k", broad, broad, 2, tissue=tissue)
    assert info["myeloid"]["tissue"] == tissue
    assert result.myeloid_score.between(0, 1).all()
    assert result.myeloid_prediction.iloc[:2].tolist() == ["DC2", "Monocytes"]
    if tissue == "blood":
        assert not result.myeloid_prediction.eq("Macrophages").any()
    else:
        assert result.myeloid_prediction.iloc[2] == "Macrophages"
    a = a[::-1, ::-1].copy()
    a.layers["lognorm"] = np.log1p(a.X.toarray() * (1e4 / a.X.toarray().sum(axis=1, keepdims=True)))
    reverse = broad.iloc[::-1]
    checked, _ = refine(a, a.var_names, "lognorm", reverse, reverse, 1, tissue=tissue)
    pd.testing.assert_frame_equal(result, checked.iloc[::-1], atol=1e-10)


def test_lung_guard_preserves_resident_macrophages_and_conflicts(monkeypatch):
    _, x = inputs()
    b = pd.DataFrame(dict(cell_type=["Unknown", "Macrophages", "DC", "Macrophages", "Macrophages"],
                          rare_rule=["", "", "monocyte", "", ""], rare_markers=""), index=x.index)
    predicted = pd.Series(["DC2", "Monocytes", "Macrophages", "DC2", "DC2"], index=x.index)
    monkeypatch.setattr(myeloid, "classify", lambda *_: (predicted, pd.Series(.99, index=x.index)))
    myeloid.apply_review(x, b, calls(x.index), "lung")
    assert b.myeloid_applied.tolist() == [True, False, False, False, False]
    assert b.cell_type.tolist() == ["DC", "Macrophages", "DC", "Macrophages", "Macrophages"]
    assert b.myeloid_label.iloc[0] == "DC2"
    assert b.rare_rule.iloc[2] == "monocyte"
    assert pd.isna(b.myeloid_score.iloc[2])
    # Existing DC calls can share a resident program. Report it without
    # suppressing the call or changing strong prior labels.
    b.loc["c4", "cell_type"] = "DC"
    b.loc["c5", "cell_type"] = "DC"
    fine = calls(x.index)
    fine.loc["c5", "label"] = "DC2"
    myeloid.apply_review(x, b, fine, "lung")
    assert b.myeloid_label.loc[["c4", "c5"]].tolist() == ["DC2", "DC2"]
    assert b.myeloid_applied.loc[["c4", "c5"]].tolist() == [True, False]
    assert b.resident_markers.loc[["c4", "c5"]].tolist() == ["C1QA;C1QB;C1QC"] * 2


def test_incompatible_general_reassignments_never_inherit_dc2():
    _, x = inputs()
    labels = calls(x.index)
    labels["label"] = "DC2"
    frame = pd.DataFrame(dict(cell_type="DC", rare_markers="",
                              rare_rule=["cDC1", "migratory", "monocyte", "", "cDC2"]), index=x.index)
    myeloid.apply_review(x * 0, frame, labels, "lung")
    assert frame.myeloid_label.tolist() == ["DC", "DC", "DC2", "DC2", "DC2"]
    assert not frame.myeloid_applied.any()


def test_unsupported_or_incomplete_tissue_is_not_substituted():
    for tissue, missing in (("brain", []), ("lung", ["CD1C", "CLEC10A", "CD1E"])):
        with pytest.raises(ValueError):
            myeloid.describe(tissue, missing)


def test_tissue_evidence_methods_and_switch_back(monkeypatch, tmp_path):
    a, x = inputs()

    def predict(data, name, *args):
        return calls(data.obs_names), {"model": name, "input": "counts_to_log1p_cp10k"}

    monkeypatch.setattr(annotation, "predict", predict)
    step = annotation.S10Annotation()
    params = {"method": "rare_immune", "immune_tissue": "lung"}
    result = step.run(a, params, str(tmp_path))
    assert result.success, result.errors
    info = result.artifacts
    assert info["dc2_calls"] >= 1 and info["tissue_updates"] >= 1
    assert a.obs.celltypist_label.eq("Unknown").all()
    assert a.obs.celltypist_subtype.eq("Unknown").all()
    snap = {"completed_steps": [step.module_id],
            "step_results": {step.module_id: {"status": "success", "artifacts": info}}}
    for lang, expected in (("en", "lung"), ("zh", "肺与气道")):
        text = render_methods(snap, {}, lang=lang)
        assert expected in text and myeloid.VERSION in text and info["tissue_sha256"] in text
        assert ("resident macrophage" if lang == "en" else "驻留巨噬细胞") in text
    a.write_h5ad(tmp_path / "test.h5ad")
    restored = ad.read_h5ad(tmp_path / "test.h5ad")
    invalid = dict(params, cluster_key="myeloid_label")
    assert not step.run(restored, invalid, str(tmp_path / "invalid")).success
    assert "myeloid_label" in restored.obs
    assert step.run(restored, {"method": "rare_immune"}, str(tmp_path / "general")).success
    assert not set(myeloid.COLUMNS).intersection(restored.obs)
    assert "myeloid" not in restored.uns["scatelier_annotation"]["rare_review"]


def test_reference_targets_are_exact_and_ambiguous_proteins_are_excluded():
    script = Path(__file__).resolve().parents[2] / "scripts" / "fit_myeloid.py"
    fit = runpy.run_path(str(script))
    names = pd.Series(["Lymphoid DC", "cDC2", "Monocyte-derived Mph", "Monocytes", "DC1"])
    assert fit["atlas_targets"](names).tolist() == [
        "Other", "DC2", "Macrophages", "Monocytes", "Other"]
    with pytest.raises(ValueError, match="Missing atlas"):
        fit["atlas_targets"](pd.Series(["DC2", ""]))
    panel = ["CD19", "CD3-1", "CD1c", "CD64", "CD11c", "HLA-DR", "CD14", "CD303"]
    counts = pd.DataFrame(0, index=range(4), columns=panel + list(range(220)))
    counts.loc[0, ["CD1c", "CD11c", "HLA-DR"]] = 1
    counts.loc[1, ["CD14", "CD64", "CD11c"]] = 1
    counts.loc[2, "CD19"] = 1
    counts.loc[3, ["CD1c", "CD14", "CD64", "CD11c"]] = 1
    assert fit["protein_targets"](counts).tolist() == ["DC2", "Monocytes", "Other", "unlabeled"]
    with pytest.raises(ValueError, match="228"):
        fit["protein_targets"](counts.iloc[:, :-1])


def test_benchmark_fails_on_changed_truth_or_regression(tmp_path, monkeypatch):
    folder = Path(__file__).resolve().parents[2] / "scripts"
    monkeypatch.syspath_prepend(str(folder))
    run = runpy.run_path(str(folder / "check_myeloid.py"))["run"]
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"study": dict(baseline="before", candidate="after",
                                                  reference="truth", tissue="lung", matrix="matrix")}))
    (tmp_path / "matrix").write_text("test")
    (tmp_path / "before").write_text("cell_id,cell_type,celltypist_label,celltypist_subtype\n01,DC,DC,DC2\n1,Unknown,Unknown,Unknown\n2,DC,DC,Unknown\n")
    ref = tmp_path / "truth"
    ref.write_text("cell_id,donor,target\n1,b,DC2\n01,a,DC2\n2,a,unlabeled\n")
    candidate = tmp_path / "after"
    before = "cell_id,cell_type,celltypist_label,myeloid_label\n01,DC,DC,DC2\n2,DC,DC,DC2\n"
    candidate.write_text(before + "1,DC,Unknown,DC2\n")
    saved, errors = run(manifest)
    assert not errors and saved["study"]["known"] == 2
    assert saved["study"]["tasks"]["DC2"]["before"]["macro_f1"] == .5
    assert not run(manifest, saved)[1]
    candidate.write_text("cell_id,cell_type,celltypist_label,myeloid_label,myeloid_applied\n"
                         "01,DC,DC,DC2,False\n2,DC,DC,DC2,True\n1,DC,Unknown,DC2,False\n")
    with pytest.raises(ValueError, match="Changed calls"):
        run(manifest, saved)
    candidate.write_text(before.replace("2,DC,DC,DC2", "2,DC,DC,DC") + "1,DC,Unknown,DC2\n")
    assert not run(manifest, saved)[1]
    assert run(manifest, saved, exact=True)[1] == ["study/cell_labels"]
    candidate.write_text(before + "1,Unknown,Unknown,Unknown\n")
    assert "study/DC2/macro_f1" in run(manifest, saved)[1]
    assert "study/DC2/group_2/f1" in run(manifest, saved)[1]
    for bad in (before, before + "2,DC,DC,DC2\n", before + "1,DC,DC,DC2\n"):
        candidate.write_text(bad)
        with pytest.raises(ValueError):
            run(manifest, saved)
    ref.write_text("cell_id,donor,target\n01,a,DC2\n")
    with pytest.raises(ValueError, match="inputs changed"):
        run(manifest, saved)
