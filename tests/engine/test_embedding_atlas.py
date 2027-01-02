"""Frozen donor atlas: opt-in loading, input normalization and conservative arbitration."""

from contextlib import contextmanager
import hashlib

import anndata as ad
import httpx
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from scatelier.engine.shared import embedding_atlas as atlas, immune_transfer, scimilarity as model


def test_verify_download_and_cached_bytes(tmp_path, monkeypatch):
    monkeypatch.setenv("SCATELIER_MODELS", str(tmp_path))
    name = "gene_order.tsv"
    raw = b"A\nB\n"
    monkeypatch.setitem(model.FILES, name, (len(raw), hashlib.sha256(raw).hexdigest()))
    payload = []

    @contextmanager
    def stream(method, url, **kwargs):
        assert url == model.URL + name and method == "GET"
        yield httpx.Response(200, content=payload.pop(), request=httpx.Request(method, url))

    monkeypatch.setattr(httpx, "stream", stream)
    for broken in [raw + b"x", raw[:-1], raw[::-1]]:
        payload.append(broken)
        with pytest.raises(ValueError):
            model._verified(name)
        assert not list(model.folder().iterdir())
    payload.append(raw)
    assert model._verified(name) == raw
    assert model._verified(name) == raw
    assert model.missing() == ["encoder.ckpt"]
    (model.folder() / name).write_bytes(raw[::-1])
    with pytest.raises(ValueError):
        model._verified(name)


def test_local_fit_surfaces_a_hidden_lineage_gap():
    obs = pd.DataFrame(dict(cell_type=["Monocytes"] * 40 + ["Macrophages"] * 60,
                            deep_fit=["distant"] * 35 + ["matched"] * 65,
                            deep_review=[""] * 35 + ["agree"] * 65))
    obs["deep_label"] = obs.cell_type
    fit = atlas.summary(obs, {})
    assert fit["matched"] == 65
    assert list(atlas.limited_labels(fit, obs.cell_type.value_counts())) == [("Monocytes", 5, 40)]


def test_aligned_normalization_and_panel_coverage():
    x = np.array([[6., 1., 3.], [0., 5., 0.]])
    columns = np.array([2, -1, 0])
    result, detected, fraction = model.align(csr_matrix(x), "counts_to_log1p_cp10k", columns, width=3)
    np.testing.assert_allclose(fraction, [.9, 0])
    np.testing.assert_array_equal(detected, [2, 0])
    np.testing.assert_allclose(np.expm1(result.toarray()), [[10000/3, 0, 20000/3], [0, 0, 0]], rtol=1e-6)
    log = np.log1p(x * 10000 / x.sum(axis=1, keepdims=True))
    converted, _, _ = model.align(log, "lognorm", columns, width=3)
    np.testing.assert_allclose(converted.toarray(), result.toarray(), rtol=1e-6)
    for bad in (np.array([0, 0, -1]), np.array([1, -1, 3]), np.array([0, 1])):
        with pytest.raises(ValueError):
            model.align(x, "counts_to_log1p_cp10k", bad, width=3)
    for bad in (x, -x, x * np.nan):
        with pytest.raises(ValueError):
            model.align(bad, "X", columns)


def test_inference_and_two_donor_gate(monkeypatch):
    groups, labels, centers = atlas.reference()
    assert len(set(groups)) == 32
    assert centers.shape == (len(labels), 128)
    assert not centers.flags.writeable
    vectors = model.encode(csr_matrix([[1., -1.]]),
                           ([(np.eye(2), 0., 1., 0., .5)], np.eye(2), 0.))
    np.testing.assert_allclose(vectors, [[2 / np.sqrt(5), -1 / np.sqrt(5)]])
    # Two very close centers of the same donor cannot confirm each other.
    scores = np.array([[.97, .96, .91, .90], [.97, .96, .89, .88], [.97, .96, .91, .91],
                       [.97, .96, .96, .959], [.92, .91, .90, .82]])
    ref = np.array([0, 0, 1, 2]), np.array(["A", "A", "A", "B"]), scores.T
    matches = atlas.nearest(np.eye(len(scores)), ref)
    assert list(matches[-1]) == ["matched", "ambiguous", "ambiguous", "ambiguous", "distant"]
    data = ad.AnnData(csr_matrix([[1., 1., 0.], [0., 1., 1.], [0., 0., 0.]]))
    monkeypatch.setattr(model, "gene_order", lambda: data.var_names[:2])
    monkeypatch.setattr(model, "_layers", lambda: None)
    monkeypatch.setattr(model, "encode", lambda block, _: centers[:block.shape[0]])
    monkeypatch.setattr(atlas, "MIN_PANEL", 2)
    monkeypatch.setattr(atlas, "MIN_DETECTED", 1)
    mapped, info = atlas.map_cells(data, data.var_names, "counts_to_log1p_cp10k", block_size=2)
    assert info["features"] == 2
    assert mapped.deep_label.iloc[0] == labels[0]
    assert mapped.deep_fit.tolist()[1:] == ["shallow", "shallow"]
    assert mapped.deep_similarity.iloc[1:].isna().all()


@pytest.mark.parametrize("missing", [set(), {"C1QC", "FCN1"}])
def test_preserve_scope_rejection_rare_calls_mixed_programs_and_missing_probes(missing):
    n = 10
    mono, macro = "Monocytes", "Macrophages"
    idx = pd.Index([str(i) for i in range(n)])
    rows = pd.DataFrame(dict(cell_type=[macro, mono, "Unknown", "Unknown", *([macro] * 6)],
                             axis_review="", label_support=.8, rare_rule="", structural_signal=False,
                             transfer_reason="retained", label_check="low"), index=idx)
    rows["axis_before"] = rows.cell_type
    rows.loc["3", "transfer_reason"] = "weak_support"
    rows.loc["4", "structural_signal"] = True
    rows.loc["5", "rare_rule"] = "monocyte"
    rows.loc["6", "axis_before"] = mono
    x = pd.DataFrame(0, index=idx, columns=immune_transfer.GENES)
    x[["LST1", "TYROBP", "S100A8", "VCAN", "C1QA"]] = 1
    x.loc["1", ["C1QB", "APOE", "VCAN", "S100A8"]] = [1, 1, 0, 0]
    x.loc["7", "C1QB"] = 1
    x.loc["8", "S100A8"] = 0
    broad = pd.DataFrame(dict(prediction=mono), index=idx)
    mapping = pd.DataFrame(dict(deep_fit="matched", deep_label=mono), index=idx)
    mapping.loc["1", "deep_label"] = macro
    mapping.loc["9", "deep_fit"] = "ambiguous"
    with pytest.raises(ValueError):
        atlas.review(x, rows, broad, mapping.iloc[::-1], missing)
    atlas.review(x, rows, broad, mapping, missing)
    assert rows.deep_review.iloc[3:9].eq("conflict").all()
    assert rows.deep_review.iloc[9] == ""
    assert rows.cell_type.iloc[3:].equals(rows.deep_before.iloc[3:])
    if missing:
        assert rows.cell_type.equals(rows.deep_before)
    else:
        assert rows.deep_review.iloc[:3].tolist() == ["switch", "switch", "provisional"]
        assert rows.cell_type.iloc[:3].tolist() == [mono, macro, mono]
        assert rows.label_support.iloc[:3].isna().all()
        assert rows.label_check.iloc[:3].eq("").all()
