"""Separate reference evidence must be optional, traceable and conservative."""

import sys
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules import s03_doublets, s10_annotation
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.shared import coexpression, dc2_atlas, myeloid
from scatelier.engine.shared.derived_state import discard_derived_state


def test_incomplete_tissue_panel_stops_before_any_model_access(tmp_path, monkeypatch):
    genes = sorted(set(myeloid.GENES) - {"HLA-DRA", "HLA-DPA1"})
    a = ad.AnnData(sparse.csr_matrix((2, len(genes))), var=pd.DataFrame(index=genes))
    a.obs["leiden"] = "0"
    monkeypatch.setattr(s10_annotation, "predict", lambda *args: pytest.fail("Unexpected model access"))
    result = s10_annotation.S10Annotation().run(
        a, {"method": "rare_immune", "immune_tissue": "lung"}, str(tmp_path))
    assert not result.success and "HLA-DRA" in result.errors[0]
    assert "myeloid_label" not in a.obs


def test_rank_mapping_is_order_and_scale_invariant_and_abstains():
    genes, labels, profiles, digest = dc2_atlas._reference()
    assert len(digest) == 64 and len(genes) == 118
    x = pd.DataFrame(profiles + 1, columns=genes, index=labels)
    x.loc["empty"] = 0
    x.loc["tie"] = 1
    result = pd.DataFrame(dict(myeloid_label="Unknown", myeloid_prediction="Other"), index=x.index)
    dc2_atlas.map_cells(x, result, set())
    assert result.atlas_label.tolist() == [*labels, "", ""]
    assert result.atlas_margin["DC2"] > 0 and result.atlas_margin["Classical"] < 0
    assert np.isnan(result.atlas_margin["empty"])
    repeated = result.iloc[::-1].copy()
    dc2_atlas.map_cells(x.iloc[::-1, ::-1] * 10, repeated, set())
    pd.testing.assert_frame_equal(result, repeated.iloc[::-1])
    dc2_atlas.map_cells(x, result, {"CD1C"})
    assert result.atlas_label.eq("").all() and result.atlas_margin.isna().all()


def test_atlas_never_overwrites_other_lineages_or_single_reference_calls():
    genes, labels, profiles, _ = dc2_atlas._reference()
    x = pd.DataFrame([profiles[list(labels).index("DC2")]] * 9, columns=genes).clip(lower=0)
    x[myeloid.COMPETING] = 0
    x[list(myeloid.RESIDENT)] = 0
    x["MRC1"] = 0
    fine = pd.DataFrame({"prediction": ["DC2"] * 7 + ["DC1", "Plasma cells"]})
    original = ["DC", "Unknown", "Monocytes", "Macrophages", "DC", "DC", "DC", "DC", "DC"]
    result = pd.DataFrame(dict(myeloid_label=original, rare_rule="", myeloid_prediction="DC2",
                               myeloid_applied=False, sorted_margin=.5, cell_type=original, rare_markers=""))
    result.loc[4, "rare_rule"] = "monocyte"
    result.loc[5, "myeloid_prediction"] = "Other"
    result.loc[6, "sorted_margin"] = .05
    myeloid._atlas_review(x, myeloid.features(x), result, fine, set())
    assert result.pre_atlas_label.tolist() == original
    assert result.index[result.atlas_applied].tolist() == [0, 1]
    assert result.myeloid_label.tolist() == ["DC2", "DC2", *original[2:]]
    assert result.cell_type[1] == "DC" and result.rare_rule[1] == "atlas:DC2"
    assert result.myeloid_applied.equals(result.atlas_applied)


def test_unexpected_coexpression_uses_counts_and_ignores_cell_order():
    x = np.zeros((1024, 40), dtype=int)
    x[:512, :20] = 2
    x[512:, 20:] = 2
    x[-1, :20] = 2
    before = x.copy()
    pct = coexpression.percentiles(x)
    assert pct[-1] > 99.75 and np.all(pct[:-1] < 51)
    np.testing.assert_array_equal(x, before)
    np.testing.assert_array_equal(pct, coexpression.percentiles(sparse.csr_matrix(x[::-1]))[::-1])
    assert coexpression.percentiles(x[:999]) is None
    assert coexpression.percentiles(x // 2) is None
    assert coexpression.percentiles(x[:, :30]) is None


@pytest.mark.parametrize("fraction,expected", [(0, 2), (.01, 1), (.09, 1), (.10, 0)])
def test_coexpression_limits(fraction, expected):
    n = 1000
    observed = np.linspace(0, 1, n)
    sim = observed.copy()
    ranks = observed * 100
    pct = np.zeros(n)
    pct[-3:] = [99, 99.8, 98]
    cross = np.zeros(n)
    cross[-3:] = [.7, .7, .90]
    primary = np.zeros(n, dtype=bool)
    recovered = primary.copy()
    joint = primary.copy()
    joint[-2:] = True

    def check(auc=.8):
        return coexpression.corroborate(pct, observed, sim, cross, ranks, primary, recovered, joint, fraction, auc)

    calls, flags = check()
    assert calls.sum() == expected and np.flatnonzero(flags).tolist() == [n - 3]
    assert not check(.79)[0].any()
    recovered[:10] = True
    assert not check()[0].any()
    recovered[:] = False
    pct[-3:] = 99.9
    joint[-3:] = True
    cross[-3:] = .95
    assert not check()[0].any()


@pytest.mark.parametrize("manual", [False, True])
def test_coexpression_calls_preserve_primary_and_filter_choice(tmp_path, monkeypatch, manual):
    observed = np.r_[np.linspace(.01, .09, 999), .24]

    class Primary:
        threshold_ = .8
        doublet_scores_sim_ = np.linspace(.1, .3, 1000)

        def scrub_doublets(self, **kwargs):
            return observed, observed > self.threshold_

        def call_doublets(self, threshold):
            return observed > threshold

    monkeypatch.setitem(sys.modules, "scrublet", SimpleNamespace(Scrublet=lambda *a, **kw: Primary()))
    monkeypatch.setattr(s03_doublets, "cross_scores", lambda x, ids: np.r_[np.zeros(999), .75])
    monkeypatch.setattr(coexpression, "percentiles", lambda x: np.r_[np.zeros(999), 99.95])
    a = ad.AnnData(sparse.csr_matrix(np.ones((1001, 5), dtype=int)))
    a.obs["sample"] = "a"
    a.obs["qc_pass"] = np.arange(1001) < 1000
    a.obs["qc_reason"] = ""
    a.obs["n_genes_by_counts"] = a.obs["total_counts"] = 5
    a.obs["pct_counts_mt"] = 0
    result = s03_doublets.S03DoubletDetection().run(a, {"score_threshold": .8 if manual else 0}, str(tmp_path))
    assert result.success and result.artifacts["coex_recovered"] == int(not manual)
    a.write_h5ad(tmp_path / "check.h5ad")
    a = ad.read_h5ad(tmp_path / "check.h5ad")
    assert a.obs.doublet_coex_call.isna().sum() == (1001 if manual else 1)
    assert not a.obs.scrublet_call.any()
    assert a.obs.doublet_recovered.sum() == int(not manual)
    assert not a.obs.doublet_candidate.any()
    assert S04FilterCells().run(a, {}, str(tmp_path)).adata.n_obs == 1000 - int(not manual)
    assert S04FilterCells().run(a, {"filter_recovered": False}, str(tmp_path)).adata.n_obs == 1000
    discard_derived_state(a, "s02_qc", {"s03_doublets"})
    assert not {"doublet_coex_pct", "doublet_coex_call"}.intersection(a.obs)


def test_methods_only_report_evidence_actually_used():
    inputs = {
        "s03_doublets": dict(tested_cells=1500, review_version="joint-v3", coex_cells=1500,
                             coex_version="coex-v1", coex_recovered=1),
        "s10_annotation": dict(method="rare_immune", atlas_version="atlas-v1", atlas_updates=2,
                               atlas_mapped=130, atlas_sha256=dc2_atlas.describe(set())["sha256"]),
    }
    snapshot = {"step_results": {k: {"status": "success", "artifacts": v} for k, v in inputs.items()},
                "completed_steps": list(inputs)}
    for lang in ("en", "zh"):
        text = render_methods(snapshot, {}, lang=lang)
        assert all(s in text for s in ("atlas-v1", "coex-v1", "118", "99.75", "10.1002/path.5751"))
    inputs["s10_annotation"]["atlas_missing"] = "CD1C"
    inputs["s03_doublets"]["coex_cells"] = 0
    text = render_methods(snapshot, {}, lang="en")
    assert "Atlas mapping skipped" in text and "coex-v1" not in text
