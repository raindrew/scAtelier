"""Scope gates must not confuse absent probes, ambient RNA and lineage evidence."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix, issparse

from scatelier.engine.shared import assay_panels as assay, immune_transfer as transfer, lineage_scope as scope


def test_receptor_corroboration_and_competing_programs():
    rows = [
        "S100A8 S100A9 FCN1 VCAN CD14",
        "FCGR3B CXCR2 CSF3R LST1 TYROBP",
        "FCGR3B CXCR2 CSF3R LST1 TYROBP MAFB CSF1R",
        "FCGR3B CXCR2 CSF3R LST1 TYROBP CD1C FCER1A",
        "FCGR3B CXCR2 CSF3R LST1 TYROBP CD3D CD3E",
        "FCGR3B",
        "FCGR3B CXCR1 LTF CAMP BPI CSF3R LST1 TYROBP",
        "KRT8 KRT7 KRT19 CDH1",
        "KRT8 KRT7 KRT19 CDH1 CD3D TRAC",
        "ALB APOA1",
        "COL1A1 DCN LUM COL3A1 PTPRC",
        "VWF CDH5 CLDN5 EMCN",
        "FCGR3B LTF CAMP BPI CSF3R LST1 TYROBP",
        "FCGR3B CXCR2 FPR1 LST1 TYROBP CD14 MAFB",
        "FCGR3B CXCR2 FPR1 LST1 TYROBP HLA-DPA1 HLA-DRB1",
        "FCGR3B CXCR2 FPR1 LST1 TYROBP FCN1 VCAN",
    ]
    x = pd.DataFrame(0., index=range(len(rows)), columns=transfer.GENES)
    for i, genes in enumerate(rows):
        x.loc[i, genes.split()] = 2.
    status, tissue, neut = scope.screen(x, set())
    assert status == "supported" and neut[neut].index.tolist() == [1, 6]
    assert tissue[tissue.isin(scope.STRUCTURAL)].to_dict() == {7: "epithelium", 11: "vascular"}
    assert tissue[tissue.eq("granulocyte_review")].index.tolist() == [2, 3, 4, 13, 14, 15]
    for gap in ({"CD14"}, {"VCAN"}, {"CEACAM8"}, set(scope.PANELS["presentation"])):
        state, program, call = scope.screen(x.drop(columns=list(gap)), gap)
        assert state == "granulocyte_gap" and not call.any()
        assert program[1] == "granulocyte_review" and program[12] == ""
    absent = {"CXCR1", "CXCR2", "CEACAM8"}
    status, tissue, neut = scope.screen(x.drop(columns=list(absent)), absent)
    assert status == "granulocyte_gap" and not neut.any() and tissue[7] == "epithelium"
    absent |= {"CD52", "CD53", "LCP1"}
    status, tissue, neut = scope.screen(x.drop(columns=list(absent)), absent)
    assert status == "both_gaps" and tissue.eq("").all() and not neut.any()


def test_guarded_labels_survive_transfer_and_cannot_be_recovered():
    x = pd.DataFrame(0., index=list("abcd"), columns=transfer.GENES)
    x.loc[["a", "b"], ["TYROBP", "LST1", "FCGR3B", "CXCR2", "FPR1"]] = 2.
    x.loc[["c", "d"], ["VWF", "CDH5", "CLDN5", "EMCN"]] = 2.
    rows = pd.DataFrame(dict(cell_type=["Monocytes", "DC2", "Monocytes", "Unknown"],
                             rare_rule=["", "cDC2", "", ""]), index=x.index)
    models = pd.DataFrame(dict(confidence=.99, label="Monocytes", prediction="Monocytes",
                               score_gap=.6), index=x.index)
    transfer.review(x, rows, models, models, models, set())
    assert rows.cell_type.tolist() == ["Granulocytes", "DC2", "Unknown", "Unknown"]
    assert rows.transfer_reason.tolist() == ["granulocyte", "retained", "structural_evidence", "scope_hold"]
    assert "CXCR2" in rows.transfer_markers["a"] and "CLDN5" in rows.transfer_markers["c"]
    stats = scope.summary(rows)
    comp = rows.cell_type.value_counts().to_dict()
    assert scope.valid(stats, comp, 1)
    assert not scope.valid(dict(stats, withheld=2), comp, 1)
    assert not scope.valid(dict(stats, granulocytes=2), comp, 1)
    assert not scope.valid(dict(stats, supported=False), comp, 1)
    assert not scope.valid(dict(stats, sparse=1), comp, 1)


def test_sparse_warning_does_not_change_labels_or_competing_signals():
    x = pd.DataFrame(0., index=list("abcd"), columns=transfer.GENES)
    x.loc["a", "CD14"] = 2.
    rows = pd.DataFrame(dict(cell_type=["Monocytes", "Macrophages", "T cells", "Monocytes"],
                             lineage_signal=["", "", "", "granulocyte_review"]), index=x.index)
    before = rows.cell_type.copy()
    transfer.flag_sparse(x, rows)
    assert rows.cell_type.equals(before)
    assert rows.lineage_signal.tolist() == ["", "sparse_myeloid", "", "granulocyte_review"]


@pytest.mark.parametrize("sparse", [False, True])
def test_original_feature_sets_survive_outer_join_subset_and_reload(tmp_path, sparse):
    def make(prefix, names):
        x = np.array([[1, 0, 0], [1, 2, 0]], dtype=np.float32)
        return ad.AnnData(csr_matrix(x) if sparse else x, obs=pd.DataFrame(index=[prefix+"1", prefix+"2"]),
                          var=pd.DataFrame(index=names))

    a, b = make("a", ["X", "Y", "Z"]), make("b", ["Y", "X", "W"])
    a.var["feature_is_filtered"] = [False, False, True]
    merged = ad.concat([a, b], join="outer", merge="first", fill_value=0)
    assay.preserve(merged, [a, b])
    merged = merged[[3, 0, 2, 1], :].copy()
    merged.obs["sample"] = "renamed"
    merged.write_h5ad(tmp_path / "joint.h5ad")
    data = ad.read_h5ad(tmp_path / "joint.h5ad")
    assert data.var_names[data.var.feature_is_filtered].tolist() == ["Z"]
    groups = list(assay.panels(data))
    assert len(groups) == 2
    for rows, panel in groups:
        part = assay.subset(data, rows, panel)
        assert assay.KEY not in part.obs
        original = a if part.obs_names[0].startswith("a") else b
        assert set(part.var_names) == ({"X", "Y"} if original is a else {"X", "Y", "W"})
        # Dense outer joins can promote float32 in AnnData. Extraction must
        # preserve the joined dtype and recover the exact original values.
        assert part.obs_names.equals(data.obs_names[rows])
        assert part.var_names.equals(data.var_names[panel])
        expected = original[part.obs_names, part.var_names].X
        assert part.X.dtype == data.X.dtype and np.can_cast(expected.dtype, data.X.dtype, casting="safe")
        assert issparse(part.X) == issparse(expected) == sparse
        if sparse:
            assert (part.X != expected).nnz == 0
        else:
            np.testing.assert_array_equal(part.X, expected.astype(data.X.dtype), strict=True)
    bad = data.copy()
    bad.obs[assay.KEY] = -1
    with pytest.raises(ValueError):
        list(assay.panels(bad))
    data.obs[assay.KEY] = 0
    data.X = np.ones(data.shape)
    with pytest.raises(ValueError):
        assay.subset(data, *groups[0])
