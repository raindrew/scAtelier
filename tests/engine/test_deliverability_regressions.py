"""Deliverability regressions for large-data GUI defaults."""

import numpy as np
import pandas as pd
from anndata import AnnData

from scatelier.engine.modules.s06_cell_cycle import S06CellCycle
from scatelier.engine.modules.s09_markers import S09MarkerGenes
from scatelier.engine.shared.annotation import score_cluster_level
from scatelier.engine.shared.markers import S_GENES, G2M_GENES, schwannoma_major_markers, schwannoma_primary_labels


def test_cell_cycle_insufficient_markers_are_not_g1(tmp_path):
    data = AnnData(np.ones((4, 3), dtype=np.float32))
    result = S06CellCycle().run(data, output_dir=str(tmp_path))
    assert result.status == "warning"
    assert result.artifacts["phase_counts"] == {"Unknown": 4}
    assert data.obs["phase"].eq("Unknown").all()
    assert data.obs[["S_score", "G2M_score"]].isna().all().all()
    data.write_h5ad(tmp_path / "unscored.h5ad")


def test_missing_regression_inputs_do_not_replace_previous_results(tmp_path):
    for key in ("regress_cc", "regress_mt"):
        data = AnnData(np.ones((4, 3), dtype=np.float32))
        data.layers["lognorm"] = data.X * 2
        data.layers["regressed"] = data.X.copy()
        data.obs["phase"] = "S"
        result = S06CellCycle().run(data, {key: True}, output_dir=str(tmp_path))
        assert not result.success and result.errors
        assert data.obs["phase"].eq("S").all()
        np.testing.assert_array_equal(data.X, 1)
        np.testing.assert_array_equal(data.layers["regressed"], 1)


def test_cell_cycle_defaults_do_not_regress_large_matrices(tmp_path, monkeypatch):
    import scanpy as sc

    score = sc.tl.score_genes_cell_cycle

    def check_scoring(matrix, **kwargs):
        assert matrix.X.dtype == np.float64 and matrix.raw is None
        return score(matrix, **kwargs)

    monkeypatch.setattr(sc.tl, "score_genes_cell_cycle", check_scoring)
    genes = S_GENES[:6] + G2M_GENES[:6] + ["MT-CO1", "COL1A1"]
    rng = np.random.default_rng(7)
    adata = AnnData(
        X=rng.poisson(3, size=(40, len(genes))).astype(np.float32),
        obs=pd.DataFrame(index=[f"cell_{i}" for i in range(40)]),
        var=pd.DataFrame(index=genes),
    )
    adata.obs["pct_counts_mt"] = 1.0

    result = S06CellCycle().run(adata, params={}, output_dir=str(tmp_path))

    assert result.success
    assert result.artifacts["regressed"] == []
    assert result.adata.X.dtype == np.float32 and result.artifacts["scoring_dtype"] == "float64"
    assert {"phase", "S_score", "G2M_score"}.issubset(result.adata.obs.columns)


def test_marker_detection_defaults_to_hvg_scope(tmp_path):
    rng = np.random.default_rng(11)
    genes = [f"gene_{i}" for i in range(30)]
    X = rng.poisson(1, size=(18, 30)).astype(np.float32)
    X[:9, 0] += 10
    X[9:, 1] += 10
    adata = AnnData(
        X=np.log1p(X),
        obs=pd.DataFrame({"leiden": ["A"] * 9 + ["B"] * 9}),
        var=pd.DataFrame(index=genes),
    )
    adata.layers["lognorm"] = adata.X.copy()
    adata.var["highly_variable"] = [i < 6 for i in range(30)]
    adata.var["highly_variable_rank"] = list(range(30))

    result = S09MarkerGenes().run(
        adata,
        params={"min_pct": 0.0, "logfc_threshold": 0.0, "filter_genes": False, "max_marker_genes": 5},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.artifacts["gene_scope"] == "highly_variable"
    assert result.artifacts["n_rank_genes"] == 5
    markers = pd.read_csv(tmp_path / "09-markers" / "top_markers.csv")
    assert set(markers["names"]).issubset(set(genes[:6]))


def test_schwannoma_major_scoring_returns_primary_labels_and_details():
    genes = sorted({g for label in schwannoma_major_markers.values() for g in label})
    gene_index = {g: i for i, g in enumerate(genes)}
    clusters = ["fib"] * 5 + ["myeloid"] * 5 + ["tnk"] * 5 + ["schwann"] * 5
    X = np.zeros((len(clusters), len(genes)), dtype=np.float32)

    def boost(rows, marker_genes, value):
        for row in rows:
            for gene in marker_genes:
                if gene in gene_index:
                    X[row, gene_index[gene]] = value

    boost(range(0, 5), ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"], 6)
    boost(range(5, 10), ["LYZ", "CD68", "C1QA", "C1QB", "TYROBP"], 6)
    boost(range(10, 15), ["CD3D", "CD3E", "TRAC", "NKG7", "GNLY"], 6)
    boost(range(15, 20), ["SOX10", "S100B", "PLP1", "ERBB3", "NCAM1"], 6)

    adata = AnnData(
        X=X,
        obs=pd.DataFrame({"leiden": clusters}),
        var=pd.DataFrame(index=genes),
    )
    adata.layers["lognorm"] = adata.X.copy()

    mapping, scores, labels, support = score_cluster_level(
        adata,
        schwannoma_major_markers,
        cluster_key="leiden",
        primary_labels=schwannoma_primary_labels,
        return_details=True,
    )

    assert mapping == {
        "fib": "Fibroblast",
        "myeloid": "Macrophage_Myeloid",
        "schwann": "Schwann",
        "tnk": "T_NK",
    }
    assert {"cluster", "best_label", "annotation_label", "confidence"}.issubset(labels.columns)
    assert {"cluster", "Fibroblast", "Macrophage_Myeloid", "Schwann", "T_NK"}.issubset(scores.columns)
    assert {"group", "label", "n_marker_genes_detected", "mean_marker_pct"}.issubset(support.columns)
