"""Scientific-correctness regressions for advanced analysis modules."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from matplotlib import pyplot as plt


def test_lr_permutation_uses_all_permutations_and_is_reproducible():
    from scatelier.engine.modules.s17_cellchat import run_lr_permutation_test

    adata = AnnData(
        X=np.array([[5.0, 0.0]] * 12 + [[0.0, 5.0]] * 12),
        obs=pd.DataFrame({"cell_type": ["A"] * 12 + ["B"] * 12}),
        var=pd.DataFrame(index=["L", "R"]),
    )
    kwargs = dict(
        lr_pairs=[("L", "R")],
        n_permutations=37,
        min_cells_per_group=10,
        max_cells_per_group=20,
    )

    first = run_lr_permutation_test(adata, **kwargs)
    second = run_lr_permutation_test(adata, **kwargs)

    pd.testing.assert_frame_equal(first.reset_index(drop=True), second.reset_index(drop=True))
    assert not first.empty
    assert first["p_value"].min() >= 1 / 38
    assert set(first["n_permutations"]) == {37}


def test_batch_dependency_failure_returns_warning_instead_of_crashing(monkeypatch, tmp_path):
    import scatelier.engine.modules.s07_batch as batch_mod

    rng = np.random.default_rng(4)
    adata = AnnData(
        X=rng.poisson(2, size=(30, 12)).astype(float),
        obs=pd.DataFrame({"sample": ["a"] * 15 + ["b"] * 15}),
        var=pd.DataFrame(index=[f"g{i}" for i in range(12)]),
    )

    def fake_pca_view(ad, hvg_number, n_pcs, random_seed=0):
        work = ad.copy()
        work.obsm["X_pca"] = rng.normal(size=(ad.n_obs, 3))
        ad.obsm["X_pca"] = work.obsm["X_pca"].copy()
        return work, 3

    monkeypatch.setattr(batch_mod, "_pca_working_view", fake_pca_view)
    monkeypatch.setattr(batch_mod.sc.pp, "neighbors", lambda ad, **kwargs: None)
    monkeypatch.setattr(
        batch_mod.sc.tl,
        "umap",
        lambda ad, **kwargs: ad.obsm.__setitem__("X_umap", rng.normal(size=(ad.n_obs, 2))),
    )
    monkeypatch.setattr(batch_mod.sc.pl, "umap", lambda *args, **kwargs: plt.figure())

    module = batch_mod.S07BatchCorrection()
    monkeypatch.setattr(
        module,
        "_run_harmony",
        lambda *args, **kwargs: (_ for _ in ()).throw(RuntimeError("harmonypy unavailable")),
    )
    result = module.run(
        adata,
        params={
            "batch_method": "Harmony",
            "batch_key": "sample",
            "hvg_number": 10,
            "n_pcs": 3,
            "dims": "1:3",
        },
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.status == "warning"
    assert result.artifacts["correction_performed"] is False
    assert not any("batch_after" in path for path in result.artifacts["figures"])
    assert module.parameters()["batch_method"].choices == ["Harmony", "BBKNN"]


def test_dpt_results_are_written_back_to_project_data(tmp_path):
    import scatelier.engine.modules.s16_trajectory as trajectory_mod

    rng = np.random.default_rng(8)
    adata = AnnData(
        X=np.log1p(rng.poisson(3, size=(12, 4))).astype(float),
        obs=pd.DataFrame({"cell_type": ["A"] * 6 + ["B"] * 6}),
        var=pd.DataFrame(index=[f"g{i}" for i in range(4)]),
    )
    adata.uns["neighbors"] = {}
    adata.obsm["X_umap"] = rng.normal(size=(12, 2))

    adata.obsm["X_pca"] = rng.normal(size=(12, 3))

    result = trajectory_mod.S18Trajectory().run(
        adata,
        params={"method": "DPT", "root_celltype": "A", "n_genes_trend": 2},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert "dpt_pseudotime" in result.adata.obs
    assert result.adata.uns["trajectory"]["method"] == "DPT"
    assert any(Path(path).name == "pseudotime.csv" for path in result.artifacts["tables"])


def test_clustering_reuses_bbknn_graph(monkeypatch, tmp_path):
    from scipy import sparse

    import scatelier.engine.modules.s08_clustering as clustering_mod

    rng = np.random.default_rng(14)
    adata = AnnData(
        X=rng.poisson(2, size=(40, 12)).astype(float),
        obs=pd.DataFrame({"sample": ["a"] * 20 + ["b"] * 20}),
        var=pd.DataFrame(index=[f"g{i}" for i in range(12)]),
    )
    adata.obsm["X_pca"] = rng.normal(size=(40, 6))
    adata.obsp["connectivities"] = sparse.eye(40, format="csr")
    adata.obsp["distances"] = sparse.eye(40, format="csr")
    adata.uns["neighbors"] = {
        "connectivities_key": "connectivities",
        "distances_key": "distances",
    }
    adata.uns["scatelier_batch"] = {
        "batch_method": "BBKNN",
        "correction_performed": True,
    }

    monkeypatch.setattr(
        clustering_mod.sc.pp,
        "neighbors",
        lambda *args, **kwargs: pytest.fail("BBKNN graph must not be overwritten"),
    )
    monkeypatch.setattr(
        clustering_mod.sc.tl,
        "leiden",
        lambda ad, **kwargs: ad.obs.__setitem__(
            "leiden", pd.Categorical(["0"] * 20 + ["1"] * 20)
        ),
    )
    monkeypatch.setattr(
        clustering_mod.sc.tl,
        "umap",
        lambda ad, **kwargs: ad.obsm.__setitem__("X_umap", rng.normal(size=(ad.n_obs, 2))),
    )
    monkeypatch.setattr(clustering_mod.sc.pl, "umap", lambda *args, **kwargs: plt.figure())

    result = clustering_mod.S08ClusteringUMAP().run(adata, output_dir=str(tmp_path))

    assert result.success
    assert result.artifacts["neighbor_graph"] == "BBKNN"
    assert result.artifacts["n_clusters"] == 2


def test_doublet_detection_keeps_sparse_input(monkeypatch, tmp_path):
    from scipy import sparse
    import scrublet

    from scatelier.engine.modules.s03_doublets import S03DoubletDetection

    class FakeScrublet:
        def __init__(self, counts, expected_doublet_rate):
            assert sparse.issparse(counts)
            self.n_cells = counts.shape[0]
            self.threshold_ = 0.2

        def scrub_doublets(self, **kwargs):
            return np.zeros(self.n_cells), np.zeros(self.n_cells, dtype=bool)

    monkeypatch.setattr(scrublet, "Scrublet", FakeScrublet)
    adata = AnnData(
        X=sparse.csr_matrix(np.ones((60, 50))),
        obs=pd.DataFrame({"sample": ["s1"] * 60}),
        var=pd.DataFrame(index=[f"g{i}" for i in range(50)]),
    )

    result = S03DoubletDetection().run(
        adata,
        params={"batch_key": "sample", "min_cells": 10, "n_prin_comps": 20},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert not result.warnings


def test_pseudobulk_uses_replicates_and_real_deseq2():
    pytest.importorskip("pydeseq2")
    from scatelier.engine.modules.s13_deg import S12DEG

    rng = np.random.default_rng(33)
    genes = [f"g{i}" for i in range(30)]
    matrices = []
    records = []
    obs_names = []
    for condition in ("Set1", "Set2"):
        for replicate in range(3):
            block = rng.poisson(3, size=(8, len(genes)))
            if condition == "Set1":
                block[:, :3] += rng.poisson(5, size=(8, 3))
            matrices.append(block)
            for cell in range(8):
                obs_names.append(f"{condition}_{replicate}_{cell}")
                records.append(
                    {
                        "sample": f"{condition}_{replicate}",
                        "condition": condition,
                        "cell_type": "T",
                    }
                )

    adata = AnnData(
        X=np.vstack(matrices).astype(float),
        obs=pd.DataFrame(records, index=obs_names),
        var=pd.DataFrame(index=genes),
    )
    adata.raw = adata.copy()
    cells_1 = adata.obs_names[adata.obs["condition"] == "Set1"].tolist()
    cells_2 = adata.obs_names[adata.obs["condition"] == "Set2"].tolist()

    result = S12DEG()._run_pseudobulk(adata, cells_1, cells_2, {}, alpha=0.05, params={"replicate_col": "sample", "min_cells_per_replicate": 3})

    assert {"names", "log2FC", "pvals", "pvals_adj"}.issubset(result.columns)
    assert float(result.set_index("names").loc["g0", "log2FC"]) > 0


def test_sctenifold_runtime_and_current_result_columns(tmp_path):
    pytest.importorskip("scTenifold")
    from scatelier.engine.modules.s18_knk import _infer_cols, run_knk_batch

    rng = np.random.default_rng(51)
    expression = pd.DataFrame(
        rng.poisson(3, size=(60, 40)).astype(float),
        index=[f"g{i}" for i in range(60)],
        columns=[f"c{i}" for i in range(40)],
    )
    audit = {}
    results = run_knk_batch(expression, ["g0", "g10"], str(tmp_path), audit=audit)

    assert "g0" in results
    assert audit["wild_type_fits"] == 1
    assert audit["targets"][1]["status"] == "failed"
    assert "no outgoing edges" in audit["targets"][1]["error"]
    columns = _infer_cols(results["g0"])
    assert columns["gene"] == "Gene"
    assert columns["padj"] == "adjusted p-value"
    assert (tmp_path / "scTenifoldKnk_KO_g0.csv").exists()


def test_celltypist_labels_are_voted_by_cluster(monkeypatch, tmp_path):
    from types import SimpleNamespace
    import celltypist
    from celltypist import models

    from scatelier.engine.modules.s10_annotation import run_celltypist_annotation

    adata = AnnData(
        X=np.ones((6, 3)),
        obs=pd.DataFrame(
            {"leiden": pd.Categorical(["0", "0", "0", "1", "1", "1"])},
            index=[f"c{i}" for i in range(6)],
        ),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    labels = pd.DataFrame(
        {
            "predicted_labels": ["T", "T", "B", "Mono", "Mono", "T"],
            "majority_voting": ["T", "T", "T", "Mono", "Mono", "Mono"],
        },
        index=adata.obs_names,
    )
    monkeypatch.setattr(models, "get_model_path", lambda name: str(tmp_path / name))
    monkeypatch.setattr(models, "download_models", lambda **kwargs: None)
    monkeypatch.setattr(models.Model, "load", lambda path: path)
    monkeypatch.setattr(
        celltypist,
        "annotate",
        lambda *args, **kwargs: SimpleNamespace(predicted_labels=labels),
    )

    mapping = run_celltypist_annotation(adata, cluster_key="leiden")

    assert mapping == {"0": "T", "1": "Mono"}
    assert list(adata.obs["celltypist_label"]) == ["T"] * 3 + ["Mono"] * 3


def test_gsea_accepts_scanpy_scores_without_circular_fallback(tmp_path):
    from scatelier.engine.modules.s14_gsea import S13GSEA
    from scatelier.engine.shared.comparison_state import publish_comparison

    output_dir = tmp_path / "outputs"
    deg_dir = output_dir / "13-deg"
    deg_dir.mkdir(parents=True)
    genes = [
        "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2",
        "CXCL10", "IRF7", "ACTB", "GAPDH", "RPLP0", "B2M", "VIM", "JUN",
        "FOS", "STAT1", "STAT2", "TYMP",
    ]
    pd.DataFrame(
        {"names": genes, "scores": np.linspace(5, -5, len(genes))}
    ).to_csv(deg_dir / "deg_test.csv", index=False)
    publish_comparison(output_dir, [deg_dir / "deg_test.csv"])
    module = S13GSEA()

    built_in = module._default_gene_sets(genes, min_size=5)
    result = module.run(
        params={
            "gmt_path": "",
            "ranking_metric": "Z",
            "permutation_num": 50,
            "min_size": 5,
            "max_size": 500,
            "fdr_threshold": 1.0,
            "topn_terms": 10,
        },
        output_dir=str(output_dir),
    )

    assert "Top_Ranked_Genes" not in built_in
    assert "Bottom_Ranked_Genes" not in built_in
    assert result.success
    assert result.artifacts["n_comparisons"] == 1


def test_cell_communication_runs_without_liana(tmp_path):
    from scatelier.engine.modules.s17_cellchat import S31CellChat

    genes = ["CXCL12", "CXCR4", "CCL2", "CCR2"]
    adata = AnnData(
        X=np.array([[5, 0, 4, 0]] * 12 + [[0, 5, 0, 4]] * 12, dtype=float),
        obs=pd.DataFrame({"cell_type": ["Sender"] * 12 + ["Receiver"] * 12}),
        var=pd.DataFrame(index=genes),
    )
    result = S31CellChat().run(
        adata,
        params={
            "celltype_col": "cell_type",
            "use_cellchat_r": False,
            "run_liana": False,
            "n_permutations": 50,
            "min_cells_per_group": 10,
            "max_cells_per_group": 100,
            "top_n_pairs": 10,
        },
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.artifacts["liana_done"] is False
    assert "Python LR permutation" in result.messages[0]


def test_cellchat_r_export_uses_expected_metadata_and_lognorm(monkeypatch, tmp_path):
    from scatelier.engine.modules.s17_cellchat import S31CellChat
    from scatelier.engine.rbridge.manager import RManager

    genes = ["CXCL12", "CXCR4", "CCL2", "CCR2"]
    counts = np.array([[5, 0, 4, 0]] * 12 + [[0, 5, 0, 4]] * 12, dtype=float)
    adata = AnnData(
        X=counts * 3,
        obs=pd.DataFrame({"reviewed_label": ["Sender"] * 12 + ["Receiver"] * 12}),
        var=pd.DataFrame(index=genes),
    )
    adata.layers["lognorm"] = counts
    captured = {}

    monkeypatch.setattr(RManager, "available", property(lambda self: True))

    def fake_run(self, script_name, args=None, timeout=1800, cwd=None):
        captured["script"] = script_name
        captured["expr"] = pd.read_csv(args[0], index_col=0)
        captured["meta"] = pd.read_csv(args[1], index_col=0)
        pd.DataFrame({"source": ["group0000"], "target": ["group0001"], "ligand": ["CXCL12"],
            "receptor": ["CXCR4"], "prob": [.1], "pval": [.01]}).to_csv(Path(args[2]) / "cellchat_comm_prob.csv", index=False)
        pd.DataFrame({"package_version": ["mock"], "nboot": [50], "random_seed": [123], "min_cells": [10]}).to_csv(Path(args[2]) / "cellchat_backend_info.csv", index=False)

    monkeypatch.setattr(RManager, "run", fake_run)
    result = S31CellChat().run(
        adata,
        params={
            "celltype_col": "reviewed_label",
            "use_cellchat_r": True,
            "run_liana": False,
            "n_permutations": 50,
            "min_cells_per_group": 10,
        },
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.artifacts["cellchat_done"] is True
    assert captured["script"] == "cellchat_v2"
    assert list(captured["meta"].columns) == ["celltype"]
    np.testing.assert_allclose(captured["expr"].to_numpy(), counts[adata.obs_names.get_indexer(captured["expr"].columns)].T)


def test_h5ad_load_preserves_existing_sample_metadata(tmp_path):
    from scatelier.engine.modules.s01_load import S01LoadData

    source = tmp_path / "source.h5ad"
    adata = AnnData(
        X=np.ones((4, 3)),
        obs=pd.DataFrame(
            {
                "sample": ["P1", "P1", "P2", "P2"],
                "group": ["control", "control", "case", "case"],
            },
            index=[f"barcode_{i}" for i in range(4)],
        ),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    adata.write_h5ad(source)

    result = S01LoadData().run(
        params={
            "samples": [
                {"name": "uploaded", "data_path": str(source), "data_type": "h5ad", "group": "uploaded"}
            ]
        }
    )

    assert result.success
    assert list(result.adata.obs["sample"]) == ["P1", "P1", "P2", "P2"]
    assert list(result.adata.obs["group"]) == ["control", "control", "case", "case"]
    assert list(result.adata.obs_names) == [f"barcode_{i}" for i in range(4)]


def test_normalization_preserves_counts_across_reruns(tmp_path):
    from scatelier.engine.modules.s05_normalize import S05NormalizeHVG

    rng = np.random.default_rng(71)
    counts = rng.poisson(3, size=(40, 30)).astype(float)
    adata = AnnData(
        X=counts.copy(),
        obs=pd.DataFrame(index=[f"c{i}" for i in range(40)]),
        var=pd.DataFrame(index=[f"g{i}" for i in range(30)]),
    )
    (tmp_path / "01-qc").mkdir()
    module = S05NormalizeHVG()
    params = {"target_sum": 10000, "n_hvg": 15, "hvg_flavor": "seurat"}

    first = module.run(adata, params=params, output_dir=str(tmp_path))
    second = module.run(first.adata, params=params, output_dir=str(tmp_path))

    np.testing.assert_allclose(first.adata.layers["counts"], counts)
    np.testing.assert_allclose(second.adata.layers["counts"], counts)
    np.testing.assert_allclose(first.adata.X, second.adata.X)


def test_liana_consensus_backend_runs_with_current_api(tmp_path):
    li = pytest.importorskip("liana")
    from scatelier.engine.modules.s17_cellchat import S31CellChat

    resource = li.rs.select_resource("consensus")
    genes = pd.unique(resource[["ligand", "receptor"]].to_numpy().ravel())[:300].tolist()
    rng = np.random.default_rng(81)
    adata = AnnData(
        X=rng.poisson(2, size=(60, len(genes))).astype(float),
        obs=pd.DataFrame({"cell_type": ["A"] * 30 + ["B"] * 30}),
        var=pd.DataFrame(index=genes),
    )

    result = S31CellChat().run(
        adata,
        params={
            "celltype_col": "cell_type",
            "use_cellchat_r": False,
            "run_liana": True,
            "n_permutations": 50,
            "min_cells_per_group": 10,
            "max_cells_per_group": 100,
            "top_n_pairs": 10,
        },
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.artifacts["liana_done"] is True
    assert any(Path(path).name == "LIANA-Consensus_Dotplot.pdf" for path in result.artifacts["figures"])
    assert any("hypotheses" in warning for warning in result.warnings)
