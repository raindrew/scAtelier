"""Subset analysis must preserve expression scale, identity and failure semantics."""

import copy
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s12_subcluster import S16Subcluster, _expression_subset, run_subcluster_pipeline
import scatelier.engine.modules.s12_subcluster as submodule
from scatelier.engine.shared.annotation import score_cell_level
from scatelier.engine.shared.annotation_state import annotation_column, cluster_basis


@pytest.fixture
def population():
    rng = np.random.default_rng(42)
    counts = rng.poisson(1.2, size=(100, 120)).astype(np.float32)
    counts[:30, :10] += 8
    counts[30:60, 10:20] += 8
    data = anndata.AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame({
        "cell_type": ["T Cells"] * 60 + ["Vascular"] * 40,
        "leiden": ["0"] * 50 + ["1"] * 50,
    }, index=[f"c{i}" for i in range(100)]), var=pd.DataFrame(index=[f"g{i}" for i in range(120)]))
    data.layers["counts"] = data.X.copy()
    data.obsm["X_umap"] = rng.normal(size=(100, 2))
    return data


def test_pipeline_generates_new_umap_uses_only_hvgs_and_preserves_log_expression(population, monkeypatch):
    sizes = []
    original_scale = submodule.sc.pp.scale
    def scale(work, **options):
        sizes.append(work.n_vars)
        return original_scale(work, **options)
    monkeypatch.setattr(submodule.sc.pp, "scale", scale)
    mask = np.arange(100) < 60
    result, _ = run_subcluster_pipeline(population, mask, {}, n_hvg=40, n_pcs=10, cluster_key="subset", random_seed=11)
    expected = _expression_subset(population, mask)
    np.testing.assert_allclose(result.X.toarray(), expected.X.toarray())
    assert result.n_vars == 120 and sizes[0] < 120
    assert result.obsm["X_umap"].shape == (60, 2)
    assert np.isfinite(result.obsm["X_umap"]).all()
    assert "subset" in result.obs
    assert not np.array_equal(result.obsm["X_umap"], population.obsm["X_umap"][:60])


def test_raw_lognorm_is_never_normalized_twice_and_scaled_input_is_rejected(population):
    normalized = _expression_subset(population, np.ones(100, dtype=bool))
    normalized.raw = normalized
    result = _expression_subset(normalized, np.ones(100, dtype=bool))
    np.testing.assert_allclose(result.X.toarray(), normalized.X.toarray())
    assert not result.uns["scatelier_subcluster_preprocessing"]["normalized_from_counts"]
    scaled = normalized.copy()
    scaled.raw = None
    scaled.X.data[0] = -1
    with pytest.raises(ValueError, match="scaled residuals"):
        _expression_subset(scaled, np.ones(100, dtype=bool))


def test_small_or_unmatched_population_is_skipped_not_completed_and_sc_is_not_substring(population, tmp_path):
    before = population.obs.copy()
    result = S16Subcluster().run(population, {"lineages": "SC"}, str(tmp_path))
    assert result.success and result.status == "skipped" and not result.data_changed
    assert "0 matching cells" in result.warnings[0]
    pd.testing.assert_frame_equal(population.obs, before)


def test_missing_labels_fail_without_silently_rescoring(population, tmp_path):
    result = S16Subcluster().run(population, {"lineages": "T Cells", "annotation_col": "missing"}, str(tmp_path))
    assert not result.success and "no automatic relabeling" in result.errors[0]


def test_failed_subset_does_not_mutate_parent_or_report_success(population, tmp_path, monkeypatch):
    before = population.obs.copy()
    def fail(*args, **kwargs):
        raise RuntimeError("Graph failed")
    monkeypatch.setattr(submodule, "run_subcluster_pipeline", fail)
    result = S16Subcluster().run(population, {"lineages": "T Cells"}, str(tmp_path))
    assert not result.success and "Graph failed" in " ".join(result.errors)
    pd.testing.assert_frame_equal(population.obs, before)
    assert "scatelier_subclusters" not in population.uns


def test_success_saves_subset_ids_marker_evidence_and_independent_coordinates(population, tmp_path):
    original_obs, original_coords = population.obs.copy(), population.obsm["X_umap"].copy()
    result = S16Subcluster().run(population, {"lineages": "Vascular", "n_hvg": 500}, str(tmp_path))
    assert result.success, result.errors
    data = result.adata
    pd.testing.assert_frame_equal(population.obs, original_obs)
    np.testing.assert_array_equal(data.obsm["X_umap"], original_coords)
    pd.testing.assert_series_equal(data.obs.cell_type, population.obs.cell_type)
    assert data.X is population.X and data.layers["counts"] is population.layers["counts"]
    key, record = next(iter(data.uns["scatelier_subclusters"].items()))
    assert data.obs[key].notna().sum() == 40
    assert np.isfinite(data.obsm[record["embedding_key"]]).all(axis=1).sum() == 40
    assert (data.obs.loc[data.obs[key].notna(), "cell_type_fine"] == "Unknown").all()
    assert record["basis"] == cluster_basis(data, key)
    assert "marker_top" in record
    assert all(Path(path).is_file() for path in result.artifacts["figures"] + result.artifacts["tables"])
    data.write_h5ad(tmp_path / "saved.h5ad")
    reopened = anndata.read_h5ad(tmp_path / "saved.h5ad")
    assert key in reopened.obs and record["embedding_key"] in reopened.obsm


def test_subcluster_names_do_not_overwrite_broad_names_and_restore_without_new_checkpoint(population, tmp_path):
    context = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"), adata=population)
    context.commit_result("s08_clustering", StepResult.ok(adata=population))
    context.assign_cluster_name("leiden", "0", "Broad reviewed", cluster_basis(population, "leiden"))
    result = S16Subcluster().run(population, {"lineages": "Vascular"}, context.output_dir)
    context.commit_result("s12_subcluster", result)
    key = next(iter(context.adata.uns["scatelier_subclusters"]))
    cluster = str(context.adata.obs[key].dropna().iloc[0])
    checkpoint = dict(context.checkpoint_paths)
    before = context.adata.obs.scatelier_cell_type.copy()
    context.assign_cluster_name(key, cluster, "Reviewed subset", cluster_basis(context.adata, key))
    assert context.is_complete("s12_subcluster")
    assert context.checkpoint_paths == checkpoint
    pd.testing.assert_series_equal(context.adata.obs.scatelier_cell_type, before)
    restored = AnalysisContext.load_project_file(str(tmp_path))
    pd.testing.assert_series_equal(restored.adata.obs.scatelier_cell_type.astype(str), before.astype(str))
    assert "Reviewed subset" in restored.adata.obs[annotation_column(key)].values
    assert (restored.adata.obs.loc[restored.adata.obs[key].isna(), annotation_column(key)] == "Not_in_population").all()


def test_failed_subset_name_save_rolls_back_its_own_column_only(population, tmp_path, monkeypatch):
    key = "leiden_sub_test"
    population.obs[key] = ["0"] * 60 + [None] * 40
    context = AnalysisContext(project_dir=str(tmp_path), adata=population)
    context.commit_result("s08_clustering", StepResult.ok(adata=population))
    before = copy.deepcopy(context.to_dict())
    def fail():
        raise OSError("Disk full")
    monkeypatch.setattr(context, "save_project_file", fail)
    with pytest.raises(OSError, match="Disk full"):
        context.assign_cluster_name(key, "0", "Reviewed", cluster_basis(population, key))
    assert context.to_dict() == before
    assert annotation_column(key) not in population.obs


def test_sparse_cell_scores_read_marker_columns_only_and_prefer_lognorm(population, monkeypatch):
    population.layers["lognorm"] = population.X.copy()
    population.X = sparse.csr_matrix(population.shape)
    sizes = []
    original = sparse.csr_matrix.toarray
    def toarray(self, *args, **kwargs):
        sizes.append(self.shape[1])
        assert self.shape[1] <= 2
        return original(self, *args, **kwargs)
    monkeypatch.setattr(sparse.csr_matrix, "toarray", toarray)
    _, scores = score_cell_level(population, {"A": ["g0", "g1"], "B": ["g10", "g11"]}, auto_threshold=False)
    assert sizes == [2, 2] and scores.to_numpy().std() > 0


def test_rerun_removes_prior_owned_subset_metadata_but_not_global_labels(population, tmp_path):
    first = S16Subcluster().run(population, {"lineages": "Vascular"}, str(tmp_path))
    old = next(iter(first.adata.uns["scatelier_subclusters"]))
    second = S16Subcluster().run(first.adata, {"lineages": "T Cells"}, str(tmp_path))
    assert second.success
    assert old not in second.adata.obs and "X_umap_" + old not in second.adata.obsm
    pd.testing.assert_series_equal(second.adata.obs.cell_type, population.obs.cell_type)


def test_manual_labels_can_be_used_without_a_fake_automated_annotation_step(population):
    assert S16Subcluster().required_steps(population) == []


def test_marker_scores_resolve_singular_gene_symbol_and_ignore_ambiguous_aliases(population):
    population.var["gene_symbol"] = population.var_names
    population.var_names = [f"id{i}" for i in range(population.n_vars)]
    population.var.loc["id2", "gene_symbol"] = "g0"
    _, scores = score_cell_level(population, {"Ambiguous": ["g0", "g1"], "Present": ["g10", "g11"]}, auto_threshold=False)
    assert (scores.Ambiguous == 0).all()
    assert scores.Present.std() > 0


def test_exact_population_label_with_a_comma_is_not_split(population, tmp_path, monkeypatch):
    population.obs.loc[population.obs.cell_type == "T Cells", "cell_type"] = "T cells, naive"
    selected = []
    def record(data, mask, *args, **kwargs):
        selected.append(int(mask.sum()))
        raise RuntimeError("Stop after selection")
    monkeypatch.setattr(submodule, "run_subcluster_pipeline", record)
    result = S16Subcluster().run(population, {"lineages": "T cells, naive"}, str(tmp_path))
    assert not result.success and selected == [60]
    population.obs.loc["c0", "cell_type"] = "T_cells,naive"
    S16Subcluster().run(population, {"lineages": "T cells, naive"}, str(tmp_path))
    assert selected == [60, 59]


@pytest.mark.parametrize("value", [0, 1.5])
def test_invalid_count_source_cannot_create_a_plausible_subset(population, value):
    population.layers["counts"] = sparse.csr_matrix(np.full(population.shape, value))
    with pytest.raises(ValueError, match="no expression|noninteger"):
        _expression_subset(population, np.ones(population.n_obs, dtype=bool))
