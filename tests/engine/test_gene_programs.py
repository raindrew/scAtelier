"""Gene-set mapping, controlled failures, rank scoring and audit round trips."""

import json

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
import scanpy as sc

from scatelier.engine.modules.s11_module_scores import S11ModuleScores
from scatelier.engine.shared.gene_sets import read_gene_sets, resolve_gene_sets


def data():
    values = np.log1p(np.random.default_rng(12).poisson(1, (50, 80))).astype(np.float32)
    value = anndata.AnnData(sparse.csr_matrix(values),
        var=pd.DataFrame({"gene_symbols": [f"GENE{i}" for i in range(80)]}, index=[f"ENS{i}" for i in range(80)]))
    value.layers["lognorm"] = value.X.copy()
    value.obs["cell_type"] = ["A"] * 25 + ["B"] * 25
    value.obsm["X_umap"] = np.random.default_rng(1).normal(size=(50, 2))
    return value


def gene_file(tmp_path, name="Program / example"):
    path = tmp_path / "programs.gmt"
    path.write_text(name + "\tdescription\tGENE0\tGENE1\tGENE2\tABSENT\n")
    return path


def test_preset_renames_distinguish_filtered_and_absent_symbols():
    var = pd.DataFrame(index=["ATP5F1A", "X", "Y"])
    queries = {"set": ["ATP5A1", "ATP5B", "X", "Y", "L"]}
    selected, (record,) = resolve_gene_sets(var, queries, preset=True, removed=["ATP5F1B"])
    assert selected["set"] == ["ATP5F1A", "X", "Y"]
    assert record["symbol_updates"] == {"ATP5A1": "ATP5F1A"}
    assert record["removed_by_filter"] == ["ATP5B"] and record["not_found_before_filter"] == ["L"]
    selected, (custom,) = resolve_gene_sets(var, queries)
    assert not selected and not custom["symbol_updates"] and custom["not_found_before_filter"] is None
    var["gene_symbol"] = ["A", "ATP5A1", "ATP5A1"]
    _, (record,) = resolve_gene_sets(var, queries, preset=True)
    assert record["ambiguous_symbols"] == ["ATP5A1"] and not record["symbol_updates"]


def test_gmt_parser_rejects_duplicate_names_and_malformed_rows(tmp_path):
    path = gene_file(tmp_path)
    assert read_gene_sets(path)["Program / example"][:3] == ["GENE0", "GENE1", "GENE2"]
    path.write_text("duplicate\td\tA\nduplicate\td\tB\n")
    with pytest.raises(ValueError, match="Duplicate"):
        read_gene_sets(path)
    path.write_text("not a tab separated GMT")
    with pytest.raises(ValueError, match="GMT line"):
        read_gene_sets(path)


def test_mapping_keeps_exact_ids_and_excludes_ambiguous_aliases():
    var = pd.DataFrame({"gene_symbols": ["A", "B", "DUP", "DUP"]}, index=["ENS1", "ENS2", "ENS3", "ENS4"])
    sets, coverage = resolve_gene_sets(var, {"program": ["a", "B", "DUP", "ENS3", "absent"]})
    assert sets["program"] == ["ENS1", "ENS2", "ENS3"]
    assert coverage[0]["ambiguous_symbols"] == ["DUP"]
    assert coverage[0]["missing_symbols"] == ["absent"]


@pytest.mark.filterwarnings("error:The argument (score_name|use_raw) is deprecated:FutureWarning")
def test_scanpy_scores_match_direct_backend_and_h5ad_roundtrip(tmp_path):
    original = data()
    original.obs["score"] = -100
    path = gene_file(tmp_path)
    reference = anndata.AnnData(original.layers["lognorm"].copy(), obs=original.obs.copy(), var=original.var.copy())
    sc.tl.score_genes(reference, ["ENS0", "ENS1", "ENS2"], ctrl_size=3, n_bins=5, random_state=0)
    result = S11ModuleScores().run(original, {"gene_sets_gmt": str(path), "n_bins": 5}, str(tmp_path / "outputs"))
    assert result.success, result.errors
    column = original.uns["scatelier_module_scoring"]["score_columns"][0]
    np.testing.assert_allclose(original.obs[column], reference.obs.score)
    assert (original.obs["score"] == -100).all()
    assert "_temporary_score" not in original.obs
    assert "/" not in column
    np.testing.assert_array_equal(original.X.toarray(), original.layers["lognorm"].toarray())
    original.write_h5ad(tmp_path / "scored.h5ad")
    restored = anndata.read_h5ad(tmp_path / "scored.h5ad")
    assert restored.uns["scatelier_module_scoring"]["set_names"][0] == "Program / example"
    evidence = json.loads((tmp_path / "outputs/11-module-scores/gene_set_evidence.json").read_text())
    assert evidence["coverage"][0]["missing_symbols"] == ["ABSENT"]
    assert evidence["gmt_sha256"] and evidence["feature_universe"] == 80


def test_summary_distinguishes_partial_and_unscored_programs(tmp_path, monkeypatch):
    from scatelier.engine.shared import i18n

    monkeypatch.setattr(i18n, "_current_language", "zh")
    path = gene_file(tmp_path)
    path.write_text(path.read_text() + "TooSmall\tdesc\tGENE1\tGENE2\tABSENT\n")
    result = S11ModuleScores().run(data(), {"gene_sets_gmt": str(path), "n_bins": 5}, str(tmp_path))
    assert result.success and result.artifacts["n_modules"] == 1
    assert "1/2" in result.messages[0] and "TooSmall" in result.messages[0]
    assert any("部分匹配" in w and "3/4" in w for w in result.warnings)
    assert any("未评分" in w and "2/3" in w for w in result.warnings)


def test_aucell_matches_direct_decoupler_with_raw_disabled(tmp_path):
    dc = pytest.importorskip("decoupler")
    original = data()
    path = gene_file(tmp_path)
    reference = anndata.AnnData(original.layers["lognorm"].copy(), obs=original.obs.copy(), var=original.var.copy())
    network = pd.DataFrame({"source": ["set_0000"] * 3, "target": ["ENS0", "ENS1", "ENS2"]})
    dc.mt.aucell(reference, network, tmin=3, raw=False, empty=False, bsize=128, n_up=8)
    original.raw = anndata.AnnData(sparse.csr_matrix(np.full(original.shape, 100.)), obs=original.obs.copy(), var=original.var.copy())
    result = S11ModuleScores().run(original, {"gene_sets_gmt": str(path), "score_method": "aucell", "aucell_top_fraction": .1}, str(tmp_path / "aucell"))
    assert result.success, result.errors
    column = original.uns["scatelier_module_scoring"]["score_columns"][0]
    np.testing.assert_array_equal(original.obs[column], reference.obsm["score_aucell"].iloc[:, 0])


def test_no_matching_genes_is_failure_not_success_with_zero_scores(tmp_path):
    original = data()
    path = tmp_path / "absent.gmt"
    path.write_text("absent\td\tNO1\tNO2\tNO3\n")
    columns = list(original.obs)
    result = S11ModuleScores().run(original, {"gene_sets_gmt": str(path)}, str(tmp_path / "outputs"))
    assert not result.success
    assert list(original.obs) == columns
    evidence = json.loads(open(result.artifacts["matching_evidence"]).read())
    assert evidence["coverage"][0]["missing_symbols"] == ["NO1", "NO2", "NO3"]


def test_late_scoring_failure_does_not_leave_partial_scores_in_input(tmp_path, monkeypatch):
    original = data()
    path = gene_file(tmp_path)
    path.write_text(path.read_text() + "second\td\tGENE4\tGENE5\tGENE6\n")
    calls = []

    def failing(work, *args, **kwargs):
        calls.append(True)
        work.obs["_temporary_score"] = 42
        if len(calls) > 1:
            raise RuntimeError("model failed")
    monkeypatch.setattr(sc.tl, "score_genes", failing)
    columns = list(original.obs)
    result = S11ModuleScores().run(original, {"gene_sets_gmt": str(path)}, str(tmp_path / "outputs"))
    assert not result.success and list(original.obs) == columns


def test_imported_normalized_expression_can_be_scored_before_annotation():
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.preflight import check_module_ready

    original = data()
    original.obs = pd.DataFrame(index=original.obs_names)
    original.obsm.clear()
    context = AnalysisContext(adata=original, completed_steps={"s01_load"})
    assert check_module_ready(S11ModuleScores(), context).ready
