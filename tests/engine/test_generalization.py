"""Cross-input invariants, independent of any particular public dataset."""

import runpy
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.modules.s09_markers import S09MarkerGenes
from scatelier.engine.modules.s10_annotation import S10Annotation
from scatelier.engine.modules.s15_gene_panel import S15GenePanel
from scatelier.engine.shared.annotation import score_cluster_level
from scatelier.engine.shared.input_profile import infer_species, input_profile, reference_error
from scatelier.engine.shared.qc import gene_symbols, validate_sample_column
from scatelier.engine.shared.samples import apply_cell_metadata, missing_labels
from scatelier.engine.skills import suggest_next


def matrix():
    data = ad.AnnData(sparse.csr_matrix(np.tile([[1, 0, 0], [0, 1, 1]], (10, 1)), dtype=float))
    data.obs["sample"] = ["a", "b"] * 10
    data.obs["leiden"] = ["0", "1"] * 10
    data.var_names = ["ENSMUSG00001", "ENSMUSG00002", "ENSMUSG00003"]
    data.var["feature_name"] = ["Mbp", "Gad1", "Gad2"]
    return data


def test_mixed_species_and_human_models(tmp_path):
    data = matrix()
    assert infer_species(data) == "mouse"
    data.obs["organism_ontology_term_id"] = "NCBITaxon:9606"
    assert infer_species(data) == "mixed"
    for method in ("rare_immune", "pbmc_reference", "celltypist"):
        result = S10Annotation().run(data, {"method": method}, str(tmp_path))
        assert result.errors == [reference_error(data, method)]
    assert not list(tmp_path.iterdir())
    data.var_names = ["Mbp", "Gad1", "Gad2"]
    del data.obs["organism_ontology_term_id"]
    assert infer_species(data) == "unknown"


def test_preview_respects_counts_layer_and_backed_data():
    data = matrix()
    data.obs["assay"] = "Smart-seq2"
    data.layers["counts"] = data.X.copy()
    data.X.data[:] = 0.5
    assert input_profile(data) == dict(species="mouse", assay="plate", libraries=2, counts="unchecked")
    del data.layers["counts"]
    assert input_profile(data)["counts"] == "non_counts"
    stub = SimpleNamespace(obs=data.obs, var_names=data.var_names, var=data.var, isbacked=True)
    assert input_profile(stub)["counts"] == "on_demand"


def test_metadata_alignment_and_duplicate_input_protection(tmp_path):
    data = matrix()[:2].copy()
    data.obs_names = ["001", "1"]
    path = tmp_path / "sheet.csv"
    path.write_text("cell,donor\n1,B\n001,A\n")
    apply_cell_metadata(data, path)
    assert data.obs.donor.tolist() == ["A", "B"]
    path = tmp_path / "source.h5ad"
    data.write_h5ad(path)
    inputs = [{"name": name, "data_path": str(path)} for name in ("first", "second")]
    result = S01LoadData().run(params={"samples": inputs})
    assert not result.success and "overlap" in result.errors[0]


@pytest.mark.parametrize("value", [" NaN ", " ", None, "unknown", "<NA>", "NULL"])
def test_missing_sample_is_not_a_replicate(value):
    data = matrix()
    data.obs.iloc[0, 0] = value
    assert missing_labels(data.obs["sample"]).sum() == 1
    assert input_profile(data)["libraries"] is None
    with pytest.raises(ValueError):
        validate_sample_column(data, {})


def test_suggestions_respect_observed_data_and_skips():
    done = ["s01_load", "s02_qc"]
    assert "s04_filter" in suggest_next(done, {"assay": "plate"})
    assert "s08_clustering" in suggest_next(done, {"counts": "on_demand"})
    assert "s03_doublets" not in suggest_next(done, {}, ["s03_doublets"])
    assert "counts" in suggest_next(["s01_load"], {"counts": "non_counts"})


def test_feature_names_fall_back_per_feature_without_changing_ids(tmp_path):
    data = matrix()
    data.var["gene_symbol"] = [" ", "nan", "Gad2"]
    assert list(gene_symbols(data)) == ["Mbp", "Gad1", "Gad2"]
    table = S09MarkerGenes()._add_gene_symbols(data, pd.DataFrame({"names": data.var_names}))
    assert table.display_name.tolist() == ["Mbp", "Gad1", "Gad2"]
    assert table.names.tolist() == list(data.var_names)
    data.obsm["X_umap"] = np.random.default_rng(8).normal(size=(len(data), 2))
    result = S15GenePanel().run(data, {"genes": "GAD1,ENSMUSG00002", "output_type": "umap"}, str(tmp_path))
    assert result.success and result.artifacts["feature_ids"] == ["ENSMUSG00002"]
    data.var["feature_name"] = ["Gad1", "Gad1", "Gad2"]
    assert not S15GenePanel().run(data, {"genes": "GAD1"}, str(tmp_path)).success


def test_broad_scoring_requires_independent_support_and_separation():
    data = matrix()
    assert S10Annotation().parameters()["marker_set"].default == "multi_tissue"
    markers = {"inhibitory": ["GAD1", "GAD2", "ABSENT"], "other": ["MBP", "GAD1"]}
    calls, scores, _, support = score_cluster_level(data, markers, require_enrichment=True, return_details=True)
    assert calls == {"0": "Unknown", "1": "inhibitory"}
    assert scores.loc[scores.cluster == "1", "inhibitory"].item() == pytest.approx(2/3)
    assert support.n_enriched_markers.max() == 2
    markers["close"] = ["GAD1", "GAD2", "OTHER"]
    assert score_cluster_level(data, markers, require_enrichment=True)["1"] == "Unknown"
    data.X = sparse.csr_matrix(np.tile([[1, 1, 0], [0, 1, 1]], (10, 1)))
    assert score_cluster_level(data, {"pair": ["GAD1", "GAD2"]}, require_enrichment=True)["1"] == "Unknown"


def test_agreement_counts_unassigned_and_filtered_cells():
    compare = runpy.run_path(str(Path(__file__).parents[2] / "scripts/check_annotation_agreement.py"))["compare"]
    ref = pd.DataFrame({"label": ["A", "B", "A", "Excluded"], "group": ["x", "y", "y", "x"]}, index=list("abcd"))
    decisions = pd.DataFrame({"retained": [True, True, False, True]}, index=ref.index)
    calls = pd.DataFrame({"cell_type": ["Unknown", "A", "A"]}, index=list("bad"))
    rows, _ = compare(ref, decisions, calls)
    assert rows.iloc[0].agreement == rows.iloc[0].coverage == .5
    assert rows.iloc[0].end_to_end == pytest.approx(1/3)
    assert rows.iloc[0].macro_f1 == .5
    with pytest.raises(ValueError, match="exactly"):
        compare(ref, decisions, calls.iloc[1:])
    with pytest.raises(ValueError, match="unique"):
        compare(ref, decisions, pd.concat([calls, calls]))
