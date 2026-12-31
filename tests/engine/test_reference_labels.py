"""Protocol tests using synthetic classifier outputs, without downloads or model files."""
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from scatelier.engine.modules.s10_annotation import S10Annotation
from scatelier.engine.shared.annotation import score_cell_level, score_cluster_level
from scatelier.engine.shared.reference_labels import (
    EVIDENCE_COLUMNS, IMMUNE_MODELS, cluster_summary, predict, subtype_review,
)


@pytest.fixture
def sample(monkeypatch, tmp_path):
    import celltypist
    from celltypist import models

    data = anndata.AnnData(
        csr_matrix(np.full((10, 3), -2.0)),
        obs=pd.DataFrame({"leiden": ["5"] * 10}, index=[f"cell{i}" for i in range(10)]),
        var=pd.DataFrame({"gene_symbol": ["A", "B", "B"]}, index=["ENSG1", "ENSG2", "ENSG3"]),
    )
    data.layers["counts"] = csr_matrix([[1, 2, 3]] * 10)
    for name in IMMUNE_MODELS:
        (tmp_path / name).write_bytes(b"stub")
    monkeypatch.setattr(models, "get_model_path", lambda name: str(tmp_path / name))
    monkeypatch.setattr(models.Model, "load", lambda name: name)

    def classify(work, model, majority_voting):
        assert not majority_voting
        assert work.var_names.tolist() == ["A", "ENSG2", "ENSG3"]
        np.testing.assert_allclose(np.expm1(work.X).toarray().sum(axis=1), 1e4, rtol=1e-5)
        ids = work.obs_names[::-1]
        scores = pd.DataFrame(
            [[.32, .2] if key == "cell0" else [.91, .07] if int(key[-1]) < 7 else [.1, .8]
             for key in ids], index=ids,
            columns=["B", "Plasma"] if Path(model).name == IMMUNE_MODELS[0] else ["Memory", "IgG"],
        )
        return SimpleNamespace(predicted_labels=scores.idxmax(axis=1).to_frame("predicted_labels"),
                               probability_matrix=scores.iloc[::-1])

    monkeypatch.setattr(celltypist, "annotate", classify)
    return data


def test_graph_model_digest_checked_before_loading_weights(sample, monkeypatch):
    from celltypist import models
    monkeypatch.setattr(models.Model, "load", lambda _: pytest.fail("unverified model loaded"))
    with pytest.raises(ValueError):
        predict(sample, IMMUNE_MODELS[1], .75, expected_sha256="0" * 64)


def test_pair_review_is_conservative_and_aligned_by_id():
    broad = pd.Series(["A"] * 3 + ["B", "Unknown"] + ["A", "A", "B"] + ["A", "B"] * 3 + ["B"])
    fine = pd.Series(["majority"] * 5 + ["small"] * 3 + ["tie"] * 6 + ["Unknown"])
    assert subtype_review(broad, fine.iloc[::-1]).to_dict() == {3: "A"}
    assert subtype_review(broad.astype("category"), fine.astype("category")).to_dict() == {3: "A"}
    assert subtype_review(broad, fine.replace("majority", "Unknown")).empty


def test_review_table_preserves_original_predictions(sample, monkeypatch, tmp_path):
    import scatelier.engine.modules.s10_annotation as annotation

    def discordant(*args, **kwargs):
        calls, info = predict(*args, **kwargs)
        if args[1] == IMMUNE_MODELS[1]:
            calls.loc["cell9", ["label", "prediction"]] = "Memory"
        return calls, info

    monkeypatch.setattr(annotation, "predict", discordant)
    step = S10Annotation().run(sample, {"method": "pbmc_reference"}, str(tmp_path))
    assert step.success and step.artifacts["atypical_pairs"] == 1
    assert "atypical_pairs.csv" in step.artifacts["tables"]
    out = tmp_path / "10-annotation"
    unusual = pd.read_csv(out / "atypical_pairs.csv", index_col="cell_id")
    assert unusual.index.tolist() == ["cell9"]
    assert unusual.usual_broad_label.tolist() == ["B"]
    assert unusual.cell_type.tolist() == ["Plasma"]
    assert sample.obs.loc["cell9", "cell_type"] == "Plasma"
    assert unusual.celltypist_subtype.tolist() == ["Memory"]
    pairs = pd.read_csv(out / "subtype_pairs.csv")
    memory = pairs.loc[pairs.subtype == "Memory"]
    assert memory.loc[memory.usual, "broad"].tolist() == ["B"]
    assert set(memory.broad) == {"B", "Plasma"} and memory.pct.sum() == pytest.approx(100)
    assert "Unknown" not in set(pairs.subtype)
    assert len(pd.read_csv(out / "celltypist_evidence.csv")) == 10


def test_lineage_warning_does_not_reclassify_predictions(sample, monkeypatch, tmp_path):
    import scatelier.engine.modules.s10_annotation as annotation

    def lineage(*args, **kwargs):
        calls, info = predict(*args, **kwargs)
        if args[1] == IMMUNE_MODELS[0]:
            calls.loc["cell9", ["label", "prediction"]] = "B-cell lineage"
        return calls, info

    monkeypatch.setattr(annotation, "predict", lineage)
    result = S10Annotation().run(sample, {"method": "pbmc_reference"}, str(tmp_path))
    assert result.success and result.artifacts["b_lineage_cells"] == 1
    assert result.artifacts["lineage_review_pct"] == 10.0
    assert sample.obs.loc["cell9", "cell_type"] == "B-cell lineage"
    assert result.warnings


def test_blocks_match_whole_and_leave_source_unchanged(sample):
    before = sample.layers["counts"].copy()
    calls, meta = predict(sample, IMMUNE_MODELS[0], .5, block_size=3)
    pd.testing.assert_frame_equal(calls, predict(sample, IMMUNE_MODELS[0], .5)[0])
    assert meta["model_sha256"] == sha256(b"stub").hexdigest()
    assert calls.index.equals(sample.obs_names)
    assert calls.label.tolist() == ["Unknown"] + ["B"] * 6 + ["Plasma"] * 3
    assert calls.runner_up.iloc[0] == "Plasma"
    assert calls.score_gap.iloc[0] == pytest.approx(.12)
    assert (sample.layers["counts"] != before).nnz == 0
    assert np.all(sample.X.data == -2)


def test_mixed_clusters_keep_minorities_and_remove_obsolete_evidence(sample, tmp_path):
    sample.obsm["X_tsne"] = np.arange(20).reshape(10, 2).astype(float)
    step = S10Annotation().run(sample, {"method": "pbmc_reference"}, str(tmp_path))
    assert step.success, step.errors
    assert step.artifacts["mixed_clusters"] == ["5"]
    assert step.artifacts["mapping"] == {"5": "B"}
    assert step.artifacts["n_cell_types"] == 2
    assert step.artifacts["unassigned_subtypes"] == 1
    assert step.artifacts["atypical_pairs"] == 0
    assert "atypical_pairs.csv" not in step.artifacts["tables"]
    assert sample.obs.cell_type.tolist() == ["Unknown"] + ["B"] * 6 + ["Plasma"] * 3
    assert sample.obs.celltypist_subtype.tolist() == ["Unknown"] + ["Memory"] * 6 + ["IgG"] * 3
    out = tmp_path / "10-annotation"
    assert (out / "TSNE_CellTypes.pdf").is_file()
    assert (out / "TSNE_Subtypes.pdf").is_file()
    assert step.artifacts["rare_labels"] == {"Plasma": 3}
    assert pd.read_csv(out / "subtype_summary.csv").n_cells.sum() == sample.n_obs
    assert json.loads((out / "reference_model.json").read_text())["subtype_model"]["model"] == IMMUNE_MODELS[1]
    evidence = pd.read_csv(out / "celltypist_evidence.csv", index_col="cell_id")
    assert evidence.index.equals(sample.obs_names)
    assert evidence.celltypist_prediction.iloc[0] == "B"
    assert pd.read_csv(out / "cluster_composition.csv").cells.sum() == sample.n_obs
    step = S10Annotation().run(sample, {"method": "apply", "cluster_mapping_json": '{"5": "Reviewed"}'},
                               str(tmp_path / "review"))
    assert step.success and not set(EVIDENCE_COLUMNS).intersection(sample.obs.columns)


@pytest.mark.parametrize("bad", ["missing", "duplicate", "no_scores"])
def test_bad_second_model_leaves_no_partial_results(sample, monkeypatch, tmp_path, bad):
    import celltypist
    classify = celltypist.annotate

    def invalid(work, model, majority_voting):
        result = classify(work, model, majority_voting)
        if Path(model).name == IMMUNE_MODELS[1]:
            if bad == "duplicate":
                result.predicted_labels.index = ["same"] * len(work)
            elif bad == "missing":
                result.probability_matrix = result.probability_matrix.iloc[:-1]
            else:
                result.probability_matrix = None
        return result

    monkeypatch.setattr(celltypist, "annotate", invalid)
    step = S10Annotation().run(sample, {"method": "pbmc_reference"}, str(tmp_path))
    assert not step.success
    assert sample.obs.columns.tolist() == ["leiden"]
    assert "scatelier_annotation" not in sample.uns


def test_model_version_mismatch_is_visible_and_recorded(sample, monkeypatch, tmp_path):
    import warnings
    from sklearn.exceptions import InconsistentVersionWarning
    from celltypist import models

    def load(path):
        warnings.warn(InconsistentVersionWarning(estimator_name="Classifier", current_sklearn_version="1.9",
                                                 original_sklearn_version="0.24.1"))
        return path

    monkeypatch.setattr(models.Model, "load", load)
    with pytest.warns(InconsistentVersionWarning):
        result = S10Annotation().run(sample, {"method": "pbmc_reference"}, str(tmp_path))
    assert result.success and result.status == "warning"
    assert result.artifacts["sklearn_training"] == "0.24.1"
    assert any("0.24.1" in m for m in result.messages)
    assert all("0.24.1" not in w for w in result.warnings)
    assert any("Unknown" in w for w in result.warnings)
    with pytest.warns(InconsistentVersionWarning):
        notice = S10Annotation().run(sample, {"method": "pbmc_reference", "min_confidence": 0}, str(tmp_path))
    assert notice.status == "success" and not notice.warnings
    assert any("0.24.1" in m for m in notice.messages)


def test_model_and_scale_guardrails(sample):
    with pytest.raises(ValueError):
        predict(sample, "../custom.pkl", .5)
    with pytest.raises(ValueError):
        predict(sample, IMMUNE_MODELS[0], 1.1)
    del sample.layers["counts"]
    with pytest.raises(ValueError):
        predict(sample, IMMUNE_MODELS[0], .5)
    sample.X = csr_matrix(np.full(sample.shape, .7))
    with pytest.raises(ValueError):
        predict(sample, IMMUNE_MODELS[0], .5)


def test_unknown_counts_in_denominator_and_ties_have_no_winner():
    labels = pd.Series(["B", "B", "Unknown", "T", "Unknown"])
    mapping, agreement, table = cluster_summary(pd.Series(["a"] * 4 + ["b"]), labels)
    assert mapping == {"a": "Unknown", "b": "Unknown"}
    assert agreement.tolist() == [.5] * 4 + [0.]
    assert not table.mixed.any()


def test_cluster_panels_require_independent_support_without_changing_raw_scores(tmp_path):
    data = anndata.AnnData(
        csr_matrix([[10, 6, 5]] * 4 + [[0, 2, 0]] * 4 + [[0, 0, 1]] * 4, dtype=float),
        obs=pd.DataFrame({"leiden": list("000011112222")}, index=[f"c{i}" for i in range(12)]),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    panels = {"sparse": ["G1", "absent"], "supported": ["G2", "G3"]}
    mapping, scores, labels, support = score_cluster_level(data, panels, return_details=True)
    assert scores.iloc[0]["sparse"] > scores.iloc[0]["supported"]
    assert mapping == {"0": "supported", "1": "Unknown", "2": "Unknown"}
    assert labels.iloc[0]["raw_top_label"] == "sparse"
    assert labels.iloc[0]["confidence"] != "high"
    assert support["eligible"].sum() == 1
    result = S10Annotation().run(data, {"marker_set": "custom", "custom_markers_json": json.dumps(panels)},
                                 str(tmp_path))
    assert result.success and data.obs["cell_type"].iloc[0] == "sparse"


def test_tied_marker_panels_and_invalid_custom_input_abstain(sample, tmp_path):
    sample.obs["leiden"] = ["0"] * 5 + ["1"] * 5
    sample.X = csr_matrix([[10, 1, 0]] * 5 + [[0, 1, 0]] * 5)
    panels = {"first": ["ENSG1", "ENSG2"], "second": ["ENSG1", "ENSG2"]}
    mapping = score_cluster_level(sample, panels)
    assert set(mapping.values()) == {"Unknown"}
    mapping, _ = score_cell_level(sample, panels, auto_threshold=False)
    assert set(mapping.values()) == {"Unknown"}
    for panel in ("{}", "[]", '{"T": "ABC"}'):
        result = S10Annotation().run(sample, {"marker_set": "custom", "custom_markers_json": panel},
                                     str(tmp_path))
        assert not result.success
