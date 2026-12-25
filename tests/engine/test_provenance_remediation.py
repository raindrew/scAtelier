"""Source evidence, faithful citations and lossless annotation-schema migration."""

import hashlib
import importlib.util
import json
from pathlib import Path
from email.message import Message
from importlib import metadata
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest

from scatelier.engine.citations import candidate_references, generate_bibtex, registry
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.annotation_state import (
    ANNOTATION_COLUMN, LEGACY_ANNOTATION_COLUMN, cluster_basis,
    migrate_annotation_columns, migrate_annotation_parameters, restore_interactive_annotations,
)
from scatelier.engine.shared.markers import resource_provenance


ROOT = Path(__file__).resolve().parents[2]


def script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def labels():
    return anndata.AnnData(X=np.ones((3, 2)), obs=pd.DataFrame({"leiden": ["0", "0", "1"]}, index=["a", "b", "c"]))


def test_legacy_and_subset_annotations_migrate_once_with_serializable_evidence(labels, tmp_path):
    old = LEGACY_ANNOTATION_COLUMN
    labels.obs[old] = pd.Categorical(["T", "T", "Unknown"])
    labels.obs[old + "__leiden_sub_T"] = ["A", "B", "Not_in_population"]
    assert len(migrate_annotation_columns(labels)) == 2
    assert labels.obs[ANNOTATION_COLUMN].tolist() == ["T", "T", "Unknown"]
    assert labels.obs[ANNOTATION_COLUMN + "__leiden_sub_T"].tolist() == ["A", "B", "Not_in_population"]
    assert not migrate_annotation_columns(labels)
    target = tmp_path / "migration.h5ad"
    labels.write_h5ad(target)
    restored = anndata.read_h5ad(target)
    assert len(restored.uns["scatelier_schema_migrations"]["annotation_columns_v2"]) == 2
    assert old not in restored.obs


def test_conflicting_newer_labels_are_not_overwritten(labels):
    labels.obs[LEGACY_ANNOTATION_COLUMN] = ["Old", "Old", "Old"]
    labels.obs[ANNOTATION_COLUMN] = ["New", "New", "Unknown"]
    changes = migrate_annotation_columns(labels)
    assert changes[0]["action"] == "conflict_preserved"
    assert labels.obs[ANNOTATION_COLUMN].tolist() == ["New", "New", "Unknown"]
    assert labels.obs[changes[0]["to"]].tolist() == ["Old"] * 3
    assert LEGACY_ANNOTATION_COLUMN not in labels.obs


def test_identical_duplicate_is_removed_without_backup(labels):
    labels.obs[LEGACY_ANNOTATION_COLUMN] = ["T"] * 3
    labels.obs[ANNOTATION_COLUMN] = ["T"] * 3
    assert migrate_annotation_columns(labels)[0]["action"] == "identical_duplicate_removed"
    assert len(labels.obs.columns) == 2


def test_migration_does_not_bypass_membership_verification(labels):
    labels.obs[LEGACY_ANNOTATION_COLUMN] = ["Old"] * 3
    basis = cluster_basis(labels, "leiden")
    plugin = {"interactive_annotations": {"leiden": {"0": "Reviewed"}},
              "interactive_annotation_bases": {"leiden": basis}, "interactive_annotation_key": "leiden"}
    labels.obs["leiden"] = ["1", "0", "0"]
    assert restore_interactive_annotations(labels, plugin) == "outdated"
    assert ANNOTATION_COLUMN not in labels.obs and LEGACY_ANNOTATION_COLUMN not in labels.obs
    assert plugin["interactive_annotations"]["leiden"]["0"] == "Reviewed"


def test_saved_parameter_migration_changes_selectors_not_labels_or_free_text():
    old = LEGACY_ANNOTATION_COLUMN
    params = {"s12_subcluster": {"annotation_col": old, "lineages": old},
              "s16_trajectory": {"annotation_col": old + "__leiden_sub_T"}, "notes": old}
    migrate_annotation_parameters(params)
    assert params["s12_subcluster"]["annotation_col"] == ANNOTATION_COLUMN
    assert params["s16_trajectory"]["annotation_col"] == ANNOTATION_COLUMN + "__leiden_sub_T"
    assert params["s12_subcluster"]["lineages"] == old and params["notes"] == old


@pytest.mark.parametrize("backed", [False, True])
def test_old_project_reopens_without_rewriting_source_or_losing_labels(labels, tmp_path, backed):
    labels.obs[LEGACY_ANNOTATION_COLUMN] = ["T", "T", "Unknown"]
    source = tmp_path / "source.h5ad"
    labels.write_h5ad(source)
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    folder = tmp_path / "project"
    folder.mkdir()
    context = AnalysisContext(project_dir=str(folder), output_dir=str(folder / "outputs"),
        params={"s12_subcluster": {"annotation_col": LEGACY_ANNOTATION_COLUMN}})
    context.plugin_data = {"interactive_annotations": {"leiden": {"0": "T"}},
        "interactive_annotation_bases": {"leiden": cluster_basis(labels, "leiden")}, "interactive_annotation_key": "leiden"}
    if backed:
        context.browse_source = str(source)
    else:
        context.adata = labels
        context.save_checkpoint("loaded")
    context.save_project_file()
    loaded = AnalysisContext.load_project_file(str(folder))
    assert loaded.adata.obs[ANNOTATION_COLUMN].tolist() == ["T", "T", "Unknown"]
    assert LEGACY_ANNOTATION_COLUMN not in loaded.adata.obs
    assert loaded.params["s12_subcluster"]["annotation_col"] == ANNOTATION_COLUMN
    loaded.save_project_file()
    if backed:
        loaded.adata.close()
    again = AnalysisContext.load_project_file(str(folder))
    assert again.adata.obs[ANNOTATION_COLUMN].tolist() == ["T", "T", "Unknown"]
    if backed:
        again.adata.close()
    assert hashlib.sha256(source.read_bytes()).hexdigest() == digest


def test_anndata_citation_is_the_verified_publication_not_the_old_mixed_record():
    record = registry()["anndata"]
    assert record["DOI"] == "10.21105/joss.04371"
    bibtex = generate_bibtex({"anndata": "test"})
    assert "2024" in bibtex and "4371" in bibtex and "2021" not in bibtex
    assert record["metadata_source"].startswith("https://api.crossref.org/works/")


def test_missing_methods_and_original_method_papers_are_attributed():
    names = {name: "test" for name in ("scrublet", "harmonypy", "bbknn", "pydeseq2", "gseapy", "decoupler", "scib", "liana", "scTenifoldpy")}
    selected = candidate_references(names)["references"]
    assert {"scrublet", "harmonypy", "bbknn", "pydeseq2", "deseq2", "gseapy", "gsea", "decoupler", "scib", "liana", "sctenifoldknk", "sctenifoldpy"} <= set(selected)
    assert "proof of execution" in candidate_references(names)["scope"]


def test_external_r_and_algorithm_citations_follow_saved_successful_steps():
    state = {"completed_steps": ["s02_ambient", "s16_trajectory", "s17_cellchat", "s11_modules"],
        "params": {"s16_trajectory": {"method": "PAGA"}, "s11_modules": {"score_method": "aucell"}},
        "step_results": {"s17_cellchat": {"status": "warning", "artifacts": {"cellchat_done": True, "liana_done": False}}}}
    names = candidate_references({}, state)["references"]
    assert {"soupx", "paga", "cellchat", "decoupler", "aucell"} <= set(names)
    assert "dpt" not in names and "liana" not in names
    state["step_results"]["s17_cellchat"]["status"] = "failed"
    assert "cellchat" not in candidate_references({}, state)["references"]


def test_presets_export_exact_genes_and_content_hash_without_consensus_claims():
    for name, item in resource_provenance().items():
        assert item["status"] in {"project_curated_exploratory", "literature_linked_preset"}
        assert item["sha256"] == hashlib.sha256(json.dumps(item["genes"], sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        if name != "cell_cycle":
            assert item["references"] == []


def fake_distribution(tmp_path, name, requires=(), license="MIT"):
    path = Path(name) / "LICENSE"
    (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / path).write_text("Original copyright and license terms\n")
    info = Message()
    info["License-Expression"] = license
    return SimpleNamespace(metadata=info, version="1.0", requires=requires, files=[path], locate_file=lambda value: tmp_path / value)


def test_dependency_closure_handles_cycles_extras_markers_missing_packages_and_versions(tmp_path):
    tool = script("third_party_inventory")
    project = tmp_path / "pyproject.toml"
    project.write_text('[project]\ndependencies=["one[feature]>=2"]\n[project.optional-dependencies]\nfull=[]\n')
    distributions = {"one": fake_distribution(tmp_path, "one", ["two", "extra; extra == 'feature'", "ignored; python_version < '2'", "missing"]),
                     "two": fake_distribution(tmp_path, "two", ["one"]), "extra": fake_distribution(tmp_path, "extra")}
    def lookup(name):
        if name not in distributions:
            raise metadata.PackageNotFoundError(name)
        return distributions[name]
    report = tool.collect(project, lookup=lookup)
    items = {item["name"]: item for item in report["dependencies"]}
    assert set(items) == {"one", "two", "extra", "missing"}
    assert any("does_not_satisfy" in issue for issue in items["one"]["issues"])
    assert items["missing"]["status"] == "not_installed"
    bundle = tmp_path / "bundle"
    tool.write_bundle(report, bundle, lookup=lookup)
    assert (bundle / "one/one/LICENSE").read_text() == "Original copyright and license terms\n"
    (tmp_path / "one/LICENSE").write_text("changed")
    with pytest.raises(RuntimeError, match="changed"):
        tool.write_bundle(report, tmp_path / "tampered", lookup=lookup)


def test_owner_confirmation_and_no_dead_preprocessor():
    provenance = json.loads((ROOT / "docs/SOURCE_PROVENANCE.json").read_text())
    assert all(record["status"] in {"owner_confirmed", "documented_reference"} for record in provenance["records"])
    assert not (ROOT / "src/scatelier/engine/shared/preprocessing.py").exists()
    assert "shared.preprocessing" not in (ROOT / "packaging/macos/scatelier.spec").read_text()


def test_release_gate_does_not_treat_metadata_or_owner_statement_as_binary_clearance():
    report = script("provenance_check").check(ROOT)
    assert not report["release_allowed"]
    assert any("distribution_review" in item for item in report["blockers"])
    assert not any("source_origin_unresolved" in item for item in report["blockers"])


def test_content_baseline_detects_code_drift_without_inventing_git_history(tmp_path):
    tool = script("provenance_check")
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "SOURCE_PROVENANCE.json").write_text('{"records": []}')
    (docs / "THIRD_PARTY_INVENTORY.json").write_text('{"format_version": 2, "dependencies": []}')
    source = tmp_path / "src/package.py"
    source.parent.mkdir()
    source.write_text("x = 1\n")
    (docs / "SOURCE_BASELINE.json").write_text(json.dumps(tool.baseline(tmp_path)))
    report = tool.check(tmp_path)
    assert report["source_baseline_sha256"]
    assert not any("baseline" in item for item in report["blockers"])
    assert report["git_revision"] is None
    source.write_text("x = 2\n")
    assert "source_content_baseline_outdated" in tool.check(tmp_path)["blockers"]
