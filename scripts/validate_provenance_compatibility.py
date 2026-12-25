"""Reopen real pre-migration projects without writing their data or manifests."""

import argparse
import copy
import json
from pathlib import Path

import pandas as pd

from scatelier.engine.context import AnalysisContext
from scatelier.engine.export_archive import sha256
from scatelier.engine.modules.s19_export import S19Export
from scatelier.engine.shared.annotation_state import (
    ANNOTATION_COLUMN, LEGACY_ANNOTATION_COLUMN, annotation_column,
    annotation_names, cluster_basis,
)


def validate(project, destination, branch=None):
    context = AnalysisContext.load_project_file(str(project), branch_id=branch)
    original_files = [project / "project.scatelier", *[context.checkpoint_path(key) for key in context.checkpoint_paths]]
    if context.browse_source:
        original_files.append(Path(context.browse_source))
    original_files = list(dict.fromkeys(original_files))
    before = {str(path): sha256(path) for path in original_files}
    names = {}
    for key in context.plugin_data.get("interactive_annotations", {}):
        mapping, status = annotation_names(context.adata, context.plugin_data, key)
        if status == "current":
            names[key] = {"mapping": mapping, "basis": cluster_basis(context.adata, key),
                          "values": context.adata.obs[annotation_column(key)].copy()}
    if not names:
        raise AssertionError("Select a saved project/branch containing verified reviewed names.")
    destination.mkdir(parents=True)
    clone = AnalysisContext(project_dir=str(destination), output_dir=str(destination / "outputs"),
        project_name="Provenance compatibility validation", params=copy.deepcopy(context.params),
        plugin_data=copy.deepcopy(context.plugin_data), browse_source=context.browse_source,
        browse_overlay=str(context._resolve_checkpoint(context.browse_overlay)) if context.browse_overlay else "",
        checkpoint_paths={key: str(context.checkpoint_path(key)) for key in context.checkpoint_paths},
        completed_steps={"s01_load"})
    clone.save_project_file()
    restored = AnalysisContext.load_project_file(str(destination))
    for key, expected in names.items():
        assert annotation_names(restored.adata, restored.plugin_data, key)[0] == expected["mapping"]
        pd.testing.assert_series_equal(restored.adata.obs[annotation_column(key)], expected["values"])
        assert cluster_basis(restored.adata, key) == expected["basis"]
    assert not any(str(column) == LEGACY_ANNOTATION_COLUMN or str(column).startswith(LEGACY_ANNOTATION_COLUMN + "__") for column in restored.adata.obs)
    checkpoints = dict(restored.checkpoint_paths)
    first_key = next(iter(names))
    first_cluster = next(iter(names[first_key]["mapping"]))
    restored.assign_cluster_name(first_key, first_cluster, names[first_key]["mapping"][first_cluster], names[first_key]["basis"])
    assert restored.checkpoint_paths == checkpoints
    reads_before = restored.adata.cache_stats.get("source_reads", 0) if restored.browse_source else None
    result = S19Export().run(restored.adata, {"include_source": False}, restored.output_dir)
    assert result.success
    citations = Path(result.artifacts["citations"]).read_text()
    assert "10.21105/joss.04371" in citations
    if restored.browse_source:
        assert restored.adata.cache_stats["source_reads"] == reads_before == 0
    report = {"cells": restored.adata.n_obs, "features": restored.adata.n_vars,
        "backed": bool(restored.browse_source), "reviewed_keys": list(names),
        "new_annotation_column": ANNOTATION_COLUMN, "restored_names_match": True,
        "no_new_matrix_checkpoint": restored.checkpoint_paths == checkpoints,
        "export_success": result.success, "source_expression_reads": reads_before,
        "export_warnings": result.warnings}
    if restored.browse_source:
        restored.adata.close()
        context.adata.close()
    report["source_hashes_before"] = before
    report["source_hashes_after"] = {str(path): sha256(path) for path in original_files}
    assert report["source_hashes_before"] == report["source_hashes_after"]
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--memory-project", type=Path, required=True)
    parser.add_argument("--backed-project", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {"memory": validate(args.memory_project, args.output / "memory", "main"),
              "backed": validate(args.backed_project, args.output / "backed")}
    (args.output / "validation.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({name: {key: value for key, value in record.items() if not key.startswith("source_hashes")} for name, record in report.items()}, indent=2))


if __name__ == "__main__":
    main()
