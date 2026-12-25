"""Real PNST Harmony/BBKNN correction and independent scIB reference checks."""

import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import resource
import sys
import time
from unittest.mock import patch

import anndata
import numpy as np
import pandas as pd
import scib
from sklearn.neighbors import kneighbors_graph

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules import s07_batch
from scatelier.engine.modules.s07_assess import S07AssessIntegration
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
from scatelier.engine.shared.samples import apply_cell_metadata
from scatelier.engine.storage import BackedExpression


def source_hash(filename):
    path = Path(filename).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024**2), b""):
            digest.update(block)
    return {"path": str(path), "sha256": digest.hexdigest(), "bytes": path.stat().st_size}


def require(result):
    if not result.success:
        raise RuntimeError(result.errors)
    return result


def annoy_runtime_probe():
    try:
        from annoy import AnnoyIndex
    except ImportError:
        return {"installed": False, "used_by_correction": False}
    values = np.random.default_rng(0).normal(size=(20, 3)).astype(np.float32)
    tree = AnnoyIndex(3, "euclidean")
    for i, row in enumerate(values):
        tree.add_item(i, row.tolist())
    tree.build(10)
    indices, distances = tree.get_nns_by_vector(values[5].tolist(), 3, include_distances=True)
    return {"installed": True, "version": version("annoy"), "used_by_correction": False,
            "requested_neighbors": 3, "returned_indices": indices, "returned_distances": distances,
            "query_is_source_item": 5, "expected_nearest_index": 5,
            "healthy": len(indices) == 3 and indices[0] == 5 and abs(distances[0]) < 1e-6}


def reference_check(data, params, output):
    directory = Path(output) / "07-integration-quality"
    audit = json.loads((directory / "assessment.json").read_text())
    chosen = pd.read_csv(directory / "assessment_cells.csv", index_col=0)
    indices = data.obs_names.get_indexer(chosen.index)
    assert (indices >= 0).all()
    for stage, representation in (("before", params["before_rep"]), ("after", params["after_rep"])):
        if representation == "neighbors":
            continue
        values = (np.asarray(data.file["obsm"][representation][np.sort(indices)]) if getattr(data, "isbacked", False)
                  else np.asarray(data.obsm[representation][indices]))
        values = values.astype(np.float64)
        # Exported assessment rows preserve increasing source positions.
        assert np.array_equal(indices, np.sort(indices))
        work = anndata.AnnData(obs=chosen.copy())
        work.obs["cell_type"] = pd.Categorical(work.obs.cell_type)
        work.obsm["latent"] = values
        expected = scib.me.silhouette(work, label_key="cell_type", embed="latent")
        np.testing.assert_allclose(expected, audit["scores"][stage]["label_asw"], atol=1e-12)
        expected = scib.me.silhouette_batch(work, batch_key="batch", label_key="cell_type", embed="latent", verbose=False)
        np.testing.assert_allclose(expected, audit["scores"][stage]["batch_asw"], atol=1e-12)
        if params["after_rep"] != "neighbors":
            graph = kneighbors_graph(values, audit["graph_neighbors"], include_self=False)
            work.obsp["connectivities"] = graph.maximum(graph.T)
            work.uns["neighbors"] = {}
            expected = scib.me.graph_connectivity(work, "cell_type")
            np.testing.assert_allclose(expected, audit["scores"][stage]["graph_connectivity"], atol=1e-12)
    if params["after_rep"] == "neighbors":
        coverage = pd.read_csv(directory / "cell_coverage.csv", index_col=0)
        indices = np.flatnonzero(coverage.included.to_numpy())
        for stage, key in (("before", "scatelier_uncorrected_connectivities"), ("after", "connectivities")):
            work = anndata.AnnData(obs=data.obs.iloc[indices].copy())
            work.obs["cell_type"] = pd.Categorical(work.obs[params["label_key"]]).remove_unused_categories()
            work.obsp["connectivities"] = data.obsp[key][indices][:, indices]
            work.uns["neighbors"] = {}
            np.testing.assert_allclose(scib.me.graph_connectivity(work, "cell_type"), audit["scores"][stage]["graph_connectivity"])
        assert audit["scores"]["after"]["batch_asw"] is None
        assert audit["scores"]["after"]["label_asw"] is None
    return audit


def assess(context, params):
    checkpoint_paths = dict(context.checkpoint_paths)
    completed = set(context.completed_steps)
    started = time.perf_counter()
    result = require(S07AssessIntegration().run(context.adata, params, context.output_dir))
    context.commit_result("s07_assess", result, params)
    assert context.checkpoint_paths == checkpoint_paths
    assert completed <= context.completed_steps
    report = reference_check(context.adata, params, context.output_dir)
    return {"seconds_including_reference_check": time.perf_counter() - started,
            "scores": report["scores"], "retained_cells": report["retained_cells"],
            "assessed_cells": report["asw_cells"], "warnings": result.warnings,
            "independent_scib_calls_match": True, "no_new_matrix_checkpoint": True,
            "completed_steps_preserved": sorted(completed)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--subset-project", required=True)
    parser.add_argument("--full-source", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    original = AnalysisContext.load_project_file(args.subset_project, "main")
    source = original.checkpoint_path(original.latest_checkpoint_label())
    evidence = {"sources": [source_hash(path) for path in (source, args.full_source, args.metadata)],
                "annoy_runtime_probe": annoy_runtime_probe(), "methods": {}}
    normalized = original.adata
    project = output / "pnst_subset"
    context = AnalysisContext(project_name="PNST integration comparisons", project_dir=str(project),
                              output_dir=str(project / "outputs"), adata=normalized)
    context.commit_result("s01_load", StepResult.ok(adata=normalized), {"imported_normalized_source": str(source)})
    baseline = context.checkpoint_path("s01_load")
    for method in ("Harmony", "BBKNN"):
        if method == "BBKNN":
            context = AnalysisContext.load_project_file(str(project), "main")
        branch_id = context.create_branch(method)
        params = {"batch_method": method, "batch_key": "patient_id", "hvg_number": 2000,
                  "n_pcs": 30, "dims": "1:30", "random_seed": 0}
        matrix = context.adata.X.copy()
        started = time.perf_counter()
        with patch.object(s07_batch, "_pca_working_view", wraps=s07_batch._pca_working_view) as prepare:
            result = require(s07_batch.S07BatchCorrection().run(context.adata, params, context.output_dir))
            assert prepare.call_count == 1
        assert result.artifacts["correction_performed"], result.warnings
        context.commit_result("s07_batch", result, params)
        correction_seconds = time.perf_counter() - started
        clustered = require(S08ClusteringUMAP().run(context.adata, {"n_pcs": 30}, context.output_dir))
        context.commit_result("s08_clustering", clustered, {"n_pcs": 30})
        assert (context.adata.X != matrix).nnz == 0
        assert context.adata.n_vars == normalized.n_vars
        quality = {"label_key": "lineage_final", "batch_key": "patient_id", "before_rep": "X_pca_batch",
                   "after_rep": "neighbors" if method == "BBKNN" else "X_harmony", "max_cells": 1000, "random_seed": 0}
        evidence["methods"][method] = {"branch_id": branch_id, "correction_seconds": correction_seconds,
            "pca_computations": 1, "cells": context.adata.n_obs, "genes": context.adata.n_vars,
            "neighbor_search_backend": result.artifacts["neighbor_search_backend"],
            "graph_edges": int(context.adata.obsp["connectivities"].nnz),
            "maximum_fuzzy_edge_weight": float(context.adata.obsp["connectivities"].data.max()),
            "clustering_graph": clustered.artifacts.get("neighbor_graph"), **assess(context, quality)}
        restored = AnalysisContext.load_project_file(str(project), branch_id)
        assert restored.is_complete("s08_clustering") and restored.is_complete("s07_assess")
        print(json.dumps({"method": method, **evidence["methods"][method]}), flush=True)
    main_branch = AnalysisContext.load_project_file(str(project), "main")
    assert main_branch.checkpoint_path("s01_load") == baseline and baseline.exists()
    evidence["main_normalized_branch_preserved"] = True
    backed = BackedExpression(args.full_source)
    apply_cell_metadata(backed, args.metadata)
    project = output / "pnst_full"
    context = AnalysisContext(project_name="PNST full-source integration diagnostics", project_dir=str(project),
                              output_dir=str(project / "outputs"), adata=backed)
    context.commit_result("s01_load", StepResult.ok(adata=backed), {"cell_metadata": args.metadata})
    params = {"label_key": "lineage_final", "batch_key": "patient_id", "before_rep": "X_pca", "after_rep": "X_pca_harmony", "max_cells": 2000, "random_seed": 0}
    evidence["full_source"] = {"cells": backed.n_obs, "genes": backed.n_vars, **assess(context, params)}
    backed.close()
    for item in evidence["sources"]:
        assert source_hash(item["path"])["sha256"] == item["sha256"], "A source file changed"
        item["unchanged_after_validation"] = True
    evidence["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    evidence["limitations"] = "Workflow/numerical validation on imported PNST labels, not independent annotation accuracy, causal correction or full scIB benchmarking. No automatic method winner."
    (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps({"success": True, "validation": str(output / "validation.json")}), flush=True)


if __name__ == "__main__":
    main()
