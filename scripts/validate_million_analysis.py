"""Validate a real million-cell matrix, analysis, recovery, and shared-data branches."""

import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import resource
import sys
import time

import h5py
import numpy as np

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s01_load import S01LoadData
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP
from scatelier.engine.progress import ProgressTracker


URL = "https://cf.10xgenomics.com/samples/cell-exp/1.3.0/1M_neurons/1M_neurons_filtered_gene_bc_matrices_h5.h5"


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--reference-cells", type=int, default=30000)
    args = parser.parse_args()
    source, output = Path(args.source).resolve(), Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if (output / "project" / "project.scatelier").exists():
        parser.error("Choose a fresh output folder; existing projects are never overwritten.")
    before = checksum(source)
    evidence = {"source_url": URL, "source_path": str(source), "source_bytes": source.stat().st_size,
                "source_sha256": before, "versions": {name: version(name) for name in
                    ("numpy", "scipy", "scanpy", "anndata", "scikit-learn", "pynndescent", "umap-learn")}}
    loaded = S01LoadData().run(params={"samples": [{"name": "10x_1.3M_neurons", "path": str(source)}], "load_mode": "backed"})
    assert loaded.success, loaded.errors
    assert loaded.adata.n_obs == 1306127 and loaded.adata.n_obs >= 1000000
    context = AnalysisContext(project_dir=str(output / "project"), output_dir=str(output / "project" / "outputs"),
                              project_name="10x 1.3M brain: reference projection validation", adata=loaded.adata)
    context.commit_result("s01_load", loaded)
    last = [-5]

    def progress(event):
        if event.percent >= last[0] + 5:
            last[0] = event.percent
            print(f"{event.percent}% {event.message}", flush=True)
    params = {"reference_cells": args.reference_cells, "reference_hvgs": 2000, "n_pcs": 30,
              "n_neighbors": 15, "random_seed": 0, "chunk_cells": 4096, "leiden_resolution": .5}
    started = time.perf_counter()
    result = S08ClusteringUMAP().run(context.adata, params, context.output_dir,
                                   ProgressTracker("s08_clustering", callback=progress))
    assert result.success, result.errors
    context.commit_result("s08_clustering", result, params)
    evidence["analysis_seconds_including_save"] = time.perf_counter() - started
    evidence["metrics"] = result.metrics
    evidence["scope"] = result.messages
    evidence["warnings"] = result.warnings
    with h5py.File(source, "r") as handle:
        group = handle["mm10"]
        rows = np.random.default_rng(9).choice(context.adata.n_obs, 64, replace=False)
        for row in rows:
            left, right = map(int, group["indptr"][row:row + 2])
            values = group["data"][left:right]
            indices = group["indices"][left:right]
            assert int(context.adata.obs.total_counts.iloc[row]) == int(values.sum(dtype=np.int64))
            assert int(context.adata.obs.n_genes_by_counts.iloc[row]) == len(np.unique(indices[values > 0]))
    evidence["independent_raw_hdf5_qc_rows_checked"] = len(rows)
    restored = AnalysisContext.load_project_file(context.project_dir)
    assert restored.is_complete("s08_clustering")
    assert restored.adata.n_obs == context.adata.n_obs
    np.testing.assert_array_equal(restored.adata.obsm["X_umap_reference"], context.adata.obsm["X_umap_reference"])
    evidence["reopened_embedding_identical"] = True
    overlay = restored.checkpoint_path("s08_clustering")
    evidence["derived_checkpoint_bytes"] = overlay.stat().st_size
    fork = restored.create_branch("Independent review")
    restored.plugin_data["validation_review_note"] = "Branch-only review, not a biological annotation"
    restored.save_project_file()
    main = AnalysisContext.load_project_file(context.project_dir, "main")
    assert "validation_review_note" not in main.plugin_data
    assert main.checkpoint_path("s08_clustering") == overlay
    main.save_project_file()
    reviewed = AnalysisContext.load_project_file(context.project_dir, fork)
    assert reviewed.plugin_data["validation_review_note"]
    assert reviewed.checkpoint_path("s08_clustering") == overlay
    evidence["branch_shared_checkpoint"] = True
    evidence["branch_state_isolated"] = True
    evidence["active_branch_after_validation"] = "main"
    evidence["cluster_sizes"] = main.adata.obs.leiden_reference.value_counts().to_dict()
    evidence["peak_rss_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**30 if sys.platform == "darwin" else 2**20)
    for item in (context, restored, main, reviewed):
        item.adata.close()
    assert checksum(source) == before, "Source counts changed"
    evidence["source_unchanged"] = True
    (output / "million_analysis_validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
