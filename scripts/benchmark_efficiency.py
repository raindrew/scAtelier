"""Measure real-data query caching and metadata-only result commits."""

import argparse
import hashlib
import json
import platform
import time
from importlib.metadata import version
from pathlib import Path

import anndata
import numpy as np

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s19_export import S19Export
from scatelier.engine.storage import BackedExpression


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(4 * 1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True)
    parser.add_argument("--memory-data", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    sources = {str(Path(path).resolve()): checksum(path) for path in (args.source, args.memory_data)}
    evidence = {"versions": {"python": platform.python_version(), **{name: version(name) for name in ("anndata", "numpy", "plotly")}},
                "sources_sha256": sources}
    cache = output / "gene-cache"
    data = BackedExpression(args.source, cache)
    genes = []
    for symbol in ("COL1A1", "SOX10"):
        for column in ("gene_symbols", "gene_symbol", "gene_names", "symbol"):
            if column in data.var:
                matches = np.flatnonzero(data.var[column].astype(str).to_numpy() == symbol)
                if len(matches):
                    genes.append(str(data.var_names[matches[0]]))
                    break
    if len(genes) != 2:
        genes = list(map(str, data.var_names[:2]))
    evidence["shape"] = list(data.shape)
    expected, timings = {}, []
    for gene in genes:
        started = time.perf_counter()
        expected[gene] = data.gene_vector(gene).copy()
        timings.append({"gene": gene, "source_read_seconds": time.perf_counter() - started})
    assert data.cache_stats["source_reads"] == 2, "Use a fresh output folder to measure cold reads"
    data.close()
    del data
    reopened = BackedExpression(args.source, cache)
    for record in timings:
        started = time.perf_counter()
        actual = reopened.gene_vector(record["gene"])
        record["restart_cached_seconds"] = time.perf_counter() - started
        np.testing.assert_array_equal(actual, expected[record["gene"]])
    assert reopened.cache_stats["disk_hits"] == 2 and not reopened.cache_stats["source_reads"]
    evidence["gene_queries"] = timings
    evidence["cache_bytes"] = sum(path.stat().st_size for path in cache.glob("*.npz"))
    evidence["cache_stats_after_restart"] = dict(reopened.cache_stats)
    reopened.close()
    del reopened

    memory = anndata.read_h5ad(args.memory_data)
    project = output / "readonly_project"
    context = AnalysisContext(project_dir=str(project), project_name="Real-data efficiency validation",
                              output_dir=str(project / "outputs"), adata=memory)
    started = time.perf_counter()
    context.commit_result("s01_load", StepResult.ok(adata=memory))
    full_save = time.perf_counter() - started
    before = dict(context.checkpoint_paths)
    checkpoint = context.checkpoint_path("s01_load")
    stamp = checkpoint.stat().st_mtime_ns
    result = S19Export().run(memory, {"project_dir": str(project), "include_source": False}, context.output_dir)
    assert result.success, result.errors
    assert not result.data_changed
    started = time.perf_counter()
    context.commit_result("s19_export", result)
    readonly_save = time.perf_counter() - started
    assert context.checkpoint_paths == before and checkpoint.stat().st_mtime_ns == stamp
    restored = AnalysisContext.load_project_file(str(project))
    assert restored.adata.shape == memory.shape and restored.is_complete("s19_export")
    assert (restored.adata.X != memory.X).nnz == 0
    evidence["result_commit"] = {"cells": memory.n_obs, "genes": memory.n_vars,
        "checkpoint_bytes": checkpoint.stat().st_size, "full_save_seconds": full_save,
        "readonly_save_seconds": readonly_save, "duplicate_h5ad_files": 0, "reopened_successfully": True}
    for path, original in sources.items():
        assert checksum(path) == original, "An input file changed during validation"
    evidence["sources_unchanged"] = True
    (output / "efficiency_validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
