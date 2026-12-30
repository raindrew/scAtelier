"""Cached browsing must agree with source data and invalidate on source replacement."""

import os

import anndata
import numpy as np
from scipy import sparse

from scatelier.engine.gene_cache import GeneVectorCache
from scatelier.engine.storage import BackedExpression


def test_cached_gene_survives_restart_and_keeps_layers_distinct(tmp_path):
    values = np.arange(60, dtype=np.float32).reshape(12, 5)
    data = anndata.AnnData(sparse.csr_matrix(values))
    data.layers["counts"] = data.X.copy()
    data.layers["lognorm"] = sparse.csr_matrix(np.log1p(values))
    source, cache = tmp_path / "source.h5ad", tmp_path / "cache"
    data.write_h5ad(source)
    first = BackedExpression(source, cache)
    expected = first.gene_vector("2").copy()
    first.gene_vector("2", layer="counts")
    first.close()
    second = BackedExpression(source, cache)
    np.testing.assert_array_equal(second.gene_vector("2"), expected)
    np.testing.assert_array_equal(second.gene_vector("2", layer="counts"), values[:, 2])
    assert second.cache_stats == {"memory_hits": 0, "disk_hits": 2, "source_reads": 0}
    second.close()


def test_replacing_source_does_not_reuse_old_gene_values(tmp_path):
    source, cache = tmp_path / "source.h5ad", tmp_path / "cache"
    anndata.AnnData(sparse.eye(4, format="csr")).write_h5ad(source)
    first = BackedExpression(source, cache)
    first.gene_vector("0")
    first.close()
    replacement = tmp_path / "replacement.h5ad"
    anndata.AnnData(sparse.eye(4, format="csr") * 9).write_h5ad(replacement)
    os.replace(replacement, source)
    second = BackedExpression(source, cache)
    assert second.gene_vector("0")[0] == 9
    assert second.cache_stats["source_reads"] == 1
    second.close()


def test_verified_marker_cache_survives_metadata_changes_but_not_changed_values(tmp_path):
    source, cache = tmp_path / "source.h5ad", tmp_path / "cache"
    data = anndata.AnnData(sparse.eye(4, format="csr"))
    data.write_h5ad(source)
    first = BackedExpression(source, cache)
    first.cache_gene_vector("0", np.array([1, 0, 0, 0]), layer="X")
    digest = first.source_digest()
    first.close()
    # Same content, different metadata, as when moving a checked project.
    stamp = source.stat().st_mtime_ns + 2_000_000_000
    os.utime(source, ns=(stamp, stamp))
    restored = BackedExpression(source, cache)
    assert restored.source_digest() == digest
    np.testing.assert_array_equal(restored.gene_vector("0"), [1, 0, 0, 0])
    assert restored.cache_stats["disk_hits"] == 1 and restored.cache_stats["source_reads"] == 0
    restored.close()

    data.X *= 3
    data.write_h5ad(source)
    os.utime(source, ns=(stamp, stamp))
    changed = BackedExpression(source, cache)
    assert changed.source_digest() != digest
    assert changed.gene_vector("0")[0] == 3
    assert changed.cache_stats["disk_hits"] == 0 and changed.cache_stats["source_reads"] == 1
    changed.close()


def test_corrupt_cache_or_unwritable_cache_never_blocks_source_reading(tmp_path):
    source = tmp_path / "source.h5ad"
    anndata.AnnData(sparse.eye(4, format="csr")).write_h5ad(source)
    data = BackedExpression(source, tmp_path / "cache")
    expected = data.gene_vector("1").copy()
    data.close()
    next((tmp_path / "cache").glob("*.npz")).write_bytes(b"broken cache")
    reopened = BackedExpression(source, tmp_path / "cache")
    np.testing.assert_array_equal(reopened.gene_vector("1"), expected)
    reopened.close()
    blocked = tmp_path / "not_a_folder"
    blocked.touch()
    reopened = BackedExpression(source, blocked)
    np.testing.assert_array_equal(reopened.gene_vector("1"), expected)
    reopened.close()


def test_disk_cache_enforces_capacity(tmp_path):
    cache = GeneVectorCache(tmp_path / "cache", max_bytes=4096)
    rng = np.random.default_rng(7)
    for index in range(30):
        vector = rng.normal(size=128).astype(np.float32)
        cache.put(cache.token("source", "X", index), vector)
    assert sum(path.stat().st_size for path in cache.directory.glob("*.npz")) <= 4096
    assert not list(cache.directory.glob("*.tmp"))
