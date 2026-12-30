"""Read-only H5AD exploration without eagerly loading expression layers."""

from collections import OrderedDict
from collections.abc import Mapping
from pathlib import Path
from threading import RLock
import hashlib
import json
import os

import h5py
import numpy as np
from anndata.io import read_elem, sparse_dataset
from scipy.sparse import issparse
from scipy.sparse import csr_matrix
import pandas as pd


def sparse_column(group, index, n_cells):
    """Scan bounded sparse index blocks instead of reading full row matrices."""
    pointers = group["indptr"][:]
    values = np.zeros(n_cells, dtype=np.float32)
    block_size = 1_048_576
    for start in range(0, len(group["indices"]), block_size):
        stop = min(start + block_size, len(group["indices"]))
        matches = np.flatnonzero(group["indices"][start:stop] == index)
        if len(matches):
            rows = np.searchsorted(pointers, start + matches, side="right") - 1
            np.add.at(values, rows, group["data"][start:stop][matches])
    return values


class LazyLayers(Mapping):
    def __init__(self, group):
        self.group = group
        self._opened = {}

    def __iter__(self):
        return iter(self.group.keys()) if self.group is not None else iter(())

    def __len__(self):
        return len(self.group) if self.group is not None else 0

    def __getitem__(self, key):
        if self.group is None or key not in self.group:
            raise KeyError(key)
        if key not in self._opened:
            element = self.group[key]
            self._opened[key] = sparse_dataset(element) if isinstance(element, h5py.Group) else element
        return self._opened[key]


class BackedExpression:
    """Minimal exploration contract; input H5AD is opened strictly read-only."""

    isbacked = True
    raw = None
    source_kind = "h5ad"

    def __init__(self, filename, cache_dir=None):
        self.filename = str(Path(filename).resolve())
        self.file = h5py.File(self.filename, "r")
        self._disk_cache = None
        self.cache_stats = {"memory_hits": 0, "disk_hits": 0, "source_reads": 0}
        try:
            stat = Path(self.filename).stat()
            self._source_identity = json.dumps((self.filename, stat.st_dev, stat.st_ino, stat.st_size,
                                                stat.st_mtime_ns, stat.st_ctime_ns))
            if cache_dir:
                self.set_cache_directory(cache_dir)
            self.obs = read_elem(self.file["obs"])
            self.var = read_elem(self.file["var"])
            if not self.obs.index.is_unique or not self.var.index.is_unique:
                raise ValueError("H5AD cell and feature identifiers must be unique for on-demand browsing.")
            node = self.file["X"]
            self.X = sparse_dataset(node) if isinstance(node, h5py.Group) else node
            self.layers = LazyLayers(self.file.get("layers"))
            self.obsm = {
                key: read_elem(value) for key, value in self.file.get("obsm", {}).items()
                if key.lower().startswith(("x_umap", "x_tsne"))
            }
            self.uns = {}
            self.obsp = {}
            self._gene_cache = OrderedDict()
            self._read_lock = RLock()
        except Exception:
            self.file.close()
            raise

    @property
    def obs_names(self):
        return self.obs.index

    @property
    def var_names(self):
        return self.var.index

    @property
    def n_obs(self):
        return len(self.obs)

    @property
    def n_vars(self):
        return len(self.var)

    @property
    def shape(self):
        return self.n_obs, self.n_vars

    def __len__(self):
        return self.n_obs

    def gene_vector(self, gene, layer=None, chunk_size=8192):
        with self._read_lock:
            if layer is None and "scatelier_scalable" in self.uns and "total_counts" in self.obs:
                raw = self._read_gene(gene, "counts" if "counts" in self.layers else "X", chunk_size)
                totals = self.obs["total_counts"].to_numpy(dtype=np.float32)
                values = np.log1p(raw * (np.float32(10000) / np.maximum(totals, 1)))
                values.setflags(write=False)
                return values
            return self._read_gene(gene, layer, chunk_size)

    def _read_gene(self, gene, layer=None, chunk_size=8192):
        """Read one gene in bounded row blocks, retaining at most eight vectors."""
        if layer is None:
            layer = "lognorm" if "lognorm" in self.layers else "X"
        index = self.var_names.get_loc(gene)
        key = (layer, int(index))
        if key in self._gene_cache:
            self.cache_stats["memory_hits"] += 1
            self._gene_cache.move_to_end(key)
            return self._gene_cache[key]
        cache = self._disk_cache
        # Reference overlays verify the file digest on reopen. Plain browsing
        # keeps the cheap file identity and does not scan the entire matrix.
        identity = getattr(self, "_digest", self._source_identity)
        token = cache.token(identity, layer, index) if cache is not None else None
        values = cache.get(token, self.n_obs) if cache is not None else None
        if values is None:
            values = self._read_source_column(layer, index, chunk_size)
            self.cache_stats["source_reads"] += 1
            if cache is not None:
                cache.put(token, values)
        else:
            self.cache_stats["disk_hits"] += 1
        values.setflags(write=False)
        self._gene_cache[key] = values
        while len(self._gene_cache) > 8:
            self._gene_cache.popitem(last=False)
        return values

    def set_cache_directory(self, directory):
        from scatelier.engine.gene_cache import GeneVectorCache

        self._disk_cache = GeneVectorCache(directory)

    def cache_gene_vector(self, gene, values, layer="counts"):
        """Warm a source-identity-keyed vector already read by a streaming analysis."""
        values = np.asarray(values, dtype=np.float32)
        if values.shape != (self.n_obs,):
            raise ValueError("A cached gene must contain one value per source cell.")
        with self._read_lock:
            if self._disk_cache is not None:
                # Use the same digest as the saved overlay: metadata-only changes
                # (e.g. Finder tags) must not invalidate a verified marker vector.
                token = self._disk_cache.token(self.source_digest(), layer, int(self.var_names.get_loc(gene)))
                self._disk_cache.put(token, values)

    def _read_source_column(self, layer, index, chunk_size):
        matrix = self.X if layer == "X" else self.layers[layer]
        values = np.empty(self.n_obs, dtype=np.float32)
        if getattr(matrix, "format", "") == "csr":
            # Avoid materializing thousands of full transcriptomes for one column.
            node = self.file["X"] if layer == "X" else self.file["layers"][layer]
            return sparse_column(node, index, self.n_obs)
        elif getattr(matrix, "format", "") == "csc":
            column = matrix[:, index]
            values[:] = np.asarray(column.toarray()).ravel()
        else:
            for start in range(0, self.n_obs, chunk_size):
                stop = min(self.n_obs, start + chunk_size)
                column = matrix[start:stop, index]
                values[start:stop] = np.asarray(column.toarray() if issparse(column) else column).ravel()
        return values

    def source_digest(self):
        """Bind saved overlays to file content, even after a project moves."""
        current = Path(self.filename).stat()
        opened = os.fstat(self.file.id.get_vfd_handle())
        if not os.path.samestat(current, opened):
            raise ValueError("The open source file was replaced. Reload the dataset.")
        key = (current.st_size, current.st_mtime_ns, current.st_ctime_ns)
        if getattr(self, "_digest_key", None) != key:
            with open(self.filename, "rb") as stream:
                if not os.path.samestat(os.fstat(stream.fileno()), opened):
                    raise ValueError("The source changed while saving. Reload the dataset.")
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if hasattr(self, "_digest_key") and self._digest != digest:
                raise ValueError("The source matrix changed. Reload the dataset.")
            self._digest, self._digest_key = digest, key
        return self._digest

    def close(self):
        with self._read_lock:
            self.file.close()
            self._gene_cache.clear()


class TenXMatrix:
    """Transpose 10x's gene-by-cell CSC layout into bounded cell-row reads."""

    format = "csr"

    def __init__(self, group):
        self.group = group
        genes, cells = map(int, group["shape"][:])
        self.shape = (cells, genes)
        self.dtype = group["data"].dtype

    def __getitem__(self, key):
        rows, columns = key if isinstance(key, tuple) else (key, slice(None))
        if not isinstance(rows, slice) or rows.step not in (None, 1):
            raise ValueError("On-demand 10x reads require contiguous row slices.")
        start, stop, _ = rows.indices(self.shape[0])
        if stop < start:
            stop = start
        pointers = self.group["indptr"][start:stop + 1]
        left, right = int(pointers[0]), int(pointers[-1])
        matrix = csr_matrix((self.group["data"][left:right], self.group["indices"][left:right], pointers - left),
                            shape=(stop - start, self.shape[1]))
        matrix.sum_duplicates()
        matrix.eliminate_zeros()
        return matrix[:, columns]


class BackedTenX(BackedExpression):
    source_kind = "10x_counts"

    def __init__(self, filename, cache_dir=None):
        self.filename = str(Path(filename).resolve())
        self.file = h5py.File(self.filename, "r")
        try:
            candidates = [value for value in self.file.values() if isinstance(value, h5py.Group)
                          and {"data", "indices", "indptr", "shape", "barcodes"}.issubset(value.keys())]
            if len(candidates) != 1:
                raise ValueError("On-demand 10x loading requires exactly one feature matrix/genome.")
            self._matrix_group = group = candidates[0]
            self.X = TenXMatrix(group)
            features = group["features"] if "features" in group else group
            ids = features["id" if "id" in features else "genes"].asstr()[:]
            symbols = features["name" if "name" in features else "gene_names"].asstr()[:]
            self.obs = pd.DataFrame(index=group["barcodes"].asstr()[:])
            self.var = pd.DataFrame({"gene_symbols": symbols}, index=ids)
            if not self.obs.index.is_unique or not self.var.index.is_unique:
                raise ValueError("10x cell and feature identifiers must be unique.")
            if "feature_type" in features and not np.all(features["feature_type"].asstr()[:] == "Gene Expression"):
                raise ValueError("Scalable RNA analysis requires a gene-expression-only matrix.")
            self.layers = {"counts": self.X}
            self.obsm, self.uns, self.obsp = {}, {}, {}
            self._gene_cache = OrderedDict()
            self._read_lock = RLock()
            self.cache_stats = {"memory_hits": 0, "disk_hits": 0, "source_reads": 0}
            self._disk_cache = None
            stat = Path(self.filename).stat()
            self._source_identity = json.dumps((self.filename, stat.st_dev, stat.st_ino, stat.st_size,
                                                stat.st_mtime_ns, stat.st_ctime_ns))
            if cache_dir:
                self.set_cache_directory(cache_dir)
        except Exception:
            self.file.close()
            raise

    def _read_source_column(self, layer, index, chunk_size):
        if layer not in {"X", "counts"}:
            raise KeyError(layer)
        return sparse_column(self._matrix_group, index, self.n_obs)


def open_backed(filename, cache_dir=None):
    return (BackedExpression if str(filename).lower().endswith(".h5ad") else BackedTenX)(filename, cache_dir)
