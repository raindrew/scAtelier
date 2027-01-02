"""CPU inference for one pinned SAIL SCimilarity encoder. No checkpoint deserialization."""

from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .i18n import t

REVISION = "3c98677160b297eedc017e9ba2762352690aaf24"
URL = f"https://huggingface.co/sail-mskcc/scimilarity_expanded_model/resolve/{REVISION}/"
ENCODER = "586b8a8550fbb4dc059a58ee37554dfada535ddba83ad016b152a1cbf90cfd6b"
FILES = {
    "gene_order.tsv": (222628, "0a9aeacf7fc19399426273d8cfab8683253ec56b51be556d42edd115f125b8ca"),
    "encoder.ckpt": (124616968, ENCODER),
}
WIDTH = 28231
DIM = 128


def folder():
    return Path(os.environ.get("SCATELIER_MODELS", Path.home() / ".scatelier" / "models")) / "sail" / REVISION


def missing():
    return [name for name in FILES if not (folder() / name).is_file()]


def _verified(name):
    """Download only on opt-in; check both new and cached bytes before use."""
    size, digest = FILES[name]
    path = folder() / name
    error = t("SCimilarity model verification failed. Check the local model cache.")
    if path.is_file():
        with path.open("rb") as handle:
            raw = handle.read(size + 1)
        if len(raw) != size or sha256(raw).hexdigest() != digest:
            raise ValueError(error)
        return raw

    import httpx
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    temp = None
    try:
        with NamedTemporaryFile(dir=path.parent, delete=False) as handle:
            temp = Path(handle.name)
            with httpx.stream("GET", URL + name, follow_redirects=True, timeout=90) as response:
                response.raise_for_status()
                for block in response.iter_bytes(262144):
                    if handle.tell() + len(block) > size:
                        raise ValueError(error)
                    handle.write(block)
        raw = temp.read_bytes()
        if len(raw) != size or sha256(raw).hexdigest() != digest:
            raise ValueError(error)
        temp.replace(path)
        return raw
    except httpx.HTTPError:
        raise ValueError(t("SCimilarity download failed. Check your connection or use the local cache.")) from None
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


def gene_order():
    names = pd.Index(_verified("gene_order.tsv").decode().splitlines())
    if len(names) != WIDTH or not names.is_unique:
        raise ValueError("Unexpected encoder gene order.")
    return names


def _layers():
    # Storage indexes and shapes are specific to this immutable checkpoint.
    # Read only the float buffers, never data.pkl or the training environment.
    with ZipFile(BytesIO(_verified("encoder.ckpt"))) as archive:
        def tensor(index, *shape):
            raw = archive.read(f"encoder/data/{index}")
            return np.frombuffer(raw, dtype="<f4").reshape(shape)

        layers = []
        for i in (0, 8, 16):
            weight = tensor(i, 1024, 1024 if i else WIDTH)
            bias, gain, shift, mean, variance = (tensor(i + k, 1024) for k in range(1, 6))
            scale = gain / np.sqrt(variance + 1e-5)
            layers.append((weight, bias - mean, scale, shift, tensor(i + 7, 1)))
        return layers, tensor(24, DIM, 1024), tensor(25, DIM)


def encode(x, layers):
    """Log1p counts per 10k in encoder order, then three BN/PReLU blocks."""
    hidden, output, bias = layers
    for w, offset, scale, shift, slope in hidden:
        x = ((x @ w.T) + offset) * scale + shift
        x = np.where(x < 0, x * slope, x)
    vector = x @ output.T + bias
    if not np.isfinite(vector).all():
        raise ValueError("Invalid SCimilarity embedding.")
    return vector / np.maximum(np.linalg.norm(vector, axis=1, keepdims=True), 1e-12)


def align(matrix, source, index, width=WIDTH):
    """Match once per panel. Normalize on the aligned library, not off-panel counts."""
    block = csr_matrix(matrix, dtype=np.float32, copy=True)
    block.sum_duplicates()
    block.eliminate_zeros()
    if not np.isfinite(block.data).all() or (block.data < 0).any():
        raise ValueError("Expected finite nonnegative expression.")
    if source in ("lognorm", "X"):
        if (block.data > 9.211).any():
            raise ValueError("Expected log1p CP10K.")
        block.data = np.expm1(block.data)
    elif source != "counts_to_log1p_cp10k":
        raise ValueError("Unknown expression scale.")
    total = np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
    if source != "counts_to_log1p_cp10k" and not np.allclose(total, 10000, rtol=.01):
        raise ValueError("Expected log1p CP10K.")
    keep = index >= 0
    if (index.shape != (block.shape[1],) or index.dtype.kind not in "iu"
            or (index < -1).any() or (index >= width).any()
            or len(np.unique(index[keep])) != keep.sum()):
        raise ValueError("Invalid encoder gene mapping.")
    block = block[:, keep]
    columns = index[keep][block.indices].astype(np.int32)
    block = csr_matrix((block.data, columns, block.indptr), shape=(len(total), width))
    depth = np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
    hits = np.diff(block.indptr)
    nonzero = np.maximum(depth, 1e-12)
    block.data = np.log1p(block.data * np.repeat(10000 / nonzero, hits)).astype(np.float32)
    return block, hits, depth / np.maximum(total, 1e-12)
