"""RNA count identity and high-precision expression for PCA and marker testing."""

import hashlib
import json

import numpy as np
from scipy import sparse


def expression_masks(values):
    """Use only observed values for detection fractions, including measured zeros."""
    finite = np.isfinite(values)
    return finite, finite & (values > 0)


def rna_counts_digest(adata, *, matrix=None):
    """Hash ordered IDs and integer RNA counts, independently of file encoding."""
    digest = hashlib.sha256()
    for names in (adata.obs_names, adata.var_names):
        digest.update(json.dumps(names.tolist(), separators=(",", ":")).encode())
    digest.update(np.asarray(adata.shape, dtype="<i8").tobytes())
    # Fixed row blocks are part of the acceptance format; never densify sparse input.
    if matrix is None:
        matrix = adata.X
    for start in range(0, adata.n_obs, 1024):
        block = sparse.csr_matrix(matrix[start:start + 1024], copy=True)
        values = block.data
        if (not np.isfinite(values).all() or np.any(values < 0) or np.any(values >= 2**63)
                or not np.equal(values, np.floor(values)).all()):
            raise ValueError("RNA validation requires non-negative integer counts.")
        block = block.astype(np.int64, copy=False)
        block.sum_duplicates()
        block.eliminate_zeros()
        block.sort_indices()
        for part in (block.indptr, block.indices, block.data):
            digest.update(part.astype("<i8", copy=False).tobytes())
    return digest.hexdigest()


def normalized_subset(adata, columns, *, current=False):
    """Use exact count fractions only when they agree with the selected expression."""
    layer = adata.layers.get("lognorm")
    saved = (adata.X if current or layer is None else layer)[:, columns]
    if sparse.issparse(saved):
        saved = saved.tocsr()
        saved.sum_duplicates()
        saved.eliminate_zeros()
        saved.sort_indices()
    counts = adata.layers.get("counts")
    normalization = adata.uns.get("scatelier_normalization")
    target = normalization.get("target_sum") if isinstance(normalization, dict) else None
    if (layer is None or (current and "regressed" in adata.layers) or counts is None or not isinstance(target, (int, float, np.number))
            or not np.isfinite(target) or target <= 0 or sparse.issparse(saved) != sparse.issparse(counts)):
        return saved, "stored"

    # The denominator must include non-HVG features. Divide first so equal
    # fractions such as 1/3 and 2/6 produce identical log1p inputs.
    totals = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    if not np.isfinite(totals).all() or np.any(totals < 0):
        return saved, "stored"
    totals[totals == 0] = 1
    matrix = counts[:, columns].astype(np.float64, copy=not sparse.issparse(counts))
    if sparse.issparse(matrix):
        matrix = matrix.tocsr()
        matrix.sum_duplicates()
        matrix.eliminate_zeros()
        matrix.sort_indices()
        if (not np.array_equal(matrix.indptr, saved.indptr)
                or not np.array_equal(matrix.indices, saved.indices)):
            return saved, "stored"
        values, original = matrix.data, saved.data
        for start in range(0, len(totals), 4096):
            stops = matrix.indptr[start:start + 4097]
            values[stops[0]:stops[-1]] /= np.repeat(totals[start:start + 4096], np.diff(stops))
    else:
        values, original = matrix, saved
        values /= totals[:, None]
    if np.any(values < 0):
        return saved, "stored"
    values *= float(target)
    np.log1p(values, out=values)
    # Imported or sliced objects may have unrelated layer metadata.
    for start in range(0, values.size, 1_000_000):
        block = slice(start, start + 1_000_000)
        if not np.allclose(values.flat[block], original.flat[block], rtol=1e-6, atol=1e-7):
            return saved, "stored"
    return matrix, "log1p_counts_fraction_float64"
