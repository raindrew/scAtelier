"""Bridge Scanpy's accessor API and the existing macOS runtime."""

from inspect import signature
from threading import RLock

import scanpy as sc

io = getattr(sc, "io", sc)
_neighbor_lock = RLock()


def expression_input(function, layer, *, qc=False):
    if "use" in signature(function).parameters:
        from anndata.acc import A

        use = A.layers[layer] if layer is not None else A.X
        return {"use": use, **({"out": False} if qc else {})}
    return {"layer": layer, **({"inplace": True} if qc else {"use_raw": False})}


def neighbor_input(name):
    if "use" in signature(sc.pp.neighbors).parameters:
        from anndata.acc import A

        return {"use": A.obsm[name]}
    return {"use_rep": name}


def compute_neighbors(adata, *, use_rep=None, **kwargs):
    """Use a reproducible job count without changing the worker's thread budget."""
    if use_rep is not None:
        kwargs.update(neighbor_input(use_rep))
    # PyNNDescent's seeded graph can change with n_jobs, and newer Scanpy
    # defaults can exceed Numba's limit. Scope this to graph construction only.
    with _neighbor_lock:
        jobs = sc.settings.n_jobs
        if jobs == 1:
            return sc.pp.neighbors(adata, **kwargs)
        override = getattr(sc.settings, "override", None)
        if override is not None:
            with override(n_jobs=1):
                return sc.pp.neighbors(adata, **kwargs)
        # Scanpy <= 1.12 exposes only process-wide mutable settings.
        try:
            sc.settings.n_jobs = 1
            return sc.pp.neighbors(adata, **kwargs)
        finally:
            sc.settings.n_jobs = jobs
