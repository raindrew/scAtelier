"""Bridge Scanpy's accessor API and the existing macOS runtime."""

from inspect import signature

import scanpy as sc

io = getattr(sc, "io", sc)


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
