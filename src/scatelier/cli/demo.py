"""Make a small reproducible practice project without fetching data or models."""

from pathlib import Path


def synthetic_counts():
    import anndata
    import numpy as np
    import pandas as pd
    from scipy.sparse import csr_matrix

    # The three marker patterns are planted, not sampled from people.
    rng = np.random.default_rng(18)
    n_cells, n_genes = 720, 1200
    groups = rng.permutation(np.arange(n_cells) % 3)
    markers = ["MS4A1", "CD79A", "CD79B", "CD3D", "CD3E", "TRAC", "LYZ", "CD14", "LST1"]
    genes = markers + ["MT-CO1"] + [f"SIM{i:04}" for i in range(10, n_genes)]
    rates = np.broadcast_to(rng.gamma(1.2, .75, n_genes), (n_cells, n_genes)).copy()
    rates[:, :len(markers)] = 0
    rates[:, len(markers)] = 10
    for i in range(3):
        rates[groups == i, i * 3:(i + 1) * 3] = 8
        rates[groups == i, 10 + i * 60:70 + i * 60] += 3.5
    counts = rng.poisson(rates * rng.lognormal(0, .15, (n_cells, 1))).astype("int32")
    return anndata.AnnData(csr_matrix(counts),
                           obs=pd.DataFrame(index=[f"synthetic-{i:04}" for i in range(n_cells)]),
                           var=pd.DataFrame(index=genes), uns={"synthetic": True})


def make_demo(destination: Path, notify=print):
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.registry import get_module, load_builtin_modules

    destination = destination.expanduser().resolve()
    destination.mkdir(parents=True, exist_ok=False)
    source = destination / "synthetic.h5ad"
    synthetic_counts().write_h5ad(source)
    sample = {"name": "Synthetic", "group": "Demo", "data_path": str(source)}
    context = AnalysisContext(project_dir=str(destination), project_name="Synthetic demo",
                              output_dir=str(destination / "outputs"))
    load_builtin_modules()
    # No physical droplets or batch effect are simulated. This is a UI walkthrough.
    steps = (
        ("s01_load", {"samples": [sample]}),
        ("s02_qc", {}),
        ("s04_filter", {"filter_doublets": False}),
        ("s05_normalize", {}),
        ("s07_batch", {"batch_enabled": False}),
        ("s08_clustering", {}),
        ("s09_markers", {}),
        ("s10_annotation", {"method": "score_cluster", "marker_set": "immune_focused"}),
    )
    for name, params in steps:
        module = get_module(name)
        if module is None:
            raise RuntimeError(f"{name} is unavailable. Check the installation.")
        notify(module.name)
        result = context.execute_module(module, params)
        if not result.success:
            raise RuntimeError(name + ": " + "; ".join(result.errors))
        for warning in result.warnings:
            notify(warning)
    return destination
