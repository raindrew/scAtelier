"""Verify actual Harmony/BBKNN graphs survive saving and reopening real expression.

The two alternating labels are synthetic technical batches, not biological
replicates. This checks implementation/persistence, not correction effectiveness.
"""

import argparse
import json
from pathlib import Path
import shutil

import anndata
import numpy as np
import scanpy as sc

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s07_batch import S07BatchCorrection
from scatelier.engine.modules.s08_clustering import S08ClusteringUMAP


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-project", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    output = Path(args.output).resolve()
    source = Path(args.source_project).resolve()
    if output.is_relative_to(source) or any(path.is_symlink() for path in source.rglob("*")):
        raise ValueError("Use an independent output directory.")
    output.mkdir(parents=True, exist_ok=False)
    shutil.copytree(source, output / "source_copy")
    original = AnalysisContext.load_project_file(str(output / "source_copy"))
    evidence = {"complete": False, "scope": __doc__, "backends": {}}
    try:
        for method in ("Harmony", "BBKNN"):
            directory = output / method.lower()
            data = original.adata.copy()
            data.obs["validation_batch"] = np.where(np.arange(data.n_obs) % 2, "technical_A", "technical_B")
            context = AnalysisContext(project_dir=str(directory), output_dir=str(directory / "outputs"))
            context.commit_result("s01_load", StepResult.ok(adata=data))
            result = context.execute_module(S07BatchCorrection(), {
                "batch_method": method, "batch_key": "validation_batch", "hvg_number": 1000,
                "n_pcs": 20, "dims": "1:20", "random_seed": 0,
            })
            assert result.success and result.adata.uns["scatelier_batch"]["correction_performed"], result.errors
            stored = result.adata.obsp["connectivities"].copy()
            reopened = AnalysisContext.load_project_file(str(directory))
            result = reopened.execute_module(S08ClusteringUMAP(), {"n_pcs": 20, "random_seed": 0})
            assert result.success, result.errors
            expected = "X_harmony" if method == "Harmony" else "BBKNN"
            assert result.artifacts["neighbor_graph"] == expected
            if method == "Harmony":
                direct = anndata.AnnData(obs=reopened.adata.obs.iloc[:, :0].copy())
                direct.obsm["X_harmony"] = reopened.adata.obsm["X_harmony"].copy()
                sc.pp.neighbors(direct, n_neighbors=15, n_pcs=20, use_rep="X_harmony", random_state=0)
                reference = direct.obsp["connectivities"]
            else:
                reference = stored
            difference = reopened.adata.obsp["connectivities"] - reference
            assert difference.nnz == 0 or np.max(np.abs(difference.data)) < 1e-7
            evidence["backends"][method] = {"cells": data.n_obs, "graph_source": expected,
                                           "reference_graph_matches": True,
                                           "clusters": result.artifacts["n_clusters"]}
        evidence["complete"] = True
    except Exception as exc:
        evidence["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps(evidence), flush=True)


if __name__ == "__main__":
    main()
