"""Compare real-data donor fractions and gene scores to independent references."""

import argparse
import hashlib
from importlib.metadata import version
from itertools import product
import json
from pathlib import Path
import resource
import time

import anndata
import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc

from scatelier.engine.base import StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s11_module_scores import S11ModuleScores
from scatelier.engine.modules.s13_deg import S12DEG
from scatelier.engine.shared.gene_sets import resolve_gene_sets
from scatelier.engine.shared.samples import apply_cell_metadata
from scatelier.engine.storage import BackedExpression


def fingerprint(filename):
    path = Path(filename).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(4 * 1024**2), b""):
            digest.update(block)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def require(result):
    if not result.success:
        raise RuntimeError(result.errors)
    return result


def check_scores(data, sets, output, group_column):
    gmt = output / "validation_programs.gmt"
    output.mkdir(parents=True, exist_ok=True)
    gmt.write_text("".join("\t".join([name, "validation signature", *genes]) + "\n" for name, genes in sets.items()), encoding="utf-8")
    matched, coverage = resolve_gene_sets(data.var, sets)
    assert len(matched) == len(sets), coverage
    context = AnalysisContext(project_name=output.name, project_dir=str(output),
                              output_dir=str(output / "outputs"), adata=data)
    context.commit_result("s01_load", StepResult.ok(adata=data), {"validation_subset": True})
    evidence = {"cells": data.n_obs, "genes": data.n_vars, "coverage": coverage, "methods": {}}
    # Both branches start with the same normalized cells and full feature universe.
    for method in ("scanpy", "aucell"):
        params = {"score_method": method, "gene_sets_gmt": str(gmt), "n_bins": 25,
                  "random_seed": 0, "aucell_top_fraction": .05, "celltype_col": group_column}
        reference = anndata.AnnData(data.layers["lognorm"].copy(), obs=pd.DataFrame(index=data.obs_names.copy()), var=data.var.copy())
        expected = pd.DataFrame(index=data.obs_names)
        if method == "scanpy":
            for name, genes in matched.items():
                sc.tl.score_genes(reference, genes, ctrl_size=min(len(genes), 50), n_bins=25,
                                  random_state=0, use_raw=False, score_name="reference_score")
                expected[name] = reference.obs.reference_score.to_numpy()
        else:
            network = pd.DataFrame([(f"set_{i:04d}", gene) for i, genes in enumerate(matched.values()) for gene in genes], columns=["source", "target"])
            dc.mt.aucell(reference, network, tmin=3, raw=False, empty=False, bsize=128,
                         n_up=max(2, int(np.ceil(.05 * data.n_vars))))
            expected = reference.obsm["score_aucell"].rename(columns={f"set_{i:04d}": name for i, name in enumerate(matched)})
        if method == "aucell":
            context = AnalysisContext.load_project_file(str(output), "main")
            context.create_branch("AUCell")
        started = time.perf_counter()
        result = require(S11ModuleScores().run(context.adata, params, context.output_dir))
        elapsed = time.perf_counter() - started
        observed = pd.read_csv(Path(context.output_dir) / "11-module-scores/module_scores.csv.gz", index_col=0)
        observed = observed.loc[expected.index, expected.columns]
        difference = float(np.max(np.abs(observed.to_numpy() - expected.to_numpy())))
        np.testing.assert_allclose(observed, expected, rtol=1e-12, atol=1e-12)
        context.commit_result("s11_modules", result, params)
        restored = AnalysisContext.load_project_file(str(output), context.active_branch)
        mapping = dict(zip(restored.adata.uns["scatelier_module_scoring"]["set_names"], restored.adata.uns["scatelier_module_scoring"]["score_columns"]))
        for name, column in mapping.items():
            np.testing.assert_array_equal(restored.adata.obs[column], context.adata.obs[column])
        evidence["methods"][method] = {"seconds": elapsed, "maximum_absolute_reference_difference": difference,
            "branch": context.active_branch, "warnings": result.warnings, "h5ad_score_roundtrip": True,
            "figures": result.artifacts["figures"]}
        print(json.dumps({"dataset": output.name, "method": method, **evidence["methods"][method]}), flush=True)
    main = AnalysisContext.load_project_file(str(output), "main")
    assert main.params["s11_modules"]["score_method"] == "scanpy"
    assert context.params["s11_modules"]["score_method"] == "aucell"
    evidence["method_branches_isolated"] = True
    return evidence


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pnst-data", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--pbmc-data", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--score-cells", type=int, default=1500)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    evidence = {"sources": [fingerprint(path) for path in (args.pnst_data, args.metadata, args.pbmc_data)],
                "versions": {name: version(name) for name in ("scanpy", "anndata", "scipy", "decoupler", "numpy", "pandas")}}
    source = BackedExpression(args.pnst_data)
    apply_cell_metadata(source, args.metadata)
    project = output / "pnst_composition"
    context = AnalysisContext(project_name="PNST donor fractions", project_dir=str(project),
                              output_dir=str(project / "outputs"), adata=source)
    context.commit_result("s01_load", StepResult.ok(adata=source), {"cell_metadata": args.metadata})
    params = {"test_method": "cell_proportions", "replicate_col": "patient_id", "paired_design": True,
              "group_col": "tissue_region", "group_1": "core", "group_2": "peri", "celltype_col": "lineage_final",
              "permutation_resamples": 9999, "random_seed": 0, "min_cells_per_replicate": 10}
    started = time.perf_counter()
    result = require(S12DEG().run(source, params, context.output_dir))
    elapsed = time.perf_counter() - started
    context.commit_result("s13_deg", result, params)
    restored = AnalysisContext.load_project_file(str(project))
    assert restored.adata.n_obs == source.n_obs
    assert restored.params["s13_deg"] == params
    assert not list((project / "checkpoints").glob("*.h5ad"))
    directory = Path(context.output_dir) / "13-composition"
    fractions = pd.read_csv(directory / "donor_proportions.csv", index_col=0)
    metadata = pd.read_csv(directory / "donor_metadata.csv", index_col=0)
    table = pd.read_csv(directory / "cell_type_comparison.csv").set_index("cell_type")
    left = fractions.loc[metadata.loc[metadata.condition == "core"].sort_values("donor").index]
    right = fractions.loc[metadata.loc[metadata.condition == "peri"].sort_values("donor").index]
    delta = left.to_numpy() - right.to_numpy()
    null = np.asarray([(delta * np.asarray(signs)[:, None]).mean(axis=0) for signs in product((-1, 1), repeat=len(left))])
    observed = np.abs(delta.mean(axis=0))
    independent_p = (np.abs(null) >= (observed - 1e-14)).mean(axis=0)
    np.testing.assert_allclose(table.loc[fractions.columns, "pvalues"], independent_p)
    evidence["pnst_composition"] = {"source_cells": source.n_obs, "source_genes": source.n_vars,
        "seconds": elapsed, "metrics": result.metrics, "warnings": result.warnings,
        "independent_exact_sign_enumeration_matches": True, "persisted_without_matrix_copy": True,
        "pvalues": table.pvalues.to_dict(), "differences_percentage_points": table.difference_percentage_points.to_dict()}
    print(json.dumps({"step": "pnst_composition", **evidence["pnst_composition"]}), flush=True)
    restored.adata.close()
    indices = np.sort(np.random.default_rng(0).choice(source.n_obs, min(args.score_cells, source.n_obs), replace=False))
    data = anndata.AnnData(source.layers["counts"][indices, :].copy(), obs=source.obs.iloc[indices].copy(), var=source.var.copy(),
        obsm={name: coords[indices].copy() for name, coords in source.obsm.items()})
    source.close()
    data.layers["counts"] = data.X.copy()
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    data.layers["lognorm"] = data.X.copy()
    evidence["pnst_programs"] = check_scores(data, {
        "Schwann": ["SOX10", "S100B", "MPZ", "PLP1"],
        "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
        "T_cell": ["CD3D", "CD3E", "TRAC", "IL7R"],
    }, output / "pnst_programs", "lineage_final")
    data = anndata.read_h5ad(args.pbmc_data)
    data.X = data.layers["counts"].copy()
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    data.layers["lognorm"] = data.X.copy()
    evidence["pbmc_programs"] = check_scores(data, {
        "T_cell": ["CD3D", "CD3E", "TRAC", "IL7R"],
        "B_cell": ["MS4A1", "CD79A", "CD79B", "CD74"],
        "Myeloid": ["LYZ", "LST1", "FCER1G", "TYROBP"],
    }, output / "pbmc_programs", "sample")
    for item in evidence["sources"]:
        assert fingerprint(item["path"])["sha256"] == item["sha256"], "A source file was modified"
        item["unchanged_after_validation"] = True
    evidence["peak_process_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(json.dumps({"success": True, "validation": str(output / "validation.json")}), flush=True)


if __name__ == "__main__":
    main()
