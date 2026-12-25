"""Reproducible integration checks using external, unmodified count files."""

import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

from scatelier.engine.modules.s02_ambient import S02AmbientRNA
from scatelier.engine.modules.s02_qc import S02QC
from scatelier.engine.modules.s13_deg import S12DEG
from scatelier.engine.storage import BackedExpression


def source_evidence(filename):
    path = Path(filename).resolve()
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(4 * 1024**2), b""):
            digest.update(block)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pnst-data")
    parser.add_argument("--annotation-data")
    parser.add_argument("--raw-droplets")
    parser.add_argument("--filtered-cells")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    evidence = {"sources": [source_evidence(path) for path in (args.pnst_data, args.annotation_data, args.raw_droplets, args.filtered_cells) if path]}
    if args.pnst_data:
        before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        started = time.perf_counter()
        data = BackedExpression(args.pnst_data)
        if args.annotation_data:
            from scatelier.engine.shared.samples import apply_cell_metadata
            annotations = BackedExpression(args.annotation_data)
            columns = [column for column in ("patient_id", "capture_id", "sample_id", "tissue_region", "lineage_final") if column in annotations.obs]
            metadata_path = output / "reviewed_cell_metadata.csv"
            annotations.obs[columns].to_csv(metadata_path)
            apply_cell_metadata(data, metadata_path)
            annotations.close()
        evidence["browser"] = {"cells": data.n_obs, "genes": data.n_vars, "load_seconds": time.perf_counter() - started}
        symbols = data.var_names.astype(str)
        for column in ("gene_symbols", "gene_symbol", "gene_names", "symbol"):
            if column in data.var:
                symbols = data.var[column].astype(str)
                break
        gene = next((str(data.var_names[i]) for i, symbol in enumerate(symbols) if symbol == "COL1A1"), str(data.var_names[0]))
        started = time.perf_counter()
        vector = data.gene_vector(gene)
        evidence["browser"].update(gene=gene, gene_seconds=time.perf_counter() - started,
                                   expressing_cells=int((vector > 0).sum()), all_values_finite=bool(np.isfinite(vector).all()))
        assert data.gene_vector(gene) is vector
        evidence["browser"]["peak_rss_delta_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - before
        params = {"test_method": "pseudobulk", "replicate_col": "patient_id", "paired_design": True,
                  "group_col": "tissue_region", "group_1": "core", "group_2": "peri",
                  "celltype_col": "lineage_final", "celltype_1": "Fibroblast"}
        result = S12DEG().run(data, params, str(output / "paired_statistics" / "outputs"))
        print(json.dumps({"step": "paired_statistics", "success": result.success, "messages": result.messages, "errors": result.errors}), flush=True)
        if not result.success:
            raise RuntimeError(result.errors)
        evidence["paired_statistics"] = {"messages": result.messages, "warnings": result.warnings, "summaries": result.artifacts["summaries"]}
        from scatelier.engine.base import StepResult
        from scatelier.engine.context import AnalysisContext
        context = AnalysisContext(project_name="PNST paired design validation", project_dir=str(output / "paired_statistics"),
                                  output_dir=str(output / "paired_statistics" / "outputs"), adata=data)
        context.record_step_result("s01_load", StepResult.ok(adata=data), {"cell_metadata": str(metadata_path)} if args.annotation_data else {})
        context.record_step_result("s13_deg", result, params)
        context.save_project_file()
        data.close()
    if args.raw_droplets and args.filtered_cells:
        cells = sc.read_10x_h5(args.filtered_cells)
        cells.var_names_make_unique()
        cells.obs["sample"] = "PBMC1k"
        cells.obs["source_barcode"] = cells.obs_names.astype(str)
        cells.obs["ambient_raw_path"] = args.raw_droplets
        qc = S02QC().run(cells, {}, str(output / "ambient" / "outputs"))
        if not qc.success:
            raise RuntimeError(qc.errors)
        result = S02AmbientRNA().run(qc.adata, {"raw_data_path": args.raw_droplets}, str(output / "ambient" / "outputs"))
        print(json.dumps({"step": "ambient", "success": result.success, "messages": result.messages, "errors": result.errors}), flush=True)
        if not result.success:
            raise RuntimeError(result.errors)
        before = result.adata.layers["counts_original"]
        after = result.adata.layers["counts"]
        delta = before - after
        assert not delta.nnz or delta.data.min() >= 0
        assert np.allclose(after.data, np.rint(after.data))
        evidence["ambient"] = {"cells": cells.n_obs, "counts_before": int(before.sum()), "counts_after": int(after.sum()),
                               "removed_fraction": float(delta.sum() / before.sum()), "warnings": result.warnings}
        checkpoint = output / "ambient" / "checkpoints" / "s02_ambient.h5ad"
        checkpoint.parent.mkdir(parents=True, exist_ok=True)
        result.adata.write_h5ad(checkpoint)
        gene_changes = pd.DataFrame({"gene": result.adata.var_names,
                                     "before": np.asarray(before.sum(axis=0)).ravel(),
                                     "after": np.asarray(after.sum(axis=0)).ravel()})
        gene_changes.to_csv(output / "ambient" / "gene_count_changes.csv", index=False)
        from scatelier.engine.context import AnalysisContext
        context = AnalysisContext(project_name="PBMC1k SoupX validation", project_dir=str(output / "ambient"),
                                  output_dir=str(output / "ambient" / "outputs"), adata=result.adata)
        context.record_step_result("s01_load", result, {"samples": [{"path": args.filtered_cells}]})
        context.record_step_result("s02_qc", qc, {})
        context.record_step_result("s02_ambient", result, {"raw_data_path": args.raw_droplets})
        context.checkpoint_paths["s02_ambient"] = "checkpoints/s02_ambient.h5ad"
        context.save_project_file()
        from scatelier.engine.modules.s19_export import S19Export
        import zipfile
        exported = S19Export().run(result.adata, {}, context.output_dir)
        assert exported.success and (result.adata.obs["ambient_raw_path"] == args.raw_droplets).all()
        with zipfile.ZipFile(exported.artifacts["archive"]) as archive:
            assert any(name.endswith("/qc_cell_metrics.csv") for name in archive.namelist())
            for name in archive.namelist():
                contents = archive.read(name)
                assert args.raw_droplets.encode() not in contents and args.filtered_cells.encode() not in contents
        evidence["ambient"]["no_input_paths_in_export"] = True
    for source in evidence["sources"]:
        assert source["sha256"] == source_evidence(source["path"])["sha256"], "An input file changed during validation"
        source["unchanged_after_validation"] = True
    (output / "validation.json").write_text(json.dumps(evidence, indent=2, default=str), encoding="utf-8")
    print(json.dumps(evidence, default=str), flush=True)


if __name__ == "__main__":
    main()
