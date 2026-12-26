"""Optional per-library SoupX correction embedded in the QC workflow."""

import json
import tempfile
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.io import mmread, mmwrite

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.rbridge.manager import RManager
from scatelier.engine.shared.qc import count_source
from scatelier.engine.shared.scanpy_inputs import compute_neighbors


@register
class S02AmbientRNA(BaseModule):
    module_id = "s02_ambient"
    name = "Ambient RNA Correction"
    description = "SoupX correction using matched raw droplets and cell count matrices"
    category = "preprocessing"
    dependencies = ["s02_qc"]
    gui_hidden = True

    def parameters(self):
        return {
            "raw_data_path": ParamDefinition("raw_data_path", "Raw Droplet Matrix", "str", ""),
            "library_col": ParamDefinition("library_col", "Capture Library Column", "str", "sample", advanced=True),
            "contamination": ParamDefinition("contamination", "Contamination Fraction", "float", 0.0, 0.0, 0.5, advanced=True),
        }

    def run(self, adata=None, params=None, output_dir="", progress=None):
        from scatelier.engine.modules.s02_qc import S02QC

        params = params or {}
        try:
            fraction = float(params.get("contamination", 0))
        except (ValueError, TypeError):
            return StepResult.fail(["Contamination fraction must be a number between 0 and 0.5."])
        if not np.isfinite(fraction) or not 0 <= fraction <= 0.5:
            return StepResult.fail(["Contamination fraction must be between 0 and 0.5; 0 estimates it automatically."])
        if adata is None or getattr(adata, "isbacked", False):
            return StepResult.fail(["Load raw cell counts into memory before SoupX correction."])
        if "lognorm" in adata.layers or "regressed" in adata.layers:
            return StepResult.fail(["Run ambient correction before normalization. Reload original counts to avoid retaining stale normalized expression."])
        library_col = params.get("library_col", "sample")
        if library_col not in adata.obs or adata.obs[library_col].isna().any():
            return StepResult.fail([f"A complete capture-library column is required: {library_col}"])
        try:
            source, _ = count_source(adata)
            if "counts_original" in adata.layers:
                source = adata.layers["counts_original"]
            libraries = adata.obs[library_col].astype(str).to_numpy()
            if any(not value.strip() for value in libraries):
                raise ValueError("Capture-library identifiers cannot be blank.")
            corrected_parts, positions, summaries = [], [], []
            seen_raw = set()
            folder = Path(output_dir) / "01-qc" / "ambient"
            folder.mkdir(parents=True, exist_ok=True)
            for index, library in enumerate(pd.unique(libraries)):
                selected = np.flatnonzero(libraries == library)
                raw_path = str(params.get("raw_data_path", "")).strip()
                if not raw_path and "ambient_raw_path" in adata.obs:
                    paths = adata.obs.iloc[selected]["ambient_raw_path"].dropna().astype(str).unique()
                    if len(paths) == 1:
                        raw_path = paths[0]
                if not raw_path or not Path(raw_path).exists():
                    raise ValueError(f"Raw droplets are missing for library '{library}'. Supply the matching unfiltered 10X matrix; filtered cells alone are insufficient.")
                if len(pd.unique(libraries)) > 1 and params.get("raw_data_path"):
                    raise ValueError("Multiple libraries require one matched raw_data_path per sample in the sample table; one pooled droplet matrix cannot be reused.")
                resolved = str(Path(raw_path).resolve())
                if resolved in seen_raw:
                    raise ValueError("A raw droplet matrix was reused for different capture libraries. Supply a separate matched matrix per capture.")
                seen_raw.add(resolved)
                raw = sc.read_10x_h5(raw_path) if Path(raw_path).is_file() else sc.read_10x_mtx(raw_path, var_names="gene_symbols", cache=False)
                raw.var_names_make_unique()
                gene_keys = adata.var_names
                raw_keys = raw.var_names
                if "gene_ids" in adata.var and "gene_ids" in raw.var:
                    gene_keys = pd.Index(adata.var["gene_ids"].astype(str))
                    raw_keys = pd.Index(raw.var["gene_ids"].astype(str))
                if not raw_keys.is_unique or not gene_keys.is_unique:
                    raise ValueError("SoupX requires unique aligned gene identifiers.")
                gene_indices = raw_keys.get_indexer(gene_keys)
                if (gene_indices < 0).any():
                    raise ValueError("Raw droplets and cells do not contain the same features. Verify genome/reference and gene identifiers.")
                barcodes = adata.obs.iloc[selected]["source_barcode"].astype(str).to_numpy() if "source_barcode" in adata.obs else adata.obs_names[selected].astype(str).to_numpy()
                if not pd.Index(barcodes).is_unique:
                    raise ValueError("Cell barcodes must be unique within each capture library.")
                barcode_indices = raw.obs_names.get_indexer(barcodes)
                if (barcode_indices < 0).any():
                    raise ValueError("Some cell barcodes are absent from raw droplets. Verify the library pairing and source barcodes.")
                counts = sparse.csr_matrix(source[selected, :])
                if not np.isfinite(counts.data).all() or (counts.data < 0).any() or not np.allclose(counts.data, np.rint(counts.data), rtol=0, atol=1e-6):
                    raise ValueError("SoupX requires finite non-negative integer cell counts, not normalized expression.")
                droplet_counts = sparse.csr_matrix(raw.X[:, gene_indices])
                if (droplet_counts[barcode_indices] != counts).nnz:
                    raise ValueError("Matched cell barcodes have different raw counts; these matrices are not the same uncorrected capture library.")
                if raw.n_obs <= len(selected):
                    raise ValueError("The supplied raw matrix has no additional droplets; an unfiltered droplet matrix is required.")
                totals = np.asarray(droplet_counts.sum(axis=1)).ravel()
                background = (totals > 0) & (totals <= 100)
                background[barcode_indices] = False
                if background.sum() < 100:
                    raise ValueError("Too few low-UMI background droplets were found. Verify that this is the unfiltered raw matrix, not another filtered cell matrix.")
                model_rows = background.copy()
                model_rows[barcode_indices] = True
                model_barcodes = raw.obs_names[model_rows]
                model_droplets = droplet_counts[model_rows]
                labels = self._temporary_clusters(counts)
                destination = folder / f"library_{index + 1:03d}"
                destination.mkdir(exist_ok=True)
                if progress:
                    progress.step_progress(int(index / len(pd.unique(libraries)) * 100), f"SoupX: {library}")
                corrected, summary = self._correct_library(counts, model_droplets, adata.var_names, barcodes, model_barcodes, labels, params, destination)
                if corrected.shape != counts.shape or (corrected < 0).nnz or (corrected - counts).max() > 0:
                    raise ValueError("SoupX returned invalid dimensions or increased count values; no corrected data were applied.")
                summary.update(library=str(library), input_cells=len(selected), droplets=raw.n_obs,
                               model_droplets=int(model_rows.sum()), background_droplets=int(background.sum()),
                               counts_before=int(counts.sum()), counts_after=int(corrected.sum()))
                summaries.append(summary)
                corrected_parts.append(corrected)
                positions.extend(selected.tolist())
            stacked = sparse.vstack(corrected_parts, format="csr")
            order = np.argsort(positions)
            result_data = adata.copy()
            result_data.layers["counts_original"] = source.copy()
            result_data.layers["counts"] = stacked[order]
            result_data.X = result_data.layers["counts"].copy()
            table = pd.DataFrame(summaries)
            table.to_csv(folder / "ambient_library_summary.csv", index=False)
            result_data.uns["scatelier_ambient"] = {"method": "SoupX", "libraries": table}
            qc_config = adata.uns.get("scatelier_qc", {})
            qc_params = dict(qc_config.get("parameters", {}))
            refreshed = S02QC().run(result_data, qc_params, output_dir, refresh_corrected=True)
            if not refreshed.success:
                return StepResult.fail(["Corrected counts were produced, but QC refresh failed.", *refreshed.errors])
            removed = int(table["counts_before"].sum() - table["counts_after"].sum())
            refreshed.messages.insert(0, f"SoupX corrected {len(summaries)} capture libraries; removed {removed:,} counts. Original counts are preserved.")
            refreshed.artifacts.update(ambient_libraries=len(summaries), ambient_removed_counts=removed,
                                       ambient_summary=str(folder / "ambient_library_summary.csv"))
            return refreshed
        except Exception as exc:
            return StepResult.fail([f"Ambient RNA correction did not complete: {exc}"])

    @staticmethod
    def _temporary_clusters(counts):
        work = anndata.AnnData(counts.copy())
        if work.n_obs < 30 or work.n_vars < 30:
            raise ValueError("Automatic SoupX clustering needs at least 30 cells and 30 genes per library.")
        sc.pp.filter_genes(work, min_cells=3)
        sc.pp.normalize_total(work, target_sum=1e4)
        sc.pp.log1p(work)
        sc.pp.highly_variable_genes(work, n_top_genes=min(2000, work.n_vars))
        work = work[:, work.var["highly_variable"]].copy()
        sc.tl.pca(work, n_comps=min(20, work.n_vars - 1, work.n_obs - 1), random_state=0)
        compute_neighbors(work, n_neighbors=min(15, work.n_obs - 1), random_state=0)
        sc.tl.leiden(work, resolution=0.5, flavor="igraph", n_iterations=2, directed=False, random_state=0)
        return work.obs["leiden"].astype(str).to_numpy()

    @staticmethod
    def _correct_library(counts, droplets, genes, cells, raw_barcodes, labels, params, destination):
        with tempfile.TemporaryDirectory(prefix="soupx-") as temporary:
            temporary = Path(temporary)
            config = {name: str(temporary / filename) for name, filename in {
                "toc": "cells.mtx", "tod": "droplets.mtx", "genes": "genes.tsv", "cells": "cells.tsv",
                "droplets": "barcodes.tsv", "clusters": "clusters.tsv", "corrected": "corrected.mtx",
            }.items()}
            config.update({name: str(destination / filename) for name, filename in {
                "fractions": "contamination_fractions.csv", "profile": "soup_profile.csv", "summary": "method.json",
            }.items()})
            config.update(seed=0, contamination=float(params.get("contamination", 0)))
            mmwrite(config["toc"], counts.T)
            mmwrite(config["tod"], droplets.T)
            Path(config["genes"]).write_text("\n".join(map(str, genes)) + "\n")
            Path(config["cells"]).write_text("\n".join(map(str, cells)) + "\n")
            Path(config["droplets"]).write_text("\n".join(map(str, raw_barcodes)) + "\n")
            pd.DataFrame({"cell": cells, "cluster": labels}).to_csv(config["clusters"], sep="\t", index=False)
            config_path = temporary / "config.json"
            config_path.write_text(json.dumps(config), encoding="utf-8")
            process = RManager().run("soupx", [str(config_path)])
            (destination / "run.log").write_text(process.stdout + "\n" + process.stderr, encoding="utf-8")
            corrected = sparse.csr_matrix(mmread(config["corrected"]).T)
            return corrected, json.loads(Path(config["summary"]).read_text())
