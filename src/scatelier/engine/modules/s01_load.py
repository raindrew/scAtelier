"""S01: Load multi-sample 10x Genomics data."""

import os
from pathlib import Path
from typing import Any

import anndata
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.qc import gene_symbols
from scatelier.engine.shared.samples import apply_sample_defaults
from scatelier.engine.shared.scanpy_inputs import io


def _input_overview(data):
    from scatelier.engine.shared.input_profile import input_profile
    from scatelier.engine.shared.samples import missing_labels
    return {
        "input_profile": input_profile(data),
        "n_cells": data.n_obs, "n_genes": data.n_vars,
        "n_donors": int(data.obs["donor"].nunique()) if "donor" in data.obs and not missing_labels(data.obs["donor"]).any() else None,
        "standard_mt_found": any(symbol.lower().startswith("mt-") for symbol in gene_symbols(data)),
    }


@register
class S01LoadData(BaseModule):
    module_id = "s01_load"
    name = "Load Multi-Sample Data"
    description = "Load 10x Genomics data from multiple sample directories"
    category = "io"
    dependencies = []

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "load_mode": ParamDefinition("load_mode", "H5AD Loading", "choice", "auto", choices=["auto", "memory", "backed"], advanced=True),
            "sample_table": ParamDefinition("sample_table", "Sample Table", "str", "", advanced=True),
            "cell_metadata": ParamDefinition("cell_metadata", "Cell Metadata Table", "str", "", advanced=True),
            "raw_data_path": ParamDefinition("raw_data_path", "Raw Droplet Matrix", "str", "", advanced=True),
            "data_root": ParamDefinition(
                key="data_root", label="Data Root Directory",
                type="str", default="", help="Parent directory containing sample subdirectories",
            ),
            "samples": ParamDefinition(
                key="samples", label="Sample Definitions",
                type="str", default="",
                help="JSON list: [{\"name\":\"P1_tumor\",\"path\":\"/data/P1_tumor/\",\"group\":\"tumor\"}]",
            ),
            "min_cells": ParamDefinition(
                key="min_cells", label="Min Cells per Gene",
                type="int", default=0, min=0, max=100,
                help="Filter genes detected in fewer than this many cells",
            ),
            "min_genes": ParamDefinition(
                key="min_genes", label="Min Genes per Cell",
                type="int", default=0, min=0, max=500,
                help="Filter cells with fewer than this many genes",
            ),
        }

    def run(
        self,
        adata: anndata.AnnData = None,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        import json

        params = params or {}
        if params.get("sample_table"):
            from scatelier.engine.shared.samples import read_sample_table
            try:
                params = {**params, "samples": read_sample_table(params["sample_table"])}
            except (OSError, ValueError) as exc:
                return StepResult.fail([str(exc)])
        samples_json = params.get("samples", "[]")
        if isinstance(samples_json, str):
            samples = json.loads(samples_json)
        else:
            samples = samples_json

        if not samples:
            return StepResult.fail(["No samples defined. Provide a 'samples' JSON list."])
        load_mode = params.get("load_mode", "auto")
        if load_mode not in {"auto", "memory", "backed"}:
            return StepResult.fail(["H5AD loading must be auto, memory, or backed."])
        if load_mode == "backed" and (len(samples) != 1 or not str(samples[0].get("data_path", samples[0].get("path", ""))).lower().endswith((".h5ad", ".h5"))):
            return StepResult.fail(["On-demand browsing requires one existing H5AD file. Use in-memory loading to merge raw capture libraries."])
        if len(samples) == 1:
            path = str(samples[0].get("data_path", samples[0].get("path", "")))
            on_demand = load_mode == "backed" or (load_mode == "auto" and os.path.isfile(path) and os.path.getsize(path) > 512 * 1024**2)
            if on_demand and path.lower().endswith((".h5ad", ".h5")):
                from scatelier.engine.storage import open_backed
                backed = None
                try:
                    backed = open_backed(path)
                    apply_sample_defaults(backed, samples[0], params.get("raw_data_path"))
                    if params.get("cell_metadata"):
                        from scatelier.engine.shared.samples import apply_cell_metadata
                        apply_cell_metadata(backed, params["cell_metadata"])
                except (OSError, ValueError, KeyError) as exc:
                    if backed is not None:
                        backed.close()
                    return StepResult.fail([f"Cannot open H5AD for on-demand browsing: {exc}"])
                return StepResult.ok(
                    adata=backed, messages=[f"On-demand data: {backed.n_obs:,} cells, {backed.n_vars:,} genes. Expression layers stay on disk."],
                    artifacts={**_input_overview(backed), "n_samples": 1, "load_mode": "backed", "sample_definitions": samples},
                )

        if progress:
            progress.step_start(len(samples), "Loading samples...")

        adatas = []
        libraries = set()
        for i, sample in enumerate(samples):
            name = sample.get("name", f"sample_{i}")
            data_path = sample.get("data_path", sample.get("path", ""))
            data_type = sample.get("data_type", "10X")

            if data_path == "[local path omitted]":
                return StepResult.fail([t("This report omits local paths. Select the original data again.")])
            if not data_path or not os.path.exists(data_path):
                return StepResult.fail([f"Sample '{name}': data path not found: {data_path}"])

            if progress:
                progress.step_progress(
                    int((i / len(samples)) * 100),
                    f"Loading {name}..."
                )

            try:
                if data_type == "10X" and os.path.isdir(data_path):
                    ad = io.read_10x_mtx(
                        data_path, var_names="gene_symbols", cache=False
                    )
                elif data_path.lower().endswith(".h5ad"):
                    ad = io.read_h5ad(data_path)
                elif data_path.lower().endswith(".h5"):
                    ad = io.read_10x_h5(data_path)
                else:
                    # Try as 10X directory
                    ad = io.read_10x_mtx(
                        data_path, var_names="gene_symbols", cache=False
                    )
            except Exception as e:
                if os.path.isdir(data_path):
                    folder = Path(data_path)
                    missing = ["/".join(group) for group in (("matrix.mtx",), ("barcodes.tsv",),
                                                            ("features.tsv", "genes.tsv"))
                               if not any((folder / (file + ext)).is_file() for file in group for ext in ("", ".gz"))]
                    if missing:
                        return StepResult.fail([t("Incomplete 10x folder for {name}. Missing (plain or .gz): {files}.").format(
                            name=name, files=", ".join(missing))])
                if data_path.lower().endswith((".h5", ".h5ad")) and "truncated file" in str(e).lower():
                    return StepResult.fail([t("Incomplete HDF5 file for {name}. Check the file size or download it again.").format(name=name)])
                return StepResult.fail([f"Failed to load {name}: {e}"])

            # Preserve sample/group metadata in already assembled h5ad files.
            if "source_barcode" not in ad.obs:
                ad.obs["source_barcode"] = ad.obs_names.astype(str)
            apply_sample_defaults(ad, {"name": name, **sample}, params.get("raw_data_path"))
            if not ad.obs_names.is_unique or (ad.obs_names.str.strip() == "").any():
                return StepResult.fail(["Cell IDs must be nonempty and unique within each input. Include library prefixes."])
            if len(samples) > 1:
                captures = set(ad.obs["sample"].dropna().astype(str))
                if libraries.intersection(captures):
                    return StepResult.fail(["Library IDs overlap between inputs. Supply unique sample labels before combining files."])
                libraries.update(captures)
                ad.obs_names = [f"{name}_{bc}" for bc in ad.obs_names]
            ad.var_names_make_unique()
            adatas.append(ad)

        if not adatas:
            return StepResult.fail(["No samples were loaded successfully."])

        # Merge samples while preserving feature metadata. A single h5ad should
        # not be passed through concat because it can drop var annotations such
        # as gene_names that are needed for readable marker outputs.
        if len(adatas) == 1:
            merged = adatas[0].copy()
        else:
            merged = anndata.concat(
                adatas,
                axis=0,
                join="outer",
                merge="first",
                uns_merge="first",
                fill_value=0,
            )
            from scatelier.engine.shared.assay_panels import preserve
            try:
                preserve(merged, adatas)
            except ValueError as exc:
                return StepResult.fail([str(exc)])

        # Loading should preserve the source matrix. Optional coarse filtering is
        # available for CLI/batch imports but disabled by default in the GUI.
        if not merged.obs_names.is_unique:
            return StepResult.fail(["Cell IDs collide after combining inputs. Choose distinct library prefixes."])
        min_cells = int(params.get("min_cells", 0) or 0)
        if params.get("cell_metadata"):
            from scatelier.engine.shared.samples import apply_cell_metadata
            try:
                apply_cell_metadata(merged, params["cell_metadata"])
            except (OSError, ValueError) as exc:
                return StepResult.fail([str(exc)])
        min_genes = int(params.get("min_genes", 0) or 0)
        if min_cells > 0:
            sc.pp.filter_genes(merged, min_cells=min_cells)
        if min_genes > 0:
            sc.pp.filter_cells(merged, min_genes=min_genes)

        if progress:
            progress.step_complete(
                f"Loaded {len(samples)} samples: {merged.n_obs} cells x {merged.n_vars} genes"
            )

        return StepResult.ok(
            adata=merged,
            messages=[f"Loaded {len(samples)} samples: {merged.n_obs} cells x {merged.n_vars} genes"],
            artifacts={
                "n_samples": len(samples),
                **_input_overview(merged),
                "samples": [s.get("name", "") for s in samples],
                "sample_definitions": samples,
            },
        )
