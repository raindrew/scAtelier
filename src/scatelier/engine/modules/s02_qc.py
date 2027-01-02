"""Count-based quality previews, flexible input readers and sample-aware QC artifacts."""

from __future__ import annotations

from collections import Counter
import gzip
import os
import re
from typing import Optional

import anndata
import matplotlib
matplotlib.use("Agg")
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from scipy.sparse import issparse, csr_matrix

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.shared.scanpy_inputs import expression_input, io as scanpy_io
from scatelier.engine.shared.utils import ensure_dir
from scatelier.engine.shared.plot_text import localize_figure
from scatelier.engine.shared.i18n import t


# ===================================================================
# Mitochondrial-prefix detection
# ===================================================================



def _new_subplots(nrows: int, ncols: int, figsize: tuple[float, float]):
    """Create a pure Agg figure, safe for GUI worker threads."""
    fig = Figure(figsize=figsize)
    FigureCanvas(fig)
    axes = fig.subplots(nrows, ncols)
    return fig, np.asarray(axes).ravel()


def _close_figure(fig) -> None:
    fig.clear()


SPECIES_MT_CANDIDATES = {
    "human": [r"^MT-", r"^[mM][tT]-", r"^Mt-", r"^mt-"],
    "mouse": [r"^[mM][tT]-", r"^Mt-", r"^mt-", r"^MT-"],
    "rat":   [r"^[mM][tT]-", r"^Mt-", r"^mt-", r"^MT-"],
}


def detect_mt_pattern(
    feature_names: list[str],
    preferred: str = r"^[mM][tT]-",
    species: str = "",
) -> str:
    """Auto-detect the best MT gene regex pattern for a dataset.

    Uses dataset feature names, never an external application runtime.
    Tests species-specific candidates and picks the one matching most genes.
    Falls back to preferred pattern if it matches.
    """
    candidates = SPECIES_MT_CANDIDATES.get(
        species.lower().strip(), [r"^[mM][tT]-", r"^MT-", r"^Mt-", r"^mt-"]
    )
    patterns = list(dict.fromkeys([preferred] + candidates))  # unique, order kept

    hit_counts = {}
    for pat in patterns:
        try:
            hit_counts[pat] = sum(1 for g in feature_names if re.search(pat, g))
        except re.error:
            hit_counts[pat] = 0

    preferred_hits = hit_counts.get(preferred, 0)
    if preferred_hits > 0:
        return preferred

    best = max(hit_counts, key=hit_counts.get) if hit_counts else preferred
    if hit_counts.get(best, 0) > 0 and best != preferred:
        print(
            f"  Auto-detected MT regex: {best} "
            f"(species={species or 'unknown'}, "
            f"requested {preferred} had {preferred_hits} matches)"
        )
    return best if hit_counts.get(best, 0) > 0 else preferred


# ===================================================================
# Feature-column selection
# ===================================================================

def _score_feature_column(values: list[str]) -> float:
    """Score a feature column to guess whether it holds gene symbols.

    Score symbols, mitochondrial prefixes, duplicate names and feature-ID patterns.
    Symbols score +2 each, MT genes +4, Ensembl IDs -3, duplicates penalized.
    """
    values = [v.strip() for v in values if v and v.strip() and v != "nan"]
    if not values:
        return -float("inf")

    symbol_like = sum(1 for v in values if re.match(r"^[A-Za-z][A-Za-z0-9._-]*$", v))
    ensembl_like = sum(1 for v in values if re.match(
        r"^ENS[A-Z0-9]*G[0-9]+(\.[0-9]+)?$", v, re.IGNORECASE
    ))
    mito_like = sum(1 for v in values if re.match(r"^(MT-|Mt-|mt-)", v))
    dup_penalty = len(values) - len(set(values))

    return symbol_like * 2 + mito_like * 4 - ensembl_like * 3 - dup_penalty


def detect_feature_column(feature_path: str) -> int:
    """Detect which column of features.tsv contains gene symbols.

    Choose a readable symbol column from the current feature table.
    Returns 1 or 2.
    """
    opener = gzip.open if feature_path.endswith(".gz") else open
    try:
        with opener(feature_path, "rt") as f:
            lines = [f.readline() for _ in range(5)]
    except Exception:
        return 1

    lines = [line.strip() for line in lines if line.strip()]
    if not lines:
        return 1

    parts_list = [line.split("\t") for line in lines]
    if not parts_list or len(parts_list[0]) < 2:
        return 1

    col1 = [p[0] if len(p) > 0 else "" for p in parts_list]
    col2 = [p[1] if len(p) > 1 else "" for p in parts_list]

    score1 = _score_feature_column(col1)
    score2 = _score_feature_column(col2)

    valid_col2 = [c2 for c1, c2 in zip(col1, col2) if c2 and c2 != c1]
    if score2 > score1:
        return 2
    if len(valid_col2) >= 1 and score2 >= score1:
        return 2
    return 1


# ===================================================================
# Local expression readers
# ===================================================================

def _find_matching_file(directory: str, patterns: list[str]) -> Optional[str]:
    """Find first file in directory matching any regex pattern.

    Match local input names against the supported format patterns.
    """
    try:
        entries = os.listdir(directory)
    except OSError:
        return None
    for pat in patterns:
        for entry in entries:
            if re.search(pat, entry, re.IGNORECASE):
                return os.path.join(directory, entry)
    return None


def read_10x_flexible(data_path: str) -> csr_matrix:
    """Read 10X data with flexible file name matching.

    Read Matrix Market counts and companion tables with scipy and pandas.
    Handles: matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz (or genes.tsv.gz).
    Auto-detects which feature column contains gene symbols.
    """
    mtx_pat = [r"(^|.*_)matrix\.mtx(\.gz)?$"]
    bc_pat = [r"(^|.*_)barcodes\.tsv(\.gz)?$"]
    feat_pat = [r"(^|.*_)features\.tsv(\.gz)?$", r"(^|.*_)genes\.tsv(\.gz)?$"]

    mtx_path = _find_matching_file(data_path, mtx_pat)
    bc_path = _find_matching_file(data_path, bc_pat)
    feat_path = _find_matching_file(data_path, feat_pat)

    if not mtx_path:
        raise FileNotFoundError(f"Missing matrix.mtx(.gz) in {data_path}")
    if not bc_path:
        raise FileNotFoundError(f"Missing barcodes.tsv(.gz) in {data_path}")
    if not feat_path:
        raise FileNotFoundError(f"Missing features.tsv(.gz) or genes.tsv(.gz) in {data_path}")

    print(f"  10X files: {os.path.basename(mtx_path)} | "
          f"{os.path.basename(bc_path)} | {os.path.basename(feat_path)}")

    feat_col = detect_feature_column(feat_path)
    print(f"  Feature column guess: {feat_col}")

    # Read matrix
    mtx_opener = gzip.open if mtx_path.endswith(".gz") else open
    with mtx_opener(mtx_path, "rb") as f:
        raw = mmread(f)
    if not issparse(raw):
        raw = csr_matrix(raw)

    # Read barcodes
    bc_opener = gzip.open if bc_path.endswith(".gz") else open
    with bc_opener(bc_path, "rt") as f:
        barcodes = [line.strip() for line in f if line.strip()]
    if len(barcodes) != raw.shape[1]:
        raise ValueError(
            f"Expected {raw.shape[1]} barcodes, got {len(barcodes)}"
        )

    # Read features with column auto-detection
    feat_opener = gzip.open if feat_path.endswith(".gz") else open
    feature_names = []
    with feat_opener(feat_path, "rt") as f:
        for line in f:
            parts = line.strip().split("\t")
            first_col = parts[0] if len(parts) > 0 else ""
            sel_col = parts[feat_col - 1] if len(parts) >= feat_col else ""
            name = sel_col if sel_col else first_col
            if not name:
                name = f"feature_{len(feature_names) + 1}"
            feature_names.append(name)

    if len(feature_names) != raw.shape[0]:
        print(f"  Warning: matrix has {raw.shape[0]} rows but {len(feature_names)} features found")
        # Retry with column 1
        feature_names = []
        feat_opener2 = gzip.open if feat_path.endswith(".gz") else open
        with feat_opener2(feat_path, "rt") as f:
            for line in f:
                parts = line.strip().split("\t")
                feature_names.append(parts[0] if parts else f"feature_{len(feature_names)+1}")

    # Deduplicate
    seen = {}
    deduped = []
    for name in feature_names:
        if name in seen:
            seen[name] += 1
            deduped.append(f"{name}__dup{seen[name]}")
        else:
            seen[name] = 0
            deduped.append(name)

    # Build sparse matrix with row/col names
    raw = raw.tocsr()
    return raw, deduped, barcodes


def read_expression_matrix_flexible(data_path: str) -> tuple:
    """Read expression matrix with auto delimiter and transpose detection.

    Use pandas parsing and validate cell/feature orientation.
    Handles CSV, TSV, and space-delimited, auto-detects if transpose needed.
    """
    # Detect delimiter from first line
    opener = gzip.open if data_path.endswith(".gz") else open
    with opener(data_path, "rt") as f:
        first_line = f.readline().strip()

    if "\t" in first_line:
        sep = "\t"
    elif "," in first_line:
        sep = ","
    else:
        sep = r"\s+"

    # Read with pandas
    df = pd.read_csv(data_path, sep=sep, header=0, index_col=None, dtype=str)
    if df.shape[1] < 2:
        raise ValueError("Expression matrix must have at least 2 columns")

    # Extract gene names from first column
    gene_names = df.iloc[:, 0].fillna("").astype(str).tolist()
    gene_names = [g if g else f"gene_{i}" for i, g in enumerate(gene_names)]

    # Handle special 'barcode' column format
    if "barcode" in df.columns:
        barcodes = df["barcode"].astype(str).tolist()
        drop_cols = [c for c in ["barcode", "final_cluster_labels", "library"] if c in df.columns]
        expr = df.drop(columns=drop_cols, errors="ignore")
        # Transpose: genes x cells
        expr_cols = [c for c in expr.columns if c not in drop_cols]
        numeric = expr[expr_cols].apply(pd.to_numeric, errors="coerce")
        return numeric.values.T.astype(np.float32), gene_names, barcodes

    # Remove gene name column(s)
    expr = df.iloc[:, 1:]
    # Detect if second column is also non-numeric (alt gene names)
    try:
        pd.to_numeric(expr.iloc[:, 0])
    except ValueError:
        # Second col is also names -> use it
        alt_names = expr.iloc[:, 0].fillna("").astype(str).tolist()
        valid = [n for n in alt_names if n]
        if len(valid) >= len(gene_names) * 0.5:
            gene_names = [alt_names[i] if alt_names[i] else gene_names[i] for i in range(min(len(gene_names), len(alt_names)))]
        expr = expr.iloc[:, 1:]

    # Filter to numeric columns only
    numeric_cols = []
    for c in expr.columns:
        try:
            pd.to_numeric(expr[c])
            numeric_cols.append(c)
        except (ValueError, TypeError):
            pass

    if not numeric_cols:
        raise ValueError("No numeric expression columns found")

    expr = expr[numeric_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat = expr.values.astype(np.float32)

    # Auto-detect transpose: if rows look like barcodes and cols look like genes
    barcode_like_rows = np.mean([bool(re.search(r"-\d+$", str(g))) for g in gene_names]) > 0.5
    mito_like_cols = np.mean([bool(re.match(r"^(MT-|Mt-|mt-)", str(c))) for c in expr.columns]) > 0
    gene_like_cols = np.mean([bool(re.match(r"^[A-Za-z][A-Za-z0-9._-]*$", str(c))) for c in expr.columns]) > 0.5

    if barcode_like_rows and (mito_like_cols or gene_like_cols):
        print("  Auto-transposing: rows look like barcodes, cols like genes")
        mat = mat.T
        gene_names_temp = list(expr.columns)
        # barcodes from rows -> use gene_names as barcodes
        barcodes = gene_names
        gene_names = gene_names_temp
        return mat, gene_names, barcodes

    # No transpose: rows=genes, cols=cells
    barcodes = list(expr.columns)
    return mat, gene_names, barcodes


def read_sparse_bundle_sample(
    data_path: str, library_identity: str, sample_name: str
) -> csr_matrix:
    """Read sparse bundle format, subsetting for a specific library.

    Select the requested library from the supplied sparse bundle.
    Streams large sparse matrices to avoid memory issues.
    """
    mtx_path = _find_matching_file(data_path, [r"rawcounts.*sparse\.mtx\.gz$", r"\.mtx\.gz$"])
    bc_path = _find_matching_file(data_path, [r"allcells.*cellbarcodes.*\.txt\.gz$", r"cellbarcodes.*\.txt\.gz$"])
    feat_path = _find_matching_file(data_path, [r"allcells.*geneids.*\.txt\.gz$", r"geneids.*\.txt\.gz$"])

    if not all([mtx_path, bc_path, feat_path]):
        raise FileNotFoundError(f"Sparse bundle incomplete in {data_path}")

    # Read barcodes and filter by library
    with gzip.open(bc_path, "rt") as f:
        barcodes = [line.strip() for line in f]
    prefix = library_identity + "_"
    selected_idx = [i for i, bc in enumerate(barcodes) if bc.startswith(prefix)]
    if not selected_idx:
        raise ValueError(f"No barcodes for library {library_identity}")
    col_map = {old: new for new, old in enumerate(selected_idx)}

    print(f"  Sparse bundle subset: {library_identity} -> {len(selected_idx)} cells")

    # Read features
    with gzip.open(feat_path, "rt") as f:
        feat_df = pd.read_csv(f, sep="\t", header=0)
    if feat_df.shape[1] >= 2:
        feature_names = feat_df.iloc[:, 1].fillna(feat_df.iloc[:, 0]).astype(str).tolist()
    else:
        feature_names = feat_df.iloc[:, 0].astype(str).tolist()

    # Stream matrix
    chunk_size = 500000
    rows, cols, vals = [], [], []
    header_read = False
    n_genes = len(feature_names)

    with gzip.open(mtx_path, "rt") as f:
        row_chunk, col_chunk, val_chunk = [], [], []
        for line in f:
            text = line.strip()
            if not text or text.startswith("%"):
                continue
            if not header_read:
                parts = text.split()
                if len(parts) >= 2:
                    n_genes = int(parts[0])
                header_read = True
                continue

            parts = text.split()
            if len(parts) < 3:
                continue

            col_idx = int(parts[1]) - 1  # 1-based -> 0-based
            if col_idx not in col_map:
                continue

            new_col = col_map[col_idx]
            col_chunk.append(new_col)
            row_chunk.append(int(parts[0]) - 1)
            val_chunk.append(float(parts[2]))

            if len(row_chunk) >= chunk_size:
                rows.extend(row_chunk)
                cols.extend(col_chunk)
                vals.extend(val_chunk)
                row_chunk, col_chunk, val_chunk = [], [], []

        # Flush remaining
        rows.extend(row_chunk)
        cols.extend(col_chunk)
        vals.extend(val_chunk)

    if not rows:
        raise ValueError(f"Empty matrix for library {library_identity}")

    from scipy.sparse import coo_matrix
    mat = coo_matrix((vals, (rows, cols)), shape=(n_genes, len(selected_idx)))
    return mat.tocsr(), feature_names, [barcodes[i] for i in selected_idx]


# ===================================================================
# Main QC module
# ===================================================================

@register
class S02QC(BaseModule):
    """Calculate sample-aware QC recommendations without deleting cells."""

    module_id = "s02_qc"
    name = "Quality Control"
    description = "Preview sample-aware quality metrics and filtering recommendations"
    category = "preprocessing"
    dependencies = ["s01_load"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "qc_method": ParamDefinition("qc_method", "QC Method", "choice", "adaptive", choices=["adaptive", "manual", "low_rna", "strict_adaptive", "adaptive_raw", "adaptive_mt"]),
            "species": ParamDefinition("species", "Species", "choice", "auto", choices=["auto", "human", "mouse", "rat", ""]),
            "max_mt_percent": ParamDefinition("max_mt_percent", "Max MT%", "float", 22.0, 0.1, 100.0),
            "cap_high_rna": ParamDefinition("cap_high_rna", "RNA upper limits", "bool", True),
            "n_mads": ParamDefinition("n_mads", "MAD Distance", "float", 5.0, 2.0, 10.0, advanced=True),
            "qc_batch_key": ParamDefinition("qc_batch_key", "QC Sample Column", "str", "sample", advanced=True),
            "min_ncount": ParamDefinition("min_ncount", "Min nCount", "int", 500, 0, 100000, advanced=True),
            "max_ncount": ParamDefinition("max_ncount", "Max nCount", "int", 0, 0, 100000000, advanced=True),
            "min_nfeature": ParamDefinition("min_nfeature", "Min nFeature", "int", 200, 0, 50000, advanced=True),
            "max_nfeature": ParamDefinition("max_nfeature", "Max nFeature", "int", 0, 0, 100000, advanced=True),
            "mt_pattern": ParamDefinition("mt_pattern", "MT Pattern", "str", r"^[mM][tT]-", advanced=True),
            "remove_mt_genes": ParamDefinition("remove_mt_genes", "Remove MT Genes", "bool", False, advanced=True),
            "min_gene_umi": ParamDefinition("min_gene_umi", "Min Cells per Gene", "int", 3, 0, 100, advanced=True),
            "samples": ParamDefinition("samples", "Samples JSON", "str", "[]", advanced=True),
        }

    def run(self, adata=None, params=None, output_dir="", progress=None, *, refresh_corrected=False) -> StepResult:
        import json

        from scatelier.engine.shared.qc import count_source, gene_symbols, recommend_qc
        from scatelier.engine.shared.expression import rna_counts_digest

        params = params or {}
        try:
            samples = params.get("samples", [])
            if isinstance(samples, str):
                samples = json.loads(samples)
            if samples:
                adata = self._load_samples(samples)
            if adata is None or adata.n_obs == 0 or adata.n_vars == 0:
                return StepResult.fail(["Load a non-empty count matrix before running QC."])
            ad = adata.copy()
            if not refresh_corrected and "scatelier_ambient" in ad.uns:
                if "counts_original" not in ad.layers:
                    return StepResult.fail(["Original counts are unavailable. Reload the input before repeating QC."])
                ad.layers["counts"] = ad.layers.pop("counts_original")
                ad.X = ad.layers["counts"].copy()
                del ad.uns["scatelier_ambient"]
            _, layer = count_source(ad)
            # CSVs are written before the context commits. Drop stale application
            # metadata here as well, but never modify the caller's matrix.
            from scatelier.engine.shared.derived_state import discard_derived_state
            if "scatelier_normalization" in ad.uns and "counts" in ad.layers:
                ad.X = ad.layers["counts"].copy()
            discard_derived_state(ad, self.module_id, {"s03_doublets", "s04_filter", "s05_normalize"})
            symbols = gene_symbols(ad)
            from scatelier.engine.shared.input_profile import infer_species
            species = params.get("species", "auto")
            if species in {"auto", ""}:
                species = infer_species(ad)
            pattern = detect_mt_pattern(
                list(symbols), params.get("mt_pattern", r"^[mM][tT]-"), species
            )
            ad.var["mt"] = [bool(re.search(pattern, gene)) for gene in symbols]
            ad.var["ribo"] = [bool(re.match(r"(?i)^RP[SL]", gene)) for gene in symbols]
            ad.var["hb"] = [bool(re.match(r"(?i)^HB[ABDEGMQZ]", gene)) for gene in symbols]
            if progress:
                progress.step_start(100, "Calculating quality metrics; all cells are retained...")
            sc.pp.calculate_qc_metrics(
                ad, qc_vars=["mt", "ribo", "hb"], percent_top=None,
                log1p=True, **expression_input(sc.pp.calculate_qc_metrics, layer, qc=True),
            )
            mt_available = bool(ad.var["mt"].any())
            if not mt_available:
                for key in ("pct_counts_mt", "total_counts_mt", "log1p_total_counts_mt"):
                    if key in ad.obs:
                        ad.obs[key] = np.nan
            qc_params = dict(params)
            qc_params["_sample_qc_params"] = {
                sample.get("name", f"sample_{i}"): sample.get("qc_params", {})
                for i, sample in enumerate(samples or [])
            }
            summary, warnings = recommend_qc(ad, qc_params)
            from scatelier.engine.shared.lineage_qc import assess, loss_signal
            proxies = assess(ad, ad.layers[layer] if layer else ad.X)
            ad.uns["scatelier_qc"]["parameters"] = {
                key: value for key, value in params.items() if key != "samples" and isinstance(value, (str, int, float, bool))
            }
        except (ValueError, TypeError, KeyError, OSError) as exc:
            return StepResult.fail([str(exc)])

        if not mt_available:
            warnings.append(t("No mitochondrial genes matched. MT% is unavailable and was not used for filtering."))
        mt_available = ad.uns["scatelier_qc"]["mt_available"]
        n_flagged = int((~ad.obs["qc_pass"]).sum())
        # A cell may breach several limits. Count each reason, never sum them as cells.
        reasons = Counter(reason for item in ad.obs["qc_reason"] if item for reason in item.split(";"))
        thresholds = ad.uns["scatelier_qc"]["thresholds"]
        mt_limits = thresholds.loc[thresholds.metric.eq("pct_counts_mt") & thresholds.available, "upper"]
        if n_flagged == ad.n_obs:
            warnings.append("Every cell is flagged. Review the thresholds before filtering.")
        qc_dir = ensure_dir(f"{output_dir}/01-qc")
        ad.obs.drop(columns=["ambient_raw_path"], errors="ignore").to_csv(f"{qc_dir}/qc_cell_metrics.csv")
        summary.to_csv(f"{qc_dir}/qc_sample_summary.csv", index=False)
        from scatelier.engine.shared.qc import REFERENCE_COLUMNS, retention_audit, retention_gap
        by_type, gap = retention_audit(ad.obs, ad.uns["scatelier_qc"]["batch_key"])
        tables = ["qc_cell_metrics.csv", "qc_sample_summary.csv", "qc_thresholds.csv"]
        if not proxies.empty:
            proxies.to_csv(f"{qc_dir}/qc_lineage_retention.csv", index=False)
            tables.append("qc_lineage_retention.csv")
        fixed_gap = None
        reference_keys = [key for key in REFERENCE_COLUMNS if key in ad.obs]
        reference_cells = None
        if len(reference_keys) == 1:
            reference_cells = 0 if by_type.empty else int(by_type.cells.sum())
            if reference_cells < ad.n_obs:
                warnings.append(t("QC comparison covers {n:,}/{total:,} labeled cells. Check missing labels and sample prefixes.").format(
                    n=reference_cells, total=ad.n_obs))
        elif reference_keys:
            warnings.append(t("Several reference columns found. QC comparison requires one unambiguous source."))
        if not by_type.empty:
            fixed_gap = retention_gap(by_type, "fixed_pass_pct")
            by_type.to_csv(f"{qc_dir}/qc_reference_retention.csv", index=False)
            tables.append("qc_reference_retention.csv")
        thresholds = ad.uns["scatelier_qc"]["thresholds"]
        thresholds.to_csv(f"{qc_dir}/qc_thresholds.csv", index=False)
        directions = thresholds.groupby("metric")[["below_lower", "above_upper", "nonfinite"]].sum()
        ranges = {
            metric: {
                side: [float(values.min()), float(values.max())]
                for side in ("lower", "upper") if not (values := group[side].dropna()).empty
            }
            for metric, group in thresholds.assign(upper=thresholds["exclusion_upper"]).loc[thresholds.available].groupby("metric")
        }
        # QC tolerates small deviations from integers; never hash rounded values as original counts.
        try:
            digest = rna_counts_digest(ad, matrix=ad.layers[layer] if layer else ad.X)
        except ValueError:
            digest = None
        ad.uns["scatelier_qc"]["count_source"] = layer or "X"

        fig, axes = _new_subplots(1, 3 if mt_available else 2, figsize=(13.5 if mt_available else 9, 5))
        batch_key = params.get("qc_batch_key", "sample")
        batches = ad.obs[batch_key].astype("string").fillna("Unknown").astype(str) if batch_key in ad.obs else pd.Series("all_cells", index=ad.obs_names)
        labels = list(pd.unique(batches))
        for axis, (key, title) in zip(axes, [
            ("n_genes_by_counts", "Genes per Cell"),
            ("total_counts", "Counts per Cell"),
            ("pct_counts_mt", "Mitochondrial %"),
        ]):
            values = [ad.obs.loc[batches == sample, key].to_numpy() for sample in labels]
            # Violin KDE requires a nonconstant distribution; points cover tiny samples.
            for position, vals in enumerate(values, 1):
                vals = vals[np.isfinite(vals)]
                if len(vals) > 1 and np.ptp(vals) > 0:
                    axis.violinplot(vals, positions=[position], showmeans=True)
                elif len(vals):
                    axis.scatter(np.repeat(position, len(vals)), vals, s=9, color="#007aff")
            axis.set_title(title)
            axis.set_xticks(range(1, len(labels) + 1))
            axis.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
        localize_figure(fig)
        fig.tight_layout()
        for extension in ("png", "pdf"):
            fig.savefig(f"{qc_dir}/loaded_qc_violin.{extension}", bbox_inches="tight")
        _close_figure(fig)

        fig, axes = _new_subplots(1, 2 if mt_available else 1, figsize=(13.5 if mt_available else 7, 5))
        colors = np.where(ad.obs["qc_pass"], "#007aff", "#d63b30")
        for axis, metric, title in zip(axes, ["n_genes_by_counts", "pct_counts_mt"], ["Genes per Cell", "Mitochondrial %"]):
            axis.scatter(ad.obs["total_counts"], ad.obs[metric], c=colors, s=4, alpha=0.5, rasterized=True)
            axis.set_xlabel("Counts per Cell")
            axis.set_ylabel(title)
        localize_figure(fig)
        fig.tight_layout()
        for extension in ("png", "pdf"):
            fig.savefig(f"{qc_dir}/loaded_qc_scatter.{extension}", bbox_inches="tight")
        _close_figure(fig)
        if progress:
            progress.step_complete(f"QC preview: {n_flagged:,} flagged; no cells removed")
        return StepResult.ok(
            adata=ad,
            messages=[f"QC preview: {ad.n_obs:,} cells retained; {n_flagged:,} flagged. Apply recommendations in Filter Cells."],
            warnings=warnings,
            artifacts={
                "n_cells_before": ad.n_obs, "n_cells_after": ad.n_obs,
                "n_genes_before": ad.n_vars, "n_genes_after": ad.n_vars,
                "n_flagged": n_flagged, "pct_removed": 0.0,
                "qc_reason_counts": dict(reasons),
                "qc_directions": directions.to_dict("index"),
                "qc_ranges": ranges,
                "qc_high_rna_only": int(ad.obs["qc_high_rna_only"].sum()),
                "qc_rna_review": int(ad.obs["qc_rna_review"].sum()),
                "qc_boundary_review": int(ad.obs["qc_boundary_review"].sum()),
                "qc_low_rna_kept": int(ad.obs["qc_low_rna_kept"].sum()),
                "qc_mt_kept": int(ad.obs["qc_mt_kept"].sum()),
                "qc_mt_candidates": int(ad.obs["qc_mt_candidate"].sum()),
                "qc_lineage_candidates": int(ad.obs.qc_lineage_candidate.sum()) if not proxies.empty else 0,
                "qc_loss_signal": loss_signal(proxies),
                "qc_mad_scale": ad.uns["scatelier_qc"]["mad_scale"],
                "cap_high_rna": ad.uns["scatelier_qc"]["cap_high_rna"],
                "qc_n_mads": ad.uns["scatelier_qc"]["n_mads"],
                "qc_groups": len(summary),
                "rna_sha256": digest,
                "qc_mt_available": mt_available,
                "qc_zero_mt_libraries": ad.uns["scatelier_qc"]["zero_mt_libraries"],
                "qc_mt_upper": float(mt_limits.iloc[0]) if mt_available and mt_limits.nunique() == 1 else None,
                "qc_adaptive_only": int(ad.obs["qc_adaptive_only"].sum()),
                "qc_method": params.get("qc_method", "adaptive"),
                "mt_pattern_used": pattern, "species": species, "qc_dir": qc_dir,
                "figures": ["loaded_qc_violin.png", "loaded_qc_scatter.png", "loaded_qc_violin.pdf", "loaded_qc_scatter.pdf"],
                "tables": tables, "qc_retention_gap_pp": gap, "qc_fixed_gap_pp": fixed_gap,
                "qc_retention_interval": "wilson95" if not by_type.empty else "",
                "qc_reference_cells": reference_cells,
            },
        )

    @staticmethod
    def _load_samples(samples):
        """Keep legacy matrix imports on the same non-destructive QC path."""
        adatas = []
        for i, sample in enumerate(samples):
            name = sample.get("name", f"sample_{i}")
            path = sample.get("data_path", sample.get("path", ""))
            data_type = sample.get("data_type", "10X")
            if path.lower().endswith(".h5ad"):
                ad = scanpy_io.read_h5ad(path)
            elif path.lower().endswith(".h5"):
                ad = scanpy_io.read_10x_h5(path)
            else:
                if data_type == "Sparse Bundle Folder":
                    matrix, genes, barcodes = read_sparse_bundle_sample(path, sample.get("library_identity", ""), name)
                elif data_type.startswith("Expression Matrix"):
                    matrix, genes, barcodes = read_expression_matrix_flexible(path)
                elif data_type == "Seurat RDS":
                    raise ValueError("Convert Seurat RDS to H5AD or 10X before loading.")
                else:
                    matrix, genes, barcodes = read_10x_flexible(path)
                suffix = sample.get("split_suffix", "").lstrip("-_")
                if suffix:
                    keep = [j for j, barcode in enumerate(barcodes) if barcode.endswith((f"-{suffix}", f"_{suffix}"))]
                    if not keep:
                        raise ValueError(f"No barcodes match suffix '{suffix}' in {name}.")
                    matrix, barcodes = matrix[:, keep], [barcodes[j] for j in keep]
                ad = anndata.AnnData(matrix.T.tocsr(), obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
            ad.obs["sample"] = name
            ad.obs["group"] = sample.get("group", name)
            ad.var_names_make_unique()
            adatas.append(ad)
        return adatas[0] if len(adatas) == 1 else anndata.concat(
            adatas, join="outer", merge="first", index_unique="-", keys=[str(i) for i in range(len(adatas))]
        )
