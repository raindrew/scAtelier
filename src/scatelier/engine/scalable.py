"""All-cell streaming QC and normalization, with explicitly sampled reference mapping."""

import json
from pathlib import Path
import time

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits
import scanpy as sc
from numba import get_num_threads

from scatelier.engine.base import StepResult
from scatelier.engine.shared.scanpy_inputs import compute_neighbors
from scatelier.engine.shared.i18n import t


def normalized(block, totals):
    matrix = sparse.csr_matrix(block, dtype=np.float32, copy=True)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix = matrix.multiply((np.float32(10000) / np.maximum(totals, 1).astype(np.float32))[:, None]).tocsr()
    np.log1p(matrix.data, out=matrix.data)
    return matrix


def run_scalable(data, params, output_dir, progress=None):
    """No full matrix, dense cell-by-gene array, or all-cell neighbor graph is built."""
    started = time.perf_counter()
    rows = int(params.get("chunk_cells", 4096))
    reference_size = int(params.get("reference_cells", 30000))
    seed = int(params.get("random_seed", 0))
    if not 128 <= rows <= 16384 or not 20 <= reference_size <= 100000:
        return StepResult.fail(["Chunk cells must be 128-16384 and reference cells 20-100000."])
    counts = data.layers.get("counts", data.X)
    n_cells, n_genes = data.shape
    if n_cells < 20 or n_genes < 4:
        return StepResult.fail(["Scalable reference analysis requires at least 20 cells and four genes."])
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)

    def report(percent, message):
        if progress:
            progress.step_progress(percent, message)

    totals = np.zeros(n_cells, dtype=np.int64)
    detected = np.zeros(n_cells, dtype=np.int32)
    mitochondrial = np.zeros(n_cells, dtype=np.int64)
    gene_totals = np.zeros(n_genes, dtype=np.int64)
    from scatelier.engine.shared.qc import gene_symbols
    symbols = pd.Series(gene_symbols(data), index=data.var_names)
    mt = symbols.str.upper().str.startswith("MT-").to_numpy()
    common_markers = {"GAD1", "GAD2", "SLC17A7", "SLC17A6", "NEUROD6", "AQP4", "PDGFRA", "MBP",
                      "PTPRC", "CD3D", "MS4A1", "LYZ", "COL1A1", "SOX10"}
    marker_indices = np.flatnonzero(symbols.str.upper().isin(common_markers).to_numpy())[:16]
    marker_vectors = np.empty((n_cells, len(marker_indices)), dtype=np.float32)
    for start in range(0, n_cells, rows):
        stop = min(start + rows, n_cells)
        block = sparse.csr_matrix(counts[start:stop, :])
        block.sum_duplicates()
        block.eliminate_zeros()
        if not np.isfinite(block.data).all() or (block.data < 0).any() or not np.allclose(block.data, np.rint(block.data), rtol=0, atol=1e-6):
            return StepResult.fail(["Scalable analysis requires nonnegative integer raw counts, not normalized expression."])
        totals[start:stop] = np.asarray(block.sum(axis=1)).ravel()
        detected[start:stop] = np.diff(block.indptr)
        mitochondrial[start:stop] = np.asarray(block[:, mt].sum(axis=1)).ravel()
        gene_totals += np.asarray(block.sum(axis=0)).ravel().astype(np.int64)
        marker_vectors[start:stop] = block[:, marker_indices].toarray()
        report(int(25 * stop / n_cells), f"Count QC: {stop:,}/{n_cells:,} cells")
    pct_mt = mitochondrial / np.maximum(totals, 1) * 100
    passed = (detected >= int(params.get("reference_min_genes", 200))) & (pct_mt <= float(params.get("reference_max_mt", 20))) & (totals > 0)
    eligible = np.flatnonzero(passed)
    if len(eligible) < 20:
        return StepResult.fail(["Fewer than 20 cells pass the reference QC settings. Review counts and thresholds."])
    if hasattr(data, "cache_gene_vector"):
        layer = "counts" if "counts" in data.layers else "X"
        for column, index_value in enumerate(marker_indices):
            data.cache_gene_vector(data.var_names[index_value], marker_vectors[:, column], layer=layer)
    del marker_vectors
    fit_indices = np.sort(np.random.default_rng(seed).choice(eligible, min(reference_size, len(eligible)), replace=False))
    blocks = []
    for start in range(0, n_cells, rows):
        stop = min(start + rows, n_cells)
        selected = fit_indices[(fit_indices >= start) & (fit_indices < stop)]
        if len(selected):
            blocks.append(sparse.csr_matrix(counts[start:stop, :])[selected - start])
    reference = anndata.AnnData(normalized(sparse.vstack(blocks), totals[fit_indices]), var=data.var.copy())
    del blocks
    n_hvgs = min(int(params.get("reference_hvgs", 2000)), n_genes)
    if n_hvgs < 4:
        return StepResult.fail(["At least four reference genes are required."])
    sc.pp.highly_variable_genes(reference, n_top_genes=n_hvgs, flavor="seurat")
    hvg = np.flatnonzero(reference.var["highly_variable"].to_numpy())
    if len(hvg) < 4:
        return StepResult.fail(["Too few variable genes to fit a reference."])
    dimensions = min(int(params.get("n_pcs", 30)), len(hvg) - 1, reference.n_obs - 1)
    jobs = min(4, get_num_threads())
    with threadpool_limits(limits=jobs):
        report(30, f"Fitting SVD and Leiden/UMAP on {reference.n_obs:,} reference cells")
        model = TruncatedSVD(n_components=dimensions, random_state=seed, n_iter=3)
        coordinates = model.fit_transform(reference.X[:, hvg]).astype(np.float32)
        reference.obsm["X_svd"] = coordinates
        compute_neighbors(reference, n_neighbors=min(int(params.get("n_neighbors", 15)), reference.n_obs - 1),
                        use_rep="X_svd", random_state=seed)
        sc.tl.leiden(reference, flavor="igraph", directed=False, n_iterations=2,
                     resolution=float(params.get("leiden_resolution", .5)), random_state=seed)
        sc.tl.umap(reference, min_dist=float(params.get("umap_min_dist", .3)),
                   spread=float(params.get("umap_spread", 1)), random_state=seed)
        from pynndescent import NNDescent
        report(55, "Preparing approximate reference-neighbor index")
        index = NNDescent(coordinates, n_neighbors=min(20, reference.n_obs - 1), random_state=seed, n_jobs=1)
        index.prepare()
        labels = reference.obs["leiden"].cat.codes.to_numpy()
        names = reference.obs["leiden"].cat.categories.astype(str).to_numpy()
        embedding = np.full((n_cells, 2), np.nan, dtype=np.float32)
        reduced = np.zeros((n_cells, dimensions), dtype=np.float32)
        projected_labels = np.full(n_cells, "Unassigned", dtype=object)
        confidence = np.zeros(n_cells, dtype=np.float32)
        distance = np.zeros(n_cells, dtype=np.float32)
        probe = None
        for start in range(0, n_cells, rows):
            stop = min(start + rows, n_cells)
            matrix = normalized(counts[start:stop, :], totals[start:stop])[:, hvg]
            projected = model.transform(matrix).astype(np.float32)
            neighbors, distances = index.query(projected, k=min(5, reference.n_obs))
            weights = 1 / np.maximum(distances, 1e-8)
            weights /= weights.sum(axis=1, keepdims=True)
            votes = np.zeros((stop - start, len(names)), dtype=np.float32)
            for column in range(neighbors.shape[1]):
                votes[np.arange(stop - start), labels[neighbors[:, column]]] += weights[:, column]
            reduced[start:stop] = projected
            embedding[start:stop] = np.sum(reference.obsm["X_umap"][neighbors] * weights[:, :, None], axis=1)
            projected_labels[start:stop] = names[votes.argmax(axis=1)]
            confidence[start:stop] = votes.max(axis=1)
            distance[start:stop] = distances[:, 0]
            if probe is None:
                held_out = np.flatnonzero(~np.isin(np.arange(start, stop), fit_indices))[:256]
                if len(held_out):
                    probe = (projected[held_out], neighbors[held_out, 0])
            report(60 + int(35 * stop / n_cells), f"Projecting all cells: {stop:,}/{n_cells:,}")
        embedding[fit_indices] = reference.obsm["X_umap"]
        projected_labels[fit_indices] = reference.obs["leiden"].astype(str).to_numpy()
        projected_labels[~passed] = "QC excluded"
        projected_labels[totals == 0] = "Unassigned"
        embedding[totals == 0] = np.nan
        recall = None
        if probe is not None:
            exact = NearestNeighbors(n_neighbors=1, algorithm="brute").fit(coordinates)
            exact_distances, _ = exact.kneighbors(probe[0])
            ann_distance = np.linalg.norm(probe[0] - coordinates[probe[1]], axis=1)
            recall = float(np.mean(ann_distance <= exact_distances[:, 0] * 1.01 + 1e-5))
    observation = data.obs.copy()
    observation["total_counts"] = totals
    observation["n_genes_by_counts"] = detected
    observation["pct_counts_mt"] = pct_mt if mt.any() else np.nan
    observation["reference_qc_pass"] = passed
    observation["leiden_reference"] = pd.Categorical(projected_labels)
    observation["reference_agreement"] = confidence
    observation["reference_distance"] = distance
    metrics = {"input_cells": n_cells, "input_genes": n_genes, "qc_pass_cells": int(passed.sum()),
               "mt_available": bool(mt.any()),
               "reference_cells": len(fit_indices), "reference_hvgs": len(hvg), "svd_dimensions": dimensions,
               "reference_clusters": len(names), "total_umis": int(totals.sum()),
               "marker_vectors_warmed": len(marker_indices),
               "zero_count_cells": int((totals == 0).sum()), "projection_probe_distance_agreement": recall,
               "execution_seconds": round(time.perf_counter() - started, 3)}
    method = {"method": "sampled_reference_svd_leiden_umap_knn_projection", "random_seed": seed,
              "parameters": params, "metrics": metrics,
              "scope": "Count QC and log1p(CP10K) for all cells; HVG, uncentered SVD, Leiden and UMAP fit only on reference cells; weighted nearest-reference projection for others. No doublet, ambient or batch correction."}
    summary = output / "scalable_analysis.json"
    summary.write_text(json.dumps(method, indent=2), encoding="utf-8")
    observation.to_csv(output / "cell_analysis.csv.gz", compression="gzip")
    pd.DataFrame({"gene_id": data.var_names, "gene_symbol": symbols.to_numpy(), "total_counts": gene_totals}).to_csv(output / "gene_counts.csv", index=False)
    np.savez_compressed(output / "reference_model.npz", fit_indices=fit_indices, hvg_indices=hvg,
                        svd_components=model.components_, reference_svd=coordinates,
                        reference_umap=reference.obsm["X_umap"], reference_cluster=labels)
    data.obs = observation
    data.obsm["X_svd_reference"] = reduced
    data.obsm["X_umap_reference"] = embedding
    data.uns["scatelier_scalable"] = {"method": method["method"], "random_seed": seed,
                                      "reference_cells": len(fit_indices), "reference_hvgs": len(hvg)}
    data._needs_overlay = True
    report(100, "All-cell processing and reference projection saved")
    warnings = ["Exploratory reference projection, not all-cell Leiden/UMAP. Agreement is not calibrated annotation accuracy; rare or novel populations may be missed."]
    if not mt.any():
        warnings.append(t("No mitochondrial genes matched. MT% is unavailable and was not used for filtering."))
    return StepResult.ok(adata=data, metrics=metrics,
                         artifacts={"summary": str(summary), "cell_analysis": str(output / "cell_analysis.csv.gz"),
                                    "reference_model": str(output / "reference_model.npz"), "gene_counts": str(output / "gene_counts.csv")},
                         messages=[method["scope"]], warnings=warnings)
