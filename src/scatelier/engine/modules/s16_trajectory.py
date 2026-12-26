"""Subset-scoped Scanpy trajectories with explicit roots and auditable graph inputs."""

from __future__ import annotations

import copy
import re
from importlib.metadata import version
from pathlib import Path
from uuid import uuid4

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.export_archive import sha256, write_json
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.scanpy_inputs import compute_neighbors


def _log_expression(adata, mask):
    """Copy one unscaled work matrix, never raw plus every expression layer."""
    selected = adata[mask, :]
    source = next((key for key in ("lognorm", "counts") if key in selected.layers), "X")
    matrix = selected.X if source == "X" else selected.layers[source]
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix).ravel()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(t("Trends require nonnegative log-normalized expression or counts, not scaled residuals."))
    integer_like = np.allclose(values, np.rint(values), rtol=0, atol=1e-6)
    counts = source == "counts" or (source == "X" and integer_like)
    if source == "counts" and not integer_like:
        raise ValueError("The counts layer contains noninteger values.")
    work = anndata.AnnData(X=matrix.astype(np.float32, copy=True), obs=selected.obs.copy(), var=selected.var.copy())
    if (np.asarray(work.X.sum(axis=1)).ravel() <= 0).any():
        raise ValueError("Some selected cells have no expression; review QC first.")
    if counts:
        sc.pp.normalize_total(work, target_sum=10000)
        sc.pp.log1p(work)
    return work, {"source": source, "normalized_from_counts": bool(counts)}


def _top_variable_genes(adata, n):
    matrix = adata.X
    if sparse.issparse(matrix):
        mean = np.asarray(matrix.mean(axis=0)).ravel()
        variance = np.asarray(matrix.power(2).mean(axis=0)).ravel() - mean**2
    else:
        variance = np.asarray(matrix).var(axis=0)
    order = np.lexsort((adata.var_names.astype(str), -variance))
    return [int(index) for index in order if np.isfinite(variance[index]) and variance[index] > 0][:n]


@register
class S18Trajectory(BaseModule):
    module_id = "s16_trajectory"
    name = "Trajectory Inference"
    description = "Explicit-root DPT or undirected PAGA on a rebuilt selected-cell graph"
    category = "trajectory"
    dependencies = ["s10_annotation"]

    def required_steps(self, adata=None):
        if adata is not None and (any(key in adata.obs for key in ("cell_type", "lineage_final", "annotation", "scatelier_cell_type", "leiden"))
                or any(values.dtype.kind in "OUS" and values.notna().any() for _, values in adata.obs.items())):
            return []
        return self.dependencies

    def parameters(self):
        return {
            "method": ParamDefinition("method", "Trajectory Method", "choice", "DPT", choices=["DPT", "PAGA"]),
            "annotation_col": ParamDefinition("annotation_col", "Cell Type Column", "str", "cell_type"),
            "cell_type_subset": ParamDefinition("cell_type_subset", "Population", "str", ""),
            "root_celltype": ParamDefinition("root_celltype", "Root Group", "str", ""),
            "paga_groups": ParamDefinition("paga_groups", "PAGA Group Column", "str", ""),
            "representation": ParamDefinition("representation", "Trajectory Representation", "str", "auto", advanced=True),
            "root_cell_id": ParamDefinition("root_cell_id", "Root Cell ID", "str", "", advanced=True),
            "root_group_col": ParamDefinition("root_group_col", "Root Group Column", "str", "", advanced=True),
            "n_neighbors": ParamDefinition("n_neighbors", "Number of Neighbors", "int", 15, 2, 100, advanced=True),
            "n_pcs": ParamDefinition("n_pcs", "Number of PCs", "int", 30, 2, 100, advanced=True),
            "n_genes_trend": ParamDefinition("n_genes_trend", "Top Genes for Trend", "int", 12, 0, 100, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483646, advanced=True),
        }

    def run(self, adata, params=None, output_dir="", progress=None):
        if adata is None or getattr(adata, "isbacked", False):
            return StepResult.fail([t("Trajectory analysis requires an in-memory dataset. Load a reviewed lineage in memory first.")])
        options = {key: (params or {}).get(key, definition.default) for key, definition in self.parameters().items()}
        try:
            for key, definition in self.parameters().items():
                error = definition.validate(options[key])
                if error:
                    raise ValueError(error)
            if not adata.obs_names.is_unique or not adata.var_names.is_unique:
                raise ValueError("Trajectory analysis requires unique cell and feature IDs.")
            column = options["annotation_col"]
            if column not in adata.obs:
                raise ValueError(t("Select an existing cell-type column; the requested population was not replaced by all cells."))
            labels = adata.obs[column].astype("string").fillna("")
            requested = options["cell_type_subset"]
            subset = [requested] if isinstance(requested, str) and requested in set(labels) else self._parse_label_list(requested)
            if set(subset) - set(labels):
                raise ValueError("Population not found: " + ", ".join(sorted(set(subset) - set(labels))))
            mask = labels.isin(subset).to_numpy() if subset else np.ones(adata.n_obs, dtype=bool)
            if mask.sum() < 10:
                raise ValueError(t("Trajectory analysis needs at least 10 selected cells."))
            method = options["method"]
            group_column = (options["paga_groups"] or column) if method == "PAGA" else column
            if group_column not in adata.obs:
                raise ValueError("Grouping column not found: " + str(group_column))
            groups = adata.obs.loc[mask, group_column].astype("string").fillna("")
            if groups.eq("").any():
                raise ValueError(t("Selected cells have missing group labels. Review annotation or narrow the population."))
            if method == "PAGA" and groups.nunique() < 2:
                raise ValueError(t("PAGA needs at least two groups. Choose another grouping column or population."))
            selected_labels = labels[mask]
            root_group, root_id = str(options["root_celltype"] or ""), str(options["root_cell_id"] or "")
            root_column = options["root_group_col"] or column
            root_labels = selected_labels
            if method == "DPT":
                if root_column not in adata.obs:
                    raise ValueError("Root grouping column not found: " + str(root_column))
                root_labels = adata.obs.loc[mask, root_column].astype("string").fillna("")
                if not root_group and not root_id:
                    raise ValueError(t("Select a biologically justified root group before running DPT; no root was guessed."))
                if root_group and root_group not in set(root_labels):
                    raise ValueError(t("The root group is not in the selected population."))
                if root_id and (root_id not in selected_labels.index or (root_group and root_labels.loc[root_id] != root_group)):
                    raise ValueError(t("The root cell is not in the selected root group and population."))
            if progress:
                progress.step_start(100, "Building selected-cell trajectory graph...")
            work, preparation = self._graph(adata, mask, groups, options)
            graph = work.obsp["connectivities"]
            if not sparse.issparse(graph) or not np.isfinite(graph.data).all() or (graph.data < 0).any() or graph.nnz == 0:
                raise ValueError("The trajectory graph has no valid nonnegative connectivity.")
            count, components = connected_components(graph, directed=False)
            warnings = [t("Trajectory is exploratory: pseudotime is not elapsed time, lineage proof or a causal direction.")]
            if adata.uns.get("scatelier_batch", {}).get("batch_method") == "BBKNN":
                warnings.append(t("The trajectory graph was rebuilt from the selected representation; it does not preserve BBKNN batch-balanced edges."))
            directory = Path(output_dir).resolve() / "16-trajectory" / ("run-" + uuid4().hex[:12])
            directory.mkdir(parents=True)
            pd.DataFrame(work.obsm["X_trajectory_rep"], index=work.obs_names).to_csv(directory / "representation.csv.gz", index_label="cell_id")
            sparse.save_npz(directory / "graph_connectivities.npz", graph)
            sparse.save_npz(directory / "graph_distances.npz", work.obsp["distances"])
            assignments = pd.DataFrame({"cell_id": work.obs_names, "annotation": selected_labels.to_numpy(), "group": groups.to_numpy(), "component": components})
            work.obs["trajectory_group"].value_counts(sort=False).rename_axis("group").to_csv(directory / "group_counts.csv", header=["n_cells"])
            figures, details, coordinates = [], {}, None
            pseudotime = np.full(work.n_obs, np.nan)
            if method == "DPT":
                candidates = np.flatnonzero(root_labels.to_numpy() == root_group) if root_group else np.arange(work.n_obs)
                if root_id:
                    root_index = int(work.obs_names.get_loc(root_id))
                else:
                    values = work.obsm["X_trajectory_rep"][candidates]
                    distances = ((values - values.mean(axis=0))**2).sum(axis=1)
                    root_index = int(candidates[np.lexsort((work.obs_names[candidates].astype(str), distances))[0]])
                reachable = components == components[root_index]
                if reachable.sum() < 10:
                    raise ValueError(t("The root component has fewer than 10 cells. Review the population, root and graph settings."))
                connected = work[reachable].copy()
                connected.uns["iroot"] = int(connected.obs_names.get_loc(work.obs_names[root_index]))
                n_components = min(15, connected.n_obs - 1)
                sc.tl.diffmap(connected, n_comps=n_components, random_state=int(options["random_seed"]))
                sc.tl.dpt(connected, n_dcs=min(10, n_components), n_branchings=0)
                values = connected.obs["dpt_pseudotime"].to_numpy(dtype=float)
                if not np.isfinite(values).all() or np.ptp(values) <= 0 or (values < 0).any() or (values > 1 + 1e-6).any():
                    raise ValueError("DPT returned invalid or constant pseudotime in the root component.")
                pseudotime[reachable] = values
                coordinates = np.full((work.n_obs, connected.obsm["X_diffmap"].shape[1]), np.nan)
                coordinates[reachable] = connected.obsm["X_diffmap"]
                assignments["reachable"], assignments["dpt_pseudotime"] = reachable, pseudotime
                assignments["root_group"] = root_labels.to_numpy()
                assignments["is_root"] = np.arange(work.n_obs) == root_index
                assignments.to_csv(directory / "pseudotime.csv", index=False)
                pd.DataFrame(coordinates, index=work.obs_names).to_csv(directory / "diffusion_coordinates.csv", index_label="cell_id")
                details = {"root_cell_id": str(work.obs_names[root_index]), "root_group": root_group, "root_group_column": root_column,
                    "root_group_basis": cluster_basis(adata[mask], root_column),
                    "root_policy": "Explicit cell ID or nearest root-group centroid cell; cell-ID tie break",
                    "n_reachable": int(reachable.sum()), "n_unreachable": int((~reachable).sum()),
                    "diffmap_components": n_components, "dpt_n_dcs": min(10, n_components),
                    "diffmap_eigenvalues": connected.uns["diffmap_evals"].tolist()}
                if not reachable.all():
                    warnings.append(t("{count} cells are disconnected from the root and have no pseudotime; they were not assigned an artificial order.").format(count=int((~reachable).sum())))
                fig, ax = plt.subplots(figsize=(7, 5))
                scatter = ax.scatter(coordinates[reachable, 1], coordinates[reachable, 2], c=values, s=12, cmap="viridis", vmin=0, vmax=1)
                ax.scatter(coordinates[root_index, 1], coordinates[root_index, 2], marker="*", s=140, c="red", edgecolors="black", label="Selected root")
                ax.set(xlabel="Diffusion component 1", ylabel="Diffusion component 2", title="DPT: root-connected cells only")
                ax.legend(fontsize=8)
                fig.colorbar(scatter, ax=ax, label="Pseudotime (not elapsed time)")
                self._save_figure(fig, directory / "Diffusion_Pseudotime.pdf", figures)
                if int(options["n_genes_trend"]):
                    try:
                        expression, scale = _log_expression(adata, mask)
                        trend_files = self._trends(expression, pseudotime, int(options["n_genes_trend"]), directory, figures)
                        details["trends"] = {**scale, "files": trend_files, "scope": "Exploratory variable genes, not significance tests"}
                    except ValueError as exc:
                        warnings.append(t("Gene trends were not computed: {reason}").format(reason=str(exc)))
            else:
                sc.tl.paga(work, groups="trajectory_group")
                categories = work.obs["trajectory_group"].cat.categories.astype(str).tolist()
                adjacency = work.uns["paga"]["connectivities"]
                pd.DataFrame(adjacency.toarray(), index=categories, columns=categories).to_csv(directory / "paga_connectivities.csv", index_label="group")
                sc.pl.paga(work, color="trajectory_group", title="PAGA: undirected group connectivity", random_state=int(options["random_seed"]), show=False)
                self._save_figure(plt.gcf(), directory / "PAGA.pdf", figures, layout=False)
                details = {"groups": categories, "n_groups": len(categories), "edge_scope": "Undirected confidence, not p-values or causal transitions"}
                warnings.append(t("PAGA summarizes undirected connectivity; it does not compute pseudotime or establish a differentiation direction."))
            assignments.to_csv(directory / "cell_assignments.csv", index=False)
            files = sorted(path for path in directory.iterdir() if path.is_file())
            provenance = {"method": method, "parameters": options, "effective_graph": preparation,
                "annotation_col": column, "group_column": group_column, "population": subset,
                "selection_basis": cluster_basis(adata[mask], column), "n_cells": work.n_obs,
                "n_components": count, "scanpy_version": version("scanpy"), **details, "warnings": warnings,
                "files": [{"name": path.name, "sha256": sha256(path)} for path in files]}
            write_json(directory / "trajectory_run.json", provenance)
            # Commit only owned metadata; preserve all global expression, graphs and embeddings.
            result = anndata.AnnData(X=adata.X, obs=adata.obs.copy(), var=adata.var.copy(), layers=dict(adata.layers),
                raw=adata.raw, obsm=dict(adata.obsm), varm=dict(adata.varm), obsp=dict(adata.obsp), varp=dict(adata.varp), uns=copy.deepcopy(adata.uns))
            result.obs.drop(columns="dpt_pseudotime", inplace=True, errors="ignore")
            result.obsm.pop("X_trajectory_diffmap", None)
            result.uns.pop("trajectory_paga", None)
            if method == "DPT":
                result.obs["dpt_pseudotime"] = np.nan
                result.obs.loc[work.obs_names, "dpt_pseudotime"] = pseudotime
                aligned = np.full((adata.n_obs, coordinates.shape[1]), np.nan)
                aligned[mask] = coordinates
                result.obsm["X_trajectory_diffmap"] = aligned
            else:
                result.uns["trajectory_paga"] = {"groups": np.asarray(categories), "connectivities": adjacency.copy()}
            result.uns["trajectory"] = {"method": method, "run_id": directory.name, "annotation_col": column,
                "cell_type_subset": subset, "root_celltype": root_group if method == "DPT" else "",
                "n_cells": int(work.n_obs), "provenance_json": str(directory / "trajectory_run.json"),
                "selection_basis": provenance["selection_basis"], "root_cell_id": details.get("root_cell_id", "")}
            if progress:
                progress.step_complete("Trajectory evidence saved")
            metrics = {"n_cells": work.n_obs, "n_components": count}
            metrics.update({"n_reachable": details["n_reachable"], "n_unreachable": details["n_unreachable"]}
                           if method == "DPT" else {"n_groups": details["n_groups"]})
            return StepResult.ok(adata=result, warnings=warnings,
                messages=[t("Trajectory {method}: {count} selected cells.").format(method=method, count=work.n_obs)],
                artifacts={"figures": figures, "tables": [str(path) for path in directory.iterdir() if path.suffix != ".pdf"], "provenance_json": str(directory / "trajectory_run.json")},
                metrics=metrics)
        except Exception as exc:
            return StepResult.fail([str(exc)])

    def _graph(self, adata, mask, groups, options):
        requested = str(options["representation"] or "auto")
        key = next((name for name in ("X_harmony", "X_pca_batch", "X_pca") if name in adata.obsm), "") if requested == "auto" else requested
        preparation = {"representation": key, "rebuilt_selected_graph": True, "random_seed": int(options["random_seed"])}
        if key:
            if key not in adata.obsm:
                raise ValueError("Representation not found: " + key)
            if key not in {"X_harmony", "X_pca", "X_pca_batch"}:
                raise ValueError("Choose PCA/Harmony or auto; visual UMAP/tSNE coordinates are not a trajectory representation.")
            rep = np.asarray(adata.obsm[key][mask], dtype=float)[:, :int(options["n_pcs"])]
        else:
            expression, scale = _log_expression(adata, mask)
            sc.pp.highly_variable_genes(expression, flavor="seurat", n_top_genes=min(2000, expression.n_vars))
            hvg = expression.var.highly_variable.to_numpy()
            if hvg.sum() < 3:
                raise ValueError("Fewer than three variable features are available for trajectory PCA.")
            pca = anndata.AnnData(X=expression.X[:, hvg].copy())
            sc.pp.scale(pca, max_value=10)
            sc.tl.pca(pca, n_comps=min(int(options["n_pcs"]), pca.n_vars - 1, pca.n_obs - 1), svd_solver="arpack", random_state=int(options["random_seed"]))
            rep = pca.obsm["X_pca"]
            preparation.update(representation="subset_PCA", expression=scale, n_hvg=int(hvg.sum()))
        if rep.ndim != 2 or rep.shape[1] < 2 or not np.isfinite(rep).all() or np.sum(np.var(rep, axis=0)) <= 0:
            raise ValueError("The selected representation has no usable finite variation.")
        work = anndata.AnnData(X=rep, obs=pd.DataFrame({"trajectory_group": pd.Categorical(groups.to_numpy())}, index=adata.obs_names[mask]))
        work.obsm["X_trajectory_rep"] = rep.copy()
        neighbors = min(int(options["n_neighbors"]), work.n_obs - 1)
        compute_neighbors(work, use_rep="X_trajectory_rep", n_neighbors=neighbors, random_state=int(options["random_seed"]))
        preparation.update(n_pcs=rep.shape[1], n_neighbors=neighbors, metric="euclidean", method="umap")
        return work, preparation

    def _trends(self, expression, pseudotime, number, directory, figures):
        mask = np.isfinite(pseudotime)
        expression = expression[mask].copy()
        time = pseudotime[mask]
        indices = _top_variable_genes(expression, number)
        if not indices:
            raise ValueError("No variable normalized genes remain for trend visualization.")
        matrix = expression.X[:, indices]
        matrix = matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)
        labels = expression.var_names[indices].astype(str)
        symbol_column = next((key for key in ("gene_symbol", "gene_symbols", "gene_names", "symbol") if key in expression.var), None)
        symbols = expression.var.iloc[indices][symbol_column].astype("string").fillna("").tolist() if symbol_column else [""] * len(indices)
        pd.DataFrame(matrix, columns=labels, index=expression.obs_names).assign(pseudotime=time).to_csv(directory / "trend_expression.csv.gz", index_label="cell_id")
        pd.DataFrame({"feature_id": labels, "gene_symbol": symbols, "rank": np.arange(len(indices)) + 1}).to_csv(directory / "trend_genes.csv", index=False)
        order = np.lexsort((expression.obs_names.astype(str), time))
        for offset in range(0, len(indices), 12):
            shown = min(12, len(indices) - offset)
            figure, axes = plt.subplots((shown + 2) // 3, 3, squeeze=False, figsize=(12, 2.5 * ((shown + 2) // 3)))
            for position, axis in enumerate(axes.ravel()):
                if position >= shown:
                    axis.set_visible(False)
                    continue
                index = offset + position
                values = matrix[order, index]
                smooth = pd.Series(values).rolling(max(5, len(order) // 30), center=True, min_periods=1).mean()
                axis.scatter(time[order], values, s=2, alpha=.2, rasterized=True)
                axis.plot(time[order], smooth, color="red", linewidth=1)
                axis.set(title=symbols[index] or labels[index], xlabel="Pseudotime", ylabel="Unscaled expression")
            figure.suptitle("Exploratory variable-gene trends (not significance tests)")
            self._save_figure(figure, directory / f"Gene_Trends_{offset // 12 + 1:02d}.pdf", figures)
        return ["trend_expression.csv.gz", "trend_genes.csv"]

    @staticmethod
    def _save_figure(figure, path, figures, layout=True):
        try:
            if layout:
                figure.tight_layout()
            figure.savefig(path, bbox_inches="tight")
        finally:
            plt.close(figure)
        figures.append(str(path))

    @staticmethod
    def _parse_label_list(value):
        if value is None:
            return []
        values = value if isinstance(value, (list, tuple, set)) else re.split(r"[,;\n]+", str(value))
        return list(dict.fromkeys(str(part).strip() for part in values if str(part).strip()))
