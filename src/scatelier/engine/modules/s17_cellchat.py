"""Exploratory LR tests and optional LIANA/CellChat, with distinct backend evidence."""

from importlib.metadata import version
from pathlib import Path
from uuid import uuid4

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.export_archive import sha256, write_json
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.shared.communication import (
    prepare_communication, permutation_prepared, liana_prepared,
    run_lr_permutation_test, run_liana_consensus,
)
from scatelier.engine.shared.i18n import t
from scatelier.engine.shared.lr_resources import CANONICAL_LR_PAIRS

__all__ = ["S31CellChat", "CANONICAL_LR_PAIRS", "run_lr_permutation_test", "run_liana_consensus"]


@register
class S31CellChat(BaseModule):
    module_id = "s17_cellchat"
    name = "Cell Communication"
    description = "Auditable illustrative LR permutation and optional LIANA/CellChat inference"
    category = "communication"
    dependencies = ["s10_annotation"]

    def required_steps(self, adata=None):
        if adata is not None and any(values.dtype.kind in "OUS" for _, values in adata.obs.items()):
            return []
        return self.dependencies

    def parameters(self):
        return {
            "celltype_col": ParamDefinition("celltype_col", "Cell Type Column", "str", "cell_type"),
            "focus_celltype": ParamDefinition("focus_celltype", "Focus Cell Type", "str", ""),
            "fdr_threshold": ParamDefinition("fdr_threshold", "Illustrative LR FDR", "float", .05, 0, 1),
            "use_cellchat_r": ParamDefinition("use_cellchat_r", "Use CellChat R", "bool", False, advanced=True),
            "run_liana": ParamDefinition("run_liana", "LIANA Consensus", "bool", True, advanced=True),
            "n_permutations": ParamDefinition("n_permutations", "Permutations", "int", 200, 50, 2000, advanced=True),
            "min_cells_per_group": ParamDefinition("min_cells_per_group", "Min Cells per Group", "int", 10, 3, 100, advanced=True),
            "max_cells_per_group": ParamDefinition("max_cells_per_group", "Max Cells per Group", "int", 500, 100, 5000, advanced=True),
            "top_n_pairs": ParamDefinition("top_n_pairs", "Top N LR Pairs to Show", "int", 30, 10, 100, advanced=True),
            "expression_proportion": ParamDefinition("expression_proportion", "Minimum Expression Proportion", "float", .1, 0, 1, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 123, 0, 2147483646, advanced=True),
            "block_col": ParamDefinition("block_col", "Permutation Block Column", "str", "", advanced=True),
        }

    def run(self, adata, params=None, output_dir="", progress=None):
        options = {key: (params or {}).get(key, definition.default) for key, definition in self.parameters().items()}
        try:
            for key, definition in self.parameters().items():
                error = definition.validate(options[key])
                if error:
                    raise ValueError(error)
            if not np.isfinite(options["fdr_threshold"]) or not np.isfinite(options["expression_proportion"]):
                raise ValueError("FDR and expression proportion must be finite.")
            if progress:
                progress.step_start(100, "Preparing communication inputs...")
            data, cells, features, preparation = prepare_communication(adata, options["celltype_col"],
                int(options["min_cells_per_group"]), int(options["max_cells_per_group"]),
                int(options["random_seed"]), options["block_col"])
            focus = str(options["focus_celltype"] or "")
            if focus and focus not in preparation["groups"]:
                raise ValueError(t("Choose an exact retained cell type for focus; substring or pattern matching was not used."))
            directory = Path(output_dir).resolve() / "17-cell-communication" / ("run-" + uuid4().hex[:12])
            directory.mkdir(parents=True)
            cells.to_csv(directory / "cell_selection.csv", index_label="cell_id")
            features.to_csv(directory / "feature_mapping.csv", index=False)
            pd.DataFrame(list(preparation["group_codes"].items()), columns=["cell_type", "encoded_group"]).to_csv(directory / "group_codes.csv", index=False)
            cells.groupby(["cell_type", "block", "reason"], observed=True, dropna=False).size().rename("n_cells").to_csv(directory / "group_coverage.csv")
            pd.DataFrame(CANONICAL_LR_PAIRS, columns=["ligand", "receptor"]).to_csv(directory / "illustrative_resource.csv", index=False)
            coverage = pd.DataFrame([{"ligand": lig, "receptor": rec, "matched": lig in data.var_names and rec in data.var_names}
                                     for lig, rec in CANONICAL_LR_PAIRS])
            coverage.to_csv(directory / "illustrative_coverage.csv", index=False)
            warnings = [t("Communication results are hypotheses, not measured signaling, causal effects or independent biological replication."),
                t("Python LR uses illustrative single-gene pairs, not complete receptor complexes or a full pathway database. Significance uses global BH FDR.")]
            if (cells.reason != "selected").any():
                warnings.append(t("{count} cells were excluded or not sampled; see cell_selection.csv.").format(count=int((cells.reason != "selected").sum())))
            if preparation["n_excluded_features"]:
                warnings.append(t("{count} ambiguous or missing feature symbols were excluded, never averaged.").format(count=preparation["n_excluded_features"]))
            if options["block_col"]:
                warnings.append(t("Only the Python null shuffles labels within blocks. This is not donor-level inference; LIANA and CellChat use pooled sampled cells."))
            else:
                warnings.append(t("The permutation null pools sampled cells. Review donor/batch confounding; cells are not independent biological replicates."))
            figures, outcomes, python_result = [], [], None
            def plot_rows(frame, stem, builder, backend):
                try:
                    self._pages(frame, directory, stem, figures, builder)
                except Exception as exc:
                    warnings.append(t("{backend} results were saved, but the preview failed: {reason}").format(backend=t(backend), reason=str(exc)))
            seed, permutations = int(options["random_seed"]), int(options["n_permutations"])
            try:
                python_result, _, expression, evidence = permutation_prepared(data, CANONICAL_LR_PAIRS,
                    permutations, seed, float(options["fdr_threshold"]), float(options["expression_proportion"]), bool(options["block_col"]))
                python_result.to_csv(directory / "lr_permutation_results.csv", index=False)
                expression.to_csv(directory / "python_lr_expression.csv.gz", index_label="cell_id")
                if focus:
                    python_result.loc[python_result.source.eq(focus) | python_result.target.eq(focus)].to_csv(directory / "lr_focus.csv", index=False)
                outcomes.append({"backend": "Python LR permutation", "status": "success", "rows": len(python_result),
                    "passing_fdr": int(python_result.significant.sum()), "options": evidence})
                shown = python_result.loc[python_result.coexpression_score.gt(0)].head(int(options["top_n_pairs"]))
                plot_rows(shown, "LR_Dotplot", self._build_lr_dotplot, "Python LR")
            except Exception as exc:
                outcomes.append({"backend": "Python LR permutation", "status": "failed", "error": str(exc)})
            if progress:
                progress.step_progress(45, "Illustrative LR test finished; checking optional backends...")
            if options["run_liana"]:
                try:
                    if progress:
                        progress.step_progress(60, "Running LIANA consensus...")
                    import liana as li
                    resource = li.rs.select_resource("consensus")
                    resource.to_csv(directory / "liana_resource.csv", index=False)
                    result, settings = liana_prepared(data, resource, int(options["min_cells_per_group"]), permutations, seed, float(options["expression_proportion"]))
                    result.to_csv(directory / "LIANA-Consensus_LR_Results.csv", index=False)
                    if focus and not result.empty:
                        result.loc[result.source.eq(focus) | result.target.eq(focus)].to_csv(directory / "LIANA-focus.csv", index=False)
                    outcomes.append({"backend": "LIANA consensus", "status": "success", "rows": len(result),
                        "version": version("liana"), "options": settings,
                        "scope": "Consensus ranks are not adjusted p-values, independent replication or donor-level inference"})
                    shown = result.sort_values("magnitude_rank").head(int(options["top_n_pairs"])) if not result.empty else result
                    plot_rows(shown, "LIANA-Consensus_Dotplot", self._build_liana_plot, "LIANA")
                except Exception as exc:
                    outcomes.append({"backend": "LIANA consensus", "status": "failed", "error": str(exc)})
            if options["use_cellchat_r"]:
                try:
                    if progress:
                        progress.step_progress(80, "Running CellChat R...")
                    details = self._run_r(data, directory, options)
                    result = pd.read_csv(directory / "cellchat_comm_prob.csv")
                    shown = result.sort_values("prob", ascending=False).head(int(options["top_n_pairs"]))
                    outcomes.append({"backend": "CellChat R", "status": "success", **details})
                    plot_rows(shown, "CellChat_Dotplot", self._build_cellchat_plot, "CellChat R")
                except Exception as exc:
                    outcomes.append({"backend": "CellChat R", "status": "failed", "error": str(exc)})
            successful = [item for item in outcomes if item["status"] == "success"]
            for item in outcomes:
                if item["status"] == "failed":
                    warnings.append(t("{backend} did not complete: {reason}").format(backend=t(item["backend"]), reason=item["error"][:600]))
            files = sorted(path for path in directory.iterdir() if path.is_file())
            report = directory / "communication_run.json"
            write_json(report, {"parameters": options, "preparation": preparation, "backends": outcomes,
                "illustrative_resource": {"origin": "project_curated_exploratory", "pairs": CANONICAL_LR_PAIRS,
                    "scope": "Illustrative pair examples, not a validated or complex-aware signaling database. No per-pair literature derivation is asserted."},
                "warnings": warnings, "files": [{"name": path.name, "sha256": sha256(path)} for path in files]})
            if not successful:
                return StepResult(success=False, status="failed", data_changed=False,
                    errors=[t("No communication backend completed. This is not evidence of absent communication.")],
                    warnings=warnings, artifacts={"failure_report_json": str(report)})
            if progress:
                progress.step_complete("Communication evidence saved")
            names = {item["backend"] for item in successful}
            python_done = "Python LR permutation" in names
            n_sig = int(python_result.significant.sum()) if python_done else 0
            messages = [t("Completed communication backends: {names}.").format(names=" + ".join(t(item["backend"]) for item in successful))]
            if python_done:
                messages.append(t("Illustrative Python LR: {count} tests pass the selected BH FDR.").format(count=n_sig))
            return StepResult.ok(adata=adata, data_changed=False, warnings=warnings,
                messages=messages,
                artifacts={"cellchat_done": "CellChat R" in names, "liana_done": "LIANA consensus" in names,
                    "n_sig_lr_pairs": n_sig, "figures": figures, "tables": [str(path) for path in directory.iterdir() if path.suffix != ".pdf"],
                    "provenance_json": str(report)},
                metrics={"sampled_cells": data.n_obs, "n_groups": len(preparation["groups"]),
                    "python_hypotheses": len(python_result) if python_done else 0,
                    "passing_python_fdr": n_sig, "failed_backends": len(outcomes) - len(successful)})
        except Exception as exc:
            return StepResult.fail([str(exc)])

    def _run_r(self, data, directory, options):
        from scatelier.engine.rbridge.manager import RManager
        manager = RManager()
        if not manager.available:
            raise RuntimeError("R is not available; CellChat was not substituted by another backend.")
        if data.n_obs * data.n_vars > 100_000_000:
            raise ValueError("CellChat CSV export would exceed 100 million values; choose a smaller reviewed input.")
        expr, meta = directory / "expr_for_cellchat.csv", directory / "meta_for_cellchat.csv"
        try:
            matrix = data.X.toarray() if sparse.issparse(data.X) else np.asarray(data.X)
            pd.DataFrame(matrix.T, index=data.var_names, columns=data.obs_names).to_csv(expr)
            pd.DataFrame({"celltype": data.obs.encoded_group.astype(str)}, index=data.obs_names).to_csv(meta)
            input_hashes = {path.name: sha256(path) for path in (expr, meta)}
            result = manager.run("cellchat_v2", [str(expr), str(meta), str(directory), str(options["random_seed"]),
                str(options["min_cells_per_group"]), str(options["n_permutations"])])
            (directory / "cellchat_stdout.txt").write_text(str(getattr(result, "stdout", "")), encoding="utf-8")
            (directory / "cellchat_stderr.txt").write_text(str(getattr(result, "stderr", "")), encoding="utf-8")
            primary = directory / "cellchat_comm_prob.csv"
            table = pd.read_csv(primary)
            if not {"source", "target", "ligand", "receptor", "prob", "pval"}.issubset(table):
                raise ValueError("CellChat did not produce a valid communication table.")
            for key in ("prob", "pval"):
                if not pd.to_numeric(table[key], errors="coerce").between(0, 1).all():
                    raise ValueError("CellChat returned invalid probabilities or p-values.")
            names = dict(zip(data.obs.encoded_group.astype(str), data.obs.cell_type))
            for path in (primary, directory / "cellchat_pathway.csv", directory / "cellchat_centrality.csv"):
                if not path.exists():
                    continue
                frame = pd.read_csv(path)
                for key in ("source", "target", "group"):
                    if key in frame:
                        frame[key] = frame[key].astype(str).map(names)
                        if frame[key].isna().any():
                            raise ValueError("CellChat returned unknown group identifiers.")
                frame.to_csv(path, index=False)
            metadata = pd.read_csv(directory / "cellchat_backend_info.csv").to_dict(orient="records")
            if len(metadata) != 1 or any(int(metadata[0].get(key, -1)) != int(options[parameter])
                for key, parameter in (("random_seed", "random_seed"), ("min_cells", "min_cells_per_group"), ("nboot", "n_permutations"))):
                raise ValueError("CellChat did not report the requested seed, minimum cells and bootstrap count.")
            if options["focus_celltype"]:
                table = pd.read_csv(primary)
                table.loc[table.source.eq(options["focus_celltype"]) | table.target.eq(options["focus_celltype"])].to_csv(directory / "cellchat_focus.csv", index=False)
            return {"rows": len(table), "metadata": metadata, "input_hashes": input_hashes,
                "scope": "CellChat's own probability/bootstrap procedure, not the illustrative Python BH family"}
        finally:
            expr.unlink(missing_ok=True)
            meta.unlink(missing_ok=True)

    def _pages(self, frame, directory, stem, figures, builder):
        for start in range(0, len(frame), 12):
            figure = builder(frame.iloc[start:start + 12])
            path = directory / (stem + ("" if start == 0 else f"_{start // 12 + 1:02d}") + ".pdf")
            try:
                figure.savefig(path, bbox_inches="tight")
            finally:
                plt.close(figure)
            figures.append(str(path))

    def _build_lr_dotplot(self, frame, title="Illustrative LR co-expression (red: BH FDR cutoff)", max_rows=None):
        frame = frame.head(max_rows) if max_rows else frame
        figure, axis = plt.subplots(figsize=(9, max(3, len(frame) * .4)))
        labels = frame.source + " -> " + frame.target + " / " + frame.lr_pair
        axis.scatter(frame.coexpression_score, np.arange(len(frame)), c=np.where(frame.significant, "#c62828", "#707070"), s=45)
        axis.set_yticks(np.arange(len(frame)), labels, fontsize=8)
        axis.invert_yaxis()
        axis.set(xlabel="Mean-expression product (not communication probability)", title=title)
        figure.tight_layout()
        return figure

    def _build_liana_plot(self, frame):
        figure, axis = plt.subplots(figsize=(10, max(3, len(frame) * .4)))
        labels = frame.source.astype(str) + " -> " + frame.target.astype(str) + " / " + frame.ligand_complex.astype(str) + "-" + frame.receptor_complex.astype(str)
        dots = axis.scatter(frame.magnitude_rank, np.arange(len(frame)), c=frame.specificity_rank, cmap="viridis_r", s=45, vmin=0, vmax=1)
        axis.set_yticks(np.arange(len(frame)), labels, fontsize=8)
        axis.invert_yaxis()
        axis.set(xlabel="Magnitude consensus rank (lower is better)", title="LIANA: candidate interactions, not independent validation")
        figure.colorbar(dots, ax=axis, label="Specificity consensus rank (not a p-value)")
        figure.tight_layout()
        return figure

    def _build_cellchat_plot(self, frame):
        figure, axis = plt.subplots(figsize=(10, max(3, len(frame) * .4)))
        labels = frame.source.astype(str) + " -> " + frame.target.astype(str) + " / " + frame.ligand.astype(str) + "-" + frame.receptor.astype(str)
        axis.scatter(frame.prob, np.arange(len(frame)), s=45, color="#167f88")
        axis.set_yticks(np.arange(len(frame)), labels, fontsize=8)
        axis.invert_yaxis()
        axis.set(xlabel="CellChat model score (not experimentally calibrated probability)", title="CellChat R: candidate interactions, not proven signaling")
        figure.tight_layout()
        return figure
