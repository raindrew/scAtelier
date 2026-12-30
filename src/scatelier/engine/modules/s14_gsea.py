"""Preranked GSEA bound to the current branch's explicit differential-expression results."""

from __future__ import annotations

import json
import csv
import shutil
from importlib.metadata import version
from pathlib import Path
from uuid import uuid4

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.export_archive import sha256, write_json
from scatelier.engine.shared.comparison_state import current_comparisons
from scatelier.engine.shared.enrichment import BUILTIN_GENE_SETS, match_gene_sets, prepare_ranking
from scatelier.engine.shared.gene_sets import read_gene_sets
from scatelier.engine.shared.i18n import t


@register
class S13GSEA(BaseModule):
    module_id = "s14_gsea"
    name = "GSEA Enrichment"
    description = "Preranked GSEA with exact input provenance, overlap evidence and NES/FDR plots"
    category = "deg"
    dependencies = ["s13_deg"]

    def parameters(self):
        return {
            "gmt_path": ParamDefinition("gmt_path", "GMT Gene Set File", "str", ""),
            "ranking_metric": ParamDefinition("ranking_metric", "Ranking Metric", "choice", "Z", choices=["Z", "log2FC", "FC"], advanced=True),
            "fdr_threshold": ParamDefinition("fdr_threshold", "FDR Threshold", "float", .25, 0, 1),
            "permutation_num": ParamDefinition("permutation_num", "Permutations", "int", 200, 50, 2000, advanced=True),
            "min_size": ParamDefinition("min_size", "Min Gene Set Size", "int", 5, 1, 100, advanced=True),
            "max_size": ParamDefinition("max_size", "Max Gene Set Size", "int", 500, 1, 5000, advanced=True),
            "topn_terms": ParamDefinition("topn_terms", "Top N Terms to Plot", "int", 10, 5, 50, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 123, 0, 2147483646, advanced=True),
        }

    def run(self, adata=None, params=None, output_dir="", progress=None):
        params = params or {}
        definitions = self.parameters()
        options = {key: params.get(key, definition.default) for key, definition in definitions.items()}
        try:
            for key, value in options.items():
                error = definitions[key].validate(value)
                if error:
                    raise ValueError(error)
            minimum, maximum = int(options["min_size"]), int(options["max_size"])
            alpha = float(options["fdr_threshold"])
            if not np.isfinite(alpha) or not 0 <= alpha <= 1 or maximum < minimum:
                raise ValueError("Check the FDR threshold and gene-set size bounds; minimum cannot exceed maximum.")
            inputs = current_comparisons(output_dir)
            path = Path(str(options["gmt_path"]).strip()).expanduser() if str(options["gmt_path"]).strip() else None
            collection_hash = sha256(path) if path else None
            collection = read_gene_sets(path, max_bytes=64 * 1024**2, max_sets=50000) if path else BUILTIN_GENE_SETS
            if path and sha256(path) != collection_hash:
                raise ValueError("The GMT changed while it was being read. Run again with an unchanged file.")
            import gseapy as gp
        except (ValueError, OSError, TypeError, json.JSONDecodeError) as exc:
            return StepResult.fail([str(exc)])
        except ImportError:
            return StepResult.fail(["GSEApy is not installed. Install the optional enrichment dependency before running."])
        directory = Path(output_dir).resolve() / "14-gsea" / ("run-" + uuid4().hex[:12])
        directory.mkdir(parents=True)
        collection_file = directory / "collection.gmt"
        if path:
            shutil.copyfile(path, collection_file)
            if sha256(collection_file) != collection_hash:
                return StepResult.fail(["The GMT changed while it was being copied. Run again with an unchanged file."])
        else:
            self._write_gmt(collection_file, collection)
        tables, figures, warnings = [str(collection_file)], [], list(inputs.warnings)
        if path is None:
            warnings.append(t("Built-in gene sets are illustrative signatures, not a complete pathway database. Use an appropriate GMT for research interpretation."))
        outcomes = []
        if progress:
            progress.step_start(100, "Running enrichment on registered comparisons...")
        for index, source in enumerate(inputs.files):
            folder = directory / f"comparison-{index + 1:03d}"
            folder.mkdir()
            try:
                frame = pd.read_csv(source, keep_default_na=False)
                rank, audit, settings = prepare_ranking(frame, collection, options["ranking_metric"])
                sets, coverage = match_gene_sets(rank, collection, minimum, maximum)
                rank.to_csv(folder / "ranked_genes.csv", index=False)
                audit.to_csv(folder / "ranking_audit.csv", index=False)
                coverage.to_csv(folder / "gene_set_coverage.csv", index=False)
                self._write_gmt(folder / "gene_sets_used.gmt", sets)
                if not sets:
                    raise ValueError(f"No gene sets satisfy the requested overlap size {minimum}-{maximum}. Check identifiers, species and the GMT; the limits were not lowered.")
                if settings["excluded_rows"]:
                    warnings.append(t("Comparison {number}: excluded {count} nonfinite, missing, untestable or duplicate-identifier rows; see ranking_audit.csv.").format(number=index + 1, count=settings["excluded_rows"]))
                if settings["tied_score_rows"]:
                    warnings.append(t("Comparison {number}: {count} genes have tied scores; identifier ordering is deterministic, not additional biological evidence.").format(number=index + 1, count=settings["tied_score_rows"]))
                prerank_options = {"min_size": minimum, "max_size": maximum,
                    "permutation_num": int(options["permutation_num"]), "seed": int(options["random_seed"]),
                    "weight": 1, "threads": 4, "method": "permutation", "ascending": None}
                pre = gp.prerank(rnk=rank, gene_sets=sets, outdir=None, verbose=False, no_plot=True, **prerank_options)
                raw = pre.res2d
                if raw is None or raw.empty:
                    raise ValueError("The enrichment backend returned no tested gene sets.")
                matrix = self._prepare_matrix(raw, alpha)
                plot_floor = 1 / (int(options["permutation_num"]) + 1)
                zero_terms = int(matrix.FDR.eq(0).sum())
                if zero_terms:
                    warnings.append(t("{count} passing terms have empirical FDR zero; zero is not an exact probability. Plot colors are capped for display only.").format(count=zero_terms))
                raw.to_csv(folder / "gsea_results.csv", index=False)
                matrix.to_csv(folder / "gsea_filtered.csv", index=False)
                provenance = {"source_table": str(source), "source_sha256": sha256(source),
                    "comparison_run_id": inputs.provenance.get("run_id"), "ranking": settings,
                    "rank_sha256": sha256(folder / "ranked_genes.csv"), "collection": str(path) if path else "scatelier-illustrative-signatures-v1",
                    "saved_collection_sha256": sha256(collection_file),
                    "matched_gene_sets_sha256": sha256(folder / "gene_sets_used.gmt"),
                    "collection_sha256": collection_hash, "collection_gene_sets": len(collection), "eligible_gene_sets": len(sets),
                    "gseapy_version": version("gseapy"), "prerank_options": prerank_options,
                    "fdr_threshold": alpha, "tested_terms": len(raw), "passing_terms": len(matrix),
                    "zero_fdr_passing_terms": zero_terms, "plot_color_floor": plot_floor,
                    "plot_color_scope": "Display-only cap at 1/(permutations+1), not an adjusted FDR estimate or confidence bound",
                    "inference_scope": "Gene-set permutation of a fixed DEG ranking; not independent donor-level pathway validation"}
                write_json(folder / "provenance.json", provenance)
                if not matrix.empty:
                    shown = matrix.iloc[np.argsort(-matrix.NES.abs().to_numpy(), kind="stable")].head(int(options["topn_terms"]))
                    figure = self._build_bubble(shown, source.stem, plot_floor)
                    try:
                        figure.savefig(folder / "enrichment.pdf", bbox_inches="tight")
                    finally:
                        plt.close(figure)
                    figures.append(str(folder / "enrichment.pdf"))
                tables.extend(str(folder / name) for name in ("ranked_genes.csv", "ranking_audit.csv", "gene_set_coverage.csv",
                    "gsea_results.csv", "gsea_filtered.csv", "provenance.json", "gene_sets_used.gmt"))
                outcomes.append({"source": source.name, "status": "success", "tested_terms": len(raw), "passing_terms": len(matrix)})
            except Exception as exc:
                outcomes.append({"source": source.name, "status": "failed", "error": str(exc)})
                warnings.append(f"{source.name}: {exc}")
            if progress:
                progress.step_progress(int((index + 1) / len(inputs.files) * 90), source.name)
        try:
            inputs.verify_unchanged()
            if path and sha256(path) != collection_hash:
                raise ValueError("The GMT collection changed during analysis. Run again with an unchanged input.")
        except (ValueError, OSError) as exc:
            return StepResult.fail([str(exc)], warnings=warnings)
        report = directory / "enrichment_run.json"
        write_json(report, {"parameters": options, "source_comparison": inputs.provenance, "outcomes": outcomes,
                           "warnings": warnings})
        successful = [outcome for outcome in outcomes if outcome["status"] == "success"]
        if not successful:
            return StepResult(success=False, status="failed", data_changed=False,
                errors=[t("No enrichment comparison completed. This is not evidence of absent pathway enrichment."), *[outcome["error"] for outcome in outcomes]],
                warnings=warnings, artifacts={"failure_report_json": str(report)})
        passing = sum(outcome["passing_terms"] for outcome in successful)
        if progress:
            progress.step_complete("Enrichment results saved")
        return StepResult.ok(adata=adata, data_changed=False, warnings=warnings,
            messages=[t("Enrichment computed for {count} comparison(s); {terms} terms pass the selected FDR.").format(count=len(successful), terms=passing)],
            artifacts={"n_comparisons": len(successful), "figures": figures, "tables": tables + [str(report)],
                       "comparison_run_id": inputs.provenance.get("run_id"),
                       "fdr_threshold": alpha,
                       "provenance_json": str(report)},
            metrics={"n_comparisons": len(successful), "tested_terms": sum(outcome["tested_terms"] for outcome in successful),
                     "passing_terms": passing, "failed_comparisons": len(outcomes) - len(successful)})

    def _default_gene_sets(self, ranked_genes, min_size):
        rank = pd.DataFrame({"gene": ranked_genes})
        return match_gene_sets(rank, BUILTIN_GENE_SETS, int(min_size), 5000)[0]

    def _write_gmt(self, path, sets):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerows([name, "scAtelier saved gene-set definition", *genes] for name, genes in sets.items())

    def _prepare_matrix(self, res2d, fdr_thr):
        df = res2d.copy()
        term = next((column for column in ("Term", "term", "Pathway") if column in df), None)
        nes = next((column for column in ("NES", "nes") if column in df), None)
        fdr = next((column for column in ("FDR q-val", "FDR", "fdr", "qval") if column in df), None)
        if not term or not nes or not fdr:
            raise ValueError("The enrichment backend did not return Term, NES and FDR columns.")
        nes_values = pd.to_numeric(df[nes], errors="coerce")
        text = df[fdr].astype("string").str.strip()
        percentages = text.str.endswith("%", na=False)
        fdr_values = pd.to_numeric(text.str.removesuffix("%"), errors="coerce")
        fdr_values.loc[percentages] /= 100
        valid = np.isfinite(nes_values) & fdr_values.between(0, 1) & df[term].notna()
        if not valid.any():
            raise ValueError("The enrichment backend returned no finite NES/FDR results.")
        keep = valid & fdr_values.le(fdr_thr)
        result = pd.DataFrame({"Term": df.loc[keep, term].astype(str), "NES": nes_values[keep], "FDR": fdr_values[keep]})
        result["FDR_is_zero"] = result.FDR.eq(0)
        result["-log10(FDR)"] = np.nan
        positive = result.FDR.gt(0)
        result.loc[positive, "-log10(FDR)"] = -np.log10(result.loc[positive, "FDR"].to_numpy(dtype=float))
        return result.sort_values("NES", ascending=False).reset_index(drop=True)

    def _build_bubble(self, matrix, title, plot_floor=1 / 201):
        figure, axis = plt.subplots(figsize=(9, max(3.5, len(matrix) * .4 + 1.8)))
        labels = matrix.Term.str.replace("_", " ", regex=False)
        color_limit = -np.log10(plot_floor)
        scatter = axis.scatter(matrix.NES, np.arange(len(matrix)), s=85,
            c=-np.log10(matrix.FDR.clip(lower=plot_floor)), cmap="viridis", vmin=0, vmax=color_limit,
            edgecolors="grey", linewidth=.5)
        figure.colorbar(scatter, ax=axis, ticks=np.linspace(0, color_limit, 5),
            label=f"-log10(FDR), display capped at {color_limit:.2f}")
        axis.set_yticks(np.arange(len(matrix)), labels, fontsize=8)
        axis.axvline(0, color="grey", linestyle="--", linewidth=.8)
        axis.set_xlabel("NES (positive: DEG Set1; negative: Set2)")
        axis.set_title("GSEA: " + title[:80])
        figure.tight_layout()
        return figure
