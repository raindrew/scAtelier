"""Independent single-target scTenifoldKnk network perturbations on raw counts."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import time
import uuid

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.shared.i18n import get_language, t
from scatelier.engine.shared.knockout import prepare_input, result_columns as _infer_cols, validate_result
from scatelier.engine.shared.utils import parse_gene_input

try:
    import scTenifold as stf
    HAS_STF = True
except ImportError:
    try:
        import scTenifoldpy as stf
        HAS_STF = True
    except ImportError:
        HAS_STF = False


def backend_options(n_genes, n_cells, seed=42):
    return {
        "qc_kws": {"min_lib_size": 0, "remove_outlier_cells": False, "min_percent": 0.,
            "max_mito_ratio": 1., "min_exp_avg": 0., "min_exp_sum": 0., "plot": False},
        "nc_kws": {"n_nets": 5, "n_samp_cells": min(500, n_cells), "n_comp": 3,
            "backend": "serial", "n_jobs": 1, "random_state": seed},
        "td_kws": {"K": min(5, n_genes - 1), "random_state": seed},
        "ma_kws": {"d": min(30, n_genes - 2)},
        "dr_kws": {"n_ko_genes": 1},
    }


def _safe_filename(value):
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("._") or "gene"
    if cleaned != value:
        cleaned += "_" + hashlib.sha256(str(value).encode()).hexdigest()[:10]
    return cleaned


def run_knk_batch(expr_df, ko_genes, out_dir, tag="KO", *, seed=42, audit=None, progress=None):
    """Fit WT once, resetting its tensor for each independent single-gene KO.

    The upstream manifold solver does not expose a seed. Save coordinates for
    exact score replay rather than promising numerically identical refits.
    """
    if not HAS_STF:
        raise RuntimeError("Install scTenifoldpy==0.2.0 to run virtual knockout.")
    folder = Path(out_dir)
    folder.mkdir(parents=True, exist_ok=True)
    audit = audit if audit is not None else {}
    audit.update(options=backend_options(*expr_df.shape, seed), targets=[], wild_type_fits=0,
        manifold_seed_controlled=False)
    results = {}
    model = stf.scTenifoldKnk(data=expr_df, ko_genes=[ko_genes[0]], **audit["options"])
    try:
        for step in ("qc", "nc", "td"):
            if progress:
                progress.step_progress(5 if step == "qc" else 15 if step == "nc" else 40, t("Building reference network"))
            model.run_step(step)
            if step == "qc":
                actual = model.QC_dict["WT"]
                audit["backend_cells"] = list(map(str, actual.columns))
                audit["backend_genes"] = list(map(str, actual.index))
                if set(actual.index) != set(expr_df.index) or set(actual.columns) != set(expr_df.columns):
                    raise ValueError("Backend QC changed the audited input panel; review counts before retrying.")
        audit["wild_type_fits"] = 1
        original = model.tensor_dict["WT"]
        values = original.to_numpy(copy=True)
        np.fill_diagonal(values, 0.)
        baseline = pd.DataFrame(values, index=original.index, columns=original.columns)
        if not np.isfinite(baseline.values).all() or not np.any(baseline.values):
            raise ValueError("The reference network has no finite nonzero edges.")
        baseline.to_csv(folder / "wild_type_tensor.csv.gz", compression="gzip")
    except Exception as exc:
        audit["targets"] = [{"gene": gene, "status": "failed", "error": str(exc), "stage": "wild_type"} for gene in ko_genes]
        return results
    for index, gene in enumerate(ko_genes):
        record = {"gene": gene, "status": "running", "stage": "knockout"}
        audit["targets"].append(record)
        try:
            if not np.any(baseline.loc[gene].to_numpy()):
                raise ValueError("Target has no outgoing edges in this fitted network; no knockout was simulated.")
            model.tensor_dict["WT"] = baseline.copy()
            model.run_step("ko", ko_genes=[gene])
            model.run_step("ma")
            model.run_step("dr")
            dr = model.d_regulation.copy()
            validate_result(dr, expr_df.index)
            dr["gKO"] = gene
            stem = _safe_filename(gene)
            dr.to_csv(folder / f"scTenifoldKnk_KO_{stem}.csv", index=False)
            model.manifold.to_csv(folder / f"manifold_{stem}.csv.gz", compression="gzip")
            results[gene] = dr
            record.update(status="success", stage="complete", tested_genes=len(dr))
        except Exception as exc:
            record.update(status="failed", error=str(exc))
        if progress:
            progress.step_progress(50 + int(45 * (index + 1) / len(ko_genes)), t("Virtual knockout") + ": " + gene)
    return results


def _sig_genes(dr, cols, padj_thr=.05, fc_thr=0., ko_gene=None):
    if not cols["padj"] or not cols["fc"]:
        raise ValueError("Backend results require adjusted P values and unsigned network FC.")
    mask = (dr[cols["padj"]] <= padj_thr) & (dr[cols["fc"]] >= fc_thr)
    mask &= dr[cols["gene"]].astype(str) != ko_gene
    return set(dr.loc[mask, cols["gene"]].astype(str))


def _localize_figure(figure):
    if get_language() == "zh":
        from matplotlib.font_manager import fontManager
        from matplotlib.text import Text
        names = {font.name for font in fontManager.ttflist}
        family = next((name for name in ("Arial Unicode MS", "PingFang SC", "Heiti SC", "Noto Sans CJK SC", "Microsoft YaHei", "SimHei") if name in names), None)
        if family:
            for label in figure.findobj(Text):
                label.set_fontfamily(family)


def build_volcano(dr, gene_col="gene", z_col="Z", fc_col=None, padj_col=None,
        p_col=None, padj_thr=.05, fc_thr=0., ko_gene=None, point_size=10, label_topn=6, display_genes=None):
    """Network-distance score versus FDR, never expression UP/DOWN."""
    if fc_col is None or padj_col is None:
        raise ValueError("Network FC and adjusted P values are required; raw P is not an FDR substitute.")
    df = dr[dr[gene_col].astype(str) != ko_gene].copy()
    cols = {"gene": gene_col, "fc": fc_col, "padj": padj_col}
    significant = _sig_genes(df, cols, padj_thr, fc_thr, ko_gene)
    df["_y"] = np.minimum(-np.log10(np.maximum(df[padj_col], np.finfo(float).tiny)), 16.)
    mask = df[gene_col].isin(significant)
    fig, ax = plt.subplots(figsize=(8, 5))
    for selected, color, label in ((~mask, "#a1a1aa", t("Not selected")), (mask, "#dc2626", t("Selected perturbations"))):
        ax.scatter(df.loc[selected, fc_col], df.loc[selected, "_y"], s=point_size, c=color, label=f"{label} ({int(selected.sum())})", rasterized=True)
    if padj_thr > 0:
        ax.axhline(min(16., -np.log10(padj_thr)), ls="--", color="grey", lw=.7)
    if fc_thr > 0:
        ax.axvline(fc_thr, ls="--", color="grey", lw=.7)
    display_genes = display_genes or {}
    for index, (_, row) in enumerate(df[mask].sort_values(padj_col).head(label_topn).iterrows()):
        label = display_genes.get(str(row[gene_col]), str(row[gene_col]))
        ax.annotate(label, (row[fc_col], row["_y"]), xytext=(5, 6 + index * 12), textcoords="offset points", fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#71717a", "lw": .5}, annotation_clip=True)
    ax.set(xlabel=t("Network distance ratio (FC; not expression fold change)"),
        ylabel=t("-log10(FDR), display capped at 16"), title=t("Virtual knockout") + ": " + display_genes.get(ko_gene, str(ko_gene)))
    ax.legend(frameon=False, fontsize=8)
    _localize_figure(fig)
    fig.tight_layout()
    return fig


@register
class S36ScTenifoldKnk(BaseModule):
    module_id = "s18_knk"
    name = "scTenifoldKnk Virtual KO"
    description = "Independent single-gene network perturbation hypotheses"
    category = "regulatory"
    dependencies = ["s01_load"]
    opt_in = True

    def required_steps(self, adata=None):
        return [] if adata is not None else list(self.dependencies)

    def parameters(self):
        return {
            "annotation_col": ParamDefinition("annotation_col", "Annotation Column", "str", ""),
            "population": ParamDefinition("population", "Population", "str", ""),
            "ko_genes": ParamDefinition("ko_genes", "KO Gene List", "str", ""),
            "volcano_padj_thr": ParamDefinition("volcano_padj_thr", "Perturbation FDR", "float", .05, 0., 1.),
            "n_top_genes": ParamDefinition("n_top_genes", "Top Genes for GRN", "int", 500, 20, 1500, advanced=True),
            "max_cells": ParamDefinition("max_cells", "Maximum Cells for GRN", "int", 500, 20, 5000, advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 42, 0, 2**31 - 1, advanced=True),
            "volcano_fc_thr": ParamDefinition("volcano_fc_thr", "Minimum Network Distance Ratio", "float", 0., 0., 100., advanced=True),
        }

    def run(self, adata, params=None, output_dir="", progress=None):
        params = params or {}
        try:
            targets = parse_gene_input(params.get("ko_genes", ""))
            if not targets or len(targets) > 20:
                raise ValueError(t("Specify 1-20 knockout targets using feature IDs or unambiguous symbols."))
            threshold, fc = float(params.get("volcano_padj_thr", .05)), float(params.get("volcano_fc_thr", 0.))
            if not np.isfinite([threshold, fc]).all() or not 0 <= threshold <= 1 or fc < 0:
                raise ValueError(t("Use an FDR between 0 and 1 and a nonnegative network ratio."))
            expr, target_ids, selection, mappings, settings = prepare_input(adata, params, targets)
        except (ValueError, TypeError, OverflowError) as exc:
            return StepResult.fail([str(exc)])
        folder = Path(output_dir) / "18-scTenifoldKnk" / (time.strftime("%Y%m%d-%H%M%S") + "-" + uuid.uuid4().hex[:10])
        folder.mkdir(parents=True, exist_ok=False)
        selection.to_csv(folder / "cell_selection.csv", index_label="cell_id")
        pd.DataFrame(mappings).to_csv(folder / "target_mapping.csv", index=False)
        expr.to_csv(folder / "input_counts.csv.gz", compression="gzip", index_label="feature_id")
        labels = {str(gene): str(gene) for gene in expr.index}
        for column in ("gene_symbol", "gene_symbols", "gene_names", "symbol"):
            if column in adata.var:
                symbols = adata.var.loc[expr.index, column].astype("string")
                duplicates = symbols.duplicated(keep=False)
                for gene, symbol in symbols.items():
                    if pd.notna(symbol) and str(symbol).strip():
                        labels[str(gene)] = f"{symbol} ({gene})" if duplicates.loc[gene] else str(symbol)
                break
        pd.DataFrame({"feature_id": expr.index, "display_label": [labels[gene] for gene in expr.index],
            "target": expr.index.isin(target_ids)}).to_csv(folder / "selected_features.csv", index=False)
        details = {"input": settings, "targets_requested": targets, "target_mapping": mappings,
            "fdr_threshold": threshold, "network_ratio_threshold": fc, "independent_single_target_knockouts": True,
            "scope": "Sampled population and selected feature panel, not whole-transcriptome or experimental CRISPR validation."}
        try:
            details["backend_version"] = importlib.metadata.version("scTenifoldpy")
        except importlib.metadata.PackageNotFoundError:
            details["backend_version"] = "unknown"
        if progress:
            progress.step_start(100, t("Building reference network"))
        backend = {}
        try:
            results = run_knk_batch(expr, target_ids, str(folder), seed=settings["seed"], audit=backend, progress=progress)
        except Exception as exc:
            results = {}
            backend["targets"] = [{"gene": gene, "status": "failed", "error": str(exc)} for gene in target_ids]
        details["backend"] = backend
        figures, figure_labels, significant, statuses = [], {}, {}, []
        for gene in target_ids:
            dr = results.get(gene)
            record = next((dict(item) for item in backend.get("targets", []) if item["gene"] == gene), {"gene": gene})
            try:
                if dr is None:
                    raise ValueError(record.get("error", "Backend returned no result."))
                validate_result(dr, expr.index)
                cols = _infer_cols(dr)
                sig = _sig_genes(dr, cols, threshold, fc, gene)
                stem = _safe_filename(gene)
                dr.to_csv(folder / f"scTenifoldKnk_KO_{stem}.csv", index=False)
                dr[dr[cols["gene"]].isin(sig)].to_csv(folder / f"selected_{stem}.csv", index=False)
                figure = build_volcano(dr, gene_col=cols["gene"], fc_col=cols["fc"], padj_col=cols["padj"],
                    padj_thr=threshold, fc_thr=fc, ko_gene=gene, display_genes=labels)
                path = folder / f"perturbation_{stem}.png"
                figure.savefig(path, dpi=140)
                figure.savefig(path.with_suffix(".pdf"))
                plt.close(figure)
                figures.append(str(path))
                figure_labels[str(path)] = labels[gene]
                significant[gene] = sig
                record.update(status="success", selected_genes=len(sig), zero_fdr=int((dr[cols["padj"]] == 0).sum()))
            except Exception as exc:
                record.update(status="failed", error=str(exc))
            statuses.append(record)
        if len(significant) > 1:
            names = list(significant)
            overlap = pd.DataFrame([[len(significant[a] & significant[b]) for b in names] for a in names], index=names, columns=names)
            overlap.to_csv(folder / "independent_ko_overlap.csv", index_label="target")
            fig, ax = plt.subplots(figsize=(6, 5))
            image = ax.imshow(overlap.values, cmap="Reds")
            ax.set_xticks(range(len(names)), [labels[name] for name in names], rotation=45, ha="right")
            ax.set_yticks(range(len(names)), [labels[name] for name in names])
            for i in range(len(names)):
                for j in range(len(names)):
                    ax.text(j, i, str(overlap.iloc[i, j]), ha="center", va="center")
            ax.set_title(t("Independent KO overlap; targets excluded"))
            fig.colorbar(image, ax=ax)
            _localize_figure(fig)
            fig.tight_layout()
            path = folder / "independent_ko_overlap.png"
            fig.savefig(path, dpi=140)
            fig.savefig(path.with_suffix(".pdf"))
            plt.close(fig)
            figures.append(str(path))
            figure_labels[str(path)] = "Independent KO overlap"
        details["target_status"] = statuses
        details["files"] = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(folder.iterdir()) if path.is_file()}
        manifest = folder / "provenance.json"
        manifest.write_text(json.dumps(details, indent=2, ensure_ascii=False), encoding="utf-8")
        warnings = [t("Virtual KO predicts network perturbation, not expression direction or experimental causality."),
            t("The manifold solver has no seed interface; saved coordinates permit exact score replay, not guaranteed identical refits.")]
        if not settings["annotation_col"]:
            warnings.append(t("All input cells were used as the population. Review biological coherence and sample effects."))
        failed = [item for item in statuses if item["status"] != "success"]
        if failed:
            warnings.append(t("Failed knockout targets") + ": " + "; ".join(f"{item['gene']}: {item['error']}" for item in failed))
        artifacts = {"n_ko_genes": len(significant), "ko_genes": list(significant), "n_sig_total": sum(map(len, significant.values())),
            "n_input_cells": expr.shape[1], "n_input_genes": expr.shape[0], "figures": figures, "figure_labels": figure_labels,
            "tables": [str(path) for path in sorted(folder.glob("*.csv"))], "provenance_json": str(manifest),
            "run_dir": str(folder), "target_status": statuses, "counts_source": settings["counts_source"]}
        if not significant:
            return StepResult(success=False, status="failed", data_changed=False, artifacts=artifacts,
                errors=[t("No knockout target completed. Inspect target status and the saved run report.")], warnings=warnings)
        if progress:
            progress.step_complete(t("Virtual knockout") + f": {len(significant)}/{len(target_ids)}")
        return StepResult.ok(adata=adata, data_changed=False, artifacts=artifacts, warnings=warnings,
            messages=[t("Completed independent knockouts: {count}; selected perturbations: {genes}.").format(count=len(significant), genes=artifacts["n_sig_total"])])
