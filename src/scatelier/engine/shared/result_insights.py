"""Local, read-only interpretation of saved outcomes, never model-supplied numbers."""

from datetime import datetime
from math import isfinite
from numbers import Integral, Real

from .i18n import get_language, t


def _tr(en, zh):
    return zh if get_language() == "zh" else en


def latest_step(context):
    """Only recorded attempts establish recency; numeric step order does not."""
    times = {}
    for key, item in context.plugin_data.get("analysis_attempts", {}).items():
        if item.get("status") == "invalidated" or key == "s20_llm":
            continue
        try:
            when = datetime.fromisoformat(item["started_at"])
        except (KeyError, TypeError, ValueError):
            continue
        if when.tzinfo is not None:
            times[key] = when
    if times:
        newest = max(times.values())
        matches = [key for key, when in times.items() if when == newest]
        return matches[0] if len(matches) == 1 else ""
    keys = set(context.step_results) - {"s20_llm"}
    return next(iter(keys)) if len(keys) == 1 else ""


def _count(value):
    return isinstance(value, Integral) and not isinstance(value, bool) and value >= 0


def _fraction(value):
    return isinstance(value, Real) and not isinstance(value, bool) and isfinite(value) and 0 <= value <= 1


def _comparison(info, params):
    if info.get("analysis_kind") == "cell_proportions" or params.get("test_method") == "cell_proportions":
        passed, total = info.get("significant_cell_types"), info.get("tested_cell_types")
        if _count(passed) and _count(total) and passed <= total and total:
            return _tr(f"{passed:,} of {total:,} tested cell types met the cutoff for a proportion change. "
                       "Each donor/condition denominator includes Unknown if present. Fractions do not show absolute expansion.",
                       f"比较了 {total:,} 种细胞的相对比例，{passed:,} 种达到阈值。"
                       "各供体每个条件下的分母包含标为 Unknown 的细胞（如有）。比例变化不等于绝对数量增减。")
        return ""
    n, up, down = (info.get(k) for k in ("n_comparisons", "total_up", "total_down"))
    if not all(map(_count, (n, up, down))) or not n:
        return ""
    lines = [_tr(f"{n:,} completed comparisons: {up:,} up, {down:,} down (set 1 vs set 2).",
                 f"完成 {n:,} 组比较。第一组相对第二组上调 {up:,} 项、下调 {down:,} 项。")]
    if n > 1:
        lines.append(_tr("A gene can count once per comparison.", "同一基因在不同比较中可重复计数。"))
    if not up + down:
        lines.append(_tr("No calls met the criteria. This does not establish equivalence.",
                         "没有达到筛选条件的记录，不能据此认定两组相同。"))
    rows = info.get("summaries")
    if isinstance(rows, list):
        failed = sum(isinstance(row, dict) and "error" in row for row in rows)
        if failed:
            lines.append(_tr(f"{failed} failed comparisons excluded.", f"另有 {failed} 组比较失败，未计入。"))
    if params.get("test_method") == "wilcoxon":
        lines.append(_tr("Cell-level Wilcoxon is exploratory. Cells from one donor are not independent replicates.",
                         "按细胞做的 Wilcoxon 检验仅供探索。同一供体的细胞不能当作独立生物学重复。"))
    elif params.get("test_method") == "pseudobulk":
        lines.append(_tr("Check the biological replicate column and pairing in the pseudobulk design.",
                         "请核对伪批量分析的生物学重复列和配对关系。"))
    return "\n".join(lines)


def _summary(step, info, params):
    def counts(*keys):
        return all(_count(info.get(key)) for key in keys)

    if step == "s02_qc" and counts("n_flagged", "n_cells_before"):
        n, total = info["n_flagged"], info["n_cells_before"]
        if not total or n > total:
            return ""
        lines = [_tr(f"QC flagged {n:,} of {total:,} cells ({100*n/total:.1f}%). This preview removed none.",
                     f"质控标记 {n:,}/{total:,} 个细胞（{100*n/total:.1f}%）。预览这一步没有删除细胞。")]
        if info.get("qc_mt_available") is False:
            lines.append(_tr("MT% was unavailable, not zero. Check gene symbols before filtering.",
                             "线粒体比例无法计算，并非为零。过滤前请检查基因名。"))
        elif counts("qc_adaptive_only") and 0 < info["qc_adaptive_only"] <= n:
            extra = info["qc_adaptive_only"]
            lines.append(_tr(f"{extra:,} were flagged only by adaptive limits. Compare their depth by sample before filtering.",
                             f"其中 {extra:,} 个仅触发自适应阈值。过滤前请分样本核对这些细胞的测序深度。"))
        elif n:
            lines.append(_tr("Flag reasons can overlap. Check sample-specific thresholds before filtering.",
                             "不同标记原因可以重叠。过滤前请核对每个样本的阈值。"))
        gap = info.get("qc_retention_gap_pp")
        if isinstance(gap, Real) and not isinstance(gap, bool) and 0 <= gap <= 100:
            lines.append(_tr(f"Largest within-sample gap in pass rates: {gap:g} percentage points "
                             "(reference types with at least 20 cells each). Review before filtering.",
                             f"同一样本内，不同参考类型的通过率最大相差 {gap:g} 个百分点"
                             "（每类至少 20 个细胞）。过滤前请核对差异来源。"))
        return "\n".join(lines)
    if step == "s03_doublets" and counts("total_doublets", "tested_cells"):
        n, tested = info["total_doublets"], info["tested_cells"]
        if not tested or n > tested:
            return ""
        result = _tr(f"{n:,} of {tested:,} tested cells were flagged as possible doublets ({100*n/tested:.1f}%).",
                     f"受检 {tested:,} 个细胞，疑似双细胞 {n:,} 个（{100*n/tested:.1f}%）。")
        if counts("untested_cells") and info["untested_cells"]:
            other = info["untested_cells"]
            result += _tr(f" Another {other:,} untested cells bring the total to {tested + other:,}.",
                          f"另有 {other:,} 个未检测，两组合计 {tested + other:,} 个。")
        return result + _tr("\nNeither negative nor untested means confirmed singlet. Detection does not remove cells. "
                            "Review by library; check against sample hashes or donor genotypes if available.",
                            "\n阴性或未检测都不代表已确认的单细胞。检测不会删除细胞。请分文库复核，有条件时对照样本标签或供体基因型。")
    if step == "s04_filter" and counts("n_before", "n_after"):
        total, kept = info["n_before"], info["n_after"]
        if not total or kept > total:
            return ""
        result = _tr(f"{kept:,} of {total:,} cells retained ({100*kept/total:.1f}%); {total-kept:,} excluded.",
                     f"保留 {kept:,}/{total:,} 个细胞（{100*kept/total:.1f}%），实际排除 {total-kept:,} 个。")
        if counts("excluded_qc", "excluded_doublets") and info["excluded_qc"] + info["excluded_doublets"] == total-kept:
            result += "\n" + t("Excluded: QC {qc:,} · additional doublets {doublets:,}.").format(
                qc=info["excluded_qc"], doublets=info["excluded_doublets"])
        return result + _tr("\nCompare retention by sample before interpreting cell proportions.",
                            "\n解读细胞比例前，请比较不同样本的保留率。")
    if step == "s08_clustering":
        if counts("reference_cells", "input_cells", "reference_clusters"):
            return _tr("Reference: {reference_cells:,} of {input_cells:,} cells, {reference_clusters:,} clusters. "
                       "Other cells were projected, not independently clustered. Check rare groups separately.",
                       "用 {input_cells:,} 个细胞中的 {reference_cells:,} 个建立参考，得到 {reference_clusters:,} 个群。"
                       "其余细胞做投影，不是全量聚类，请单独复核稀有群。").format(**info)
        if counts("n_clusters") and info["n_clusters"]:
            n = info["n_clusters"]
            sizes = info.get("cluster_sizes")
            if n == 1:
                return _tr("Leiden found one cluster. A between-cluster marker test needs at least two.",
                           "Leiden 只得到一个群，无法进行群间标记基因比较。")
            text = _tr(f"Leiden found {n:,} clusters. This is not a cell-type count.",
                       f"Leiden 得到 {n:,} 个群，不等于 {n:,} 种细胞。")
            if isinstance(sizes, dict) and len(sizes) == n and all(_count(v) and v for v in sizes.values()):
                low, high = min(sizes.values()), max(sizes.values())
                text += _tr(f" Cluster sizes: {low:,} to {high:,} cells.", f"最小群 {low:,} 个细胞，最大群 {high:,} 个。")
            return text + _tr(" Compare markers and sample composition.", "请对照标记基因组合和样本构成。")
    if step == "s09_markers":
        if info.get("gene_scope") == "skipped_single_cluster":
            return _tr("Only one cluster was available. No between-cluster test was performed.",
                       "只有一个细胞群，未进行群间检验。不能据此判定没有标记基因。")
        if counts("n_markers", "unique_markers"):
            return _tr("{n_markers:,} cluster-gene hits represent {unique_markers:,} distinct genes. "
                       "Check expression across clusters. These are not donor-level condition tests.",
                       "{n_markers:,} 条群与基因的匹配记录涉及 {unique_markers:,} 个不同基因。"
                       "请对照各群表达，这不是供体层面的组间差异检验。").format(**info)
    if step == "s10_annotation" and counts("n_cell_types", "unassigned_cells"):
        from .label_agreement import agreement_note
        method = info.get("method", params.get("method"))
        source = _tr("Annotation", "注释")
        if method in ("score_cluster", "score_cell"):
            source = _tr("Marker scoring", "标记基因评分")
        elif method in ("pbmc_reference", "rare_immune", "celltypist", "immune_transfer"):
            source = _tr("Reference annotation", "参考模型注释")
        elif method == "apply":
            source = _tr("Applied labels", "应用已有标签")
        text = _tr("{n_cell_types:,} labels excluding Unknown; {unassigned_cells:,} cells unassigned.",
                   "{n_cell_types:,} 种标签（不含 Unknown），{unassigned_cells:,} 个细胞未分配。")
        lines = [source + " · " + text.format(**info)]
        if (method == "immune_transfer" and counts("transfer_rejected")
                and info["transfer_rejected"] <= info["unassigned_cells"]):
            n = info["transfer_rejected"]
            lines.append(_tr(f"Atlas review withheld {n:,} of the unassigned labels. Check the RNA and an independent assay.",
                             f"未分配中有 {n:,} 个为图谱复核后拒识。请结合 RNA 和独立实验核对。"))
        if method == "immune_transfer" and "reliability" in info:
            from .annotation_advice import advice
            if alert := advice(info, _tr):
                lines.extend(alert)
        elif (method == "immune_transfer" and info.get("axis_version") == "myeloid-axis-v1"
                and counts("axis_scored", "axis_disagreed", "axis_revised")
                and info["axis_disagreed"] > 0
                and info["axis_disagreed"] + info["axis_revised"] <= info["axis_scored"]):
            n = info["axis_disagreed"]
            lines.append(_tr(f"{n:,} myeloid calls disagreed with the RNA axis and were retained. "
                             "Check by donor and tissue with protein evidence when available.",
                             f"{n:,} 个髓系标签与 RNA 状态倾向不一致，已保留原判。请按供体和组织核对，优先参考蛋白证据。"))
        if comparison := agreement_note(info, _tr):
            lines.append(comparison)
        if counts("unassigned_subtypes"):
            n = info["unassigned_subtypes"]
            lines.append(_tr(f"Unassigned subtypes: {n:,}. Do not add this to the broad count.",
                             f"亚型未分配 {n:,} 个，与大类未分配可能重叠，不能相加。"))
        if isinstance(info.get("mixed_clusters"), list) and info["mixed_clusters"]:
            n = len(info["mixed_clusters"])
            lines.append(_tr(f"Inspect markers in {n} mixed clusters before merging labels.",
                             f"有 {n} 个混合群，合并标签前请核对每群的标记组合。"))
        else:
            lines.append(_tr("Cross-check labels with multiple markers by sample. Coverage is not accuracy.",
                             "请分样本用多个标记核对标签。分配率不是准确率。"))
        return "\n".join(lines)
    if step == "s13_deg":
        return _comparison(info, params)
    if step == "s14_gsea" and counts("passing_terms", "tested_terms"):
        n, total = info["passing_terms"], info["tested_terms"]
        if n > total or not total:
            return ""
        threshold = info.get("fdr_threshold", params.get("fdr_threshold"))
        cutoff = f"FDR ≤ {threshold:g}" if _fraction(threshold) else _tr("selected FDR", "所选 FDR 阈值")
        result = _tr(f"{n:,} of {total:,} gene-set tests passed ({cutoff}).",
                     f"{total:,} 项基因集检验中，{n:,} 项通过（{cutoff}）。")
        if counts("failed_comparisons") and info["failed_comparisons"]:
            failed = info["failed_comparisons"]
            result += _tr(f" {failed} comparisons failed.", f"另有 {failed} 组比较失败。")
        return result + (_tr("\nCheck the NES sign and contrast. Enrichment alone does not prove activation.",
                             "\n请核对 NES 正负和比较方向。富集本身不证明通路被激活。") if n else
                         _tr("\nNo passing terms does not establish absence of a biological effect.",
                             "\n没有条目通过阈值，不等于没有生物学效应。"))
    return _other_summary(step, info)


def _other_summary(step, info):
    # Only substitute validated counts, never arbitrary project strings, paths or log messages.
    templates = {
        "s01_load": ("n_cells n_genes",
                     "Imported {0:,} cells and {1:,} genes. Confirm raw counts and sample identities before QC.",
                     "导入 {0:,} 个细胞、{1:,} 个基因。质控前请确认原始计数和样本身份。"),
        "s02_ambient": ("ambient_libraries ambient_removed_counts",
                        "Corrected {0:,} libraries, removing {1:,} counts, not cells. Review the refreshed QC.",
                        "校正 {0:,} 个文库，扣除 {1:,} 个计数，不是删除细胞。请复核更新后的质控。"),
        "s05_normalize": ("n_hvg", "Selected {0:,} highly variable genes. These are features, not confirmed markers.",
                          "选出 {0:,} 个高变基因，用于描述细胞差异，不等于确认了标记基因。"),
        "s06_cell_cycle": ("s_genes_found g2m_genes_found",
                           "Matched {0:,} S and {1:,} G2/M genes. Check marker coverage before interpreting phase.",
                           "匹配到 S 期基因 {0:,} 个、G2/M 期基因 {1:,} 个。解读周期前先检查标记覆盖。"),
        "s07_batch": ("n_batches", "Batch groups: {0:,}. Check whether batch and condition coincide.",
                      "记录了 {0:,} 个批次。请确认批次与实验条件是否重合。"),
        "s07_assess": ("assessed_cells", "Integration assessed on {0:,} cells. Check biological separation as well as mixing.",
                       "用 {0:,} 个细胞评估整合。除了批次混合程度，还要看不同生物学群体是否可分。"),
        "s11_modules": ("n_modules set_count",
                        "Scored {0:,} of {1:,} gene sets. Scores are not probabilities. Check feature coverage.",
                        "共 {1:,} 套基因集，其中 {0:,} 套完成评分。分数不是概率，请核对基因覆盖。"),
        "s12_subcluster": ("populations_completed cells_subclustered populations_failed",
                           "Subclustered {1:,} cells in {0:,} populations; {2:,} populations failed. Review markers within each parent.",
                           "在 {0:,} 个群体中对 {1:,} 个细胞做了亚群分析，另有 {2:,} 个群体失败。请在各自母群内核对标记。"),
        "s15_genepanel": ("n_genes n_figures", "{0:,} genes shown in {1:,} plots. Compare expression on the same scale.",
                          "展示 {0:,} 个基因，共 {1:,} 张图。比较表达强弱时请核对色标范围。"),
        "s16_trajectory": ("n_cells n_components",
                           "{0:,} cells in {1:,} connected components. Pseudotime is not elapsed time. Check the root and connectivity.",
                           "{0:,} 个细胞分属 {1:,} 个连通分量。拟时序不是真实时间，请核对起点和连通性。"),
        "s17_cellchat": ("sampled_cells n_groups failed_backends",
                         "Used {0:,} cells in {1:,} groups. Failed methods: {2:,}. Predicted interactions are hypotheses, not proof.",
                         "纳入 {0:,} 个细胞、{1:,} 个群，失败方法数 {2:,}。预测的相互作用仍需独立验证。"),
        "s18_knk": ("n_ko_genes n_sig_total", "Completed {0:,} virtual targets, {1:,} selected effects. This is a model, not an experiment.",
                    "完成 {0:,} 个靶点的虚拟敲除，筛出 {1:,} 项预测变化。这是模型结果，不是实验证据。"),
        "s19_export": ("result_files missing_or_excluded_files",
                       "Archived {0:,} result files; {1:,} missing or excluded. Keep the source matrices and project separately.",
                       "归档 {0:,} 个结果文件，缺失或未纳入 {1:,} 个。请另外保留原始矩阵和项目。"),
    }
    if step not in templates:
        return ""
    keys, en, zh = templates[step]
    values = [info.get(k) for k in keys.split()]
    return _tr(en, zh).format(*values) if all(map(_count, values)) else ""


def _current_record(context, step):
    record = context.step_results.get(step, {})
    attempt = context.latest_attempt(step)
    run = (record.get("metrics") or {}).get("analysis_run_id")
    # Ambient correction records the refreshed QC under the same run ID.
    if step == "s02_qc" and run and run == context.latest_attempt("s02_ambient").get("run_id"):
        attempt = context.latest_attempt("s02_ambient")
    return record, attempt


def result_available(context, step):
    """Guard every assistant view against a retry superseding a saved success."""
    record, attempt = _current_record(context, step)
    return (bool(record) and context.step_status(step) in ("success", "warning")
            and record.get("success") is not False
            and context.latest_attempt(step).get("status") in (None, "success", "warning")
            and attempt.get("status") in (None, "success", "warning")
            and _matching_run(attempt, record))


def _highlight_summary(context, highlight):
    from .expression import expression_masks
    from .samples import missing_labels

    gene, expression = highlight
    data = context.adata
    if data is None or expression.shape != (data.n_obs,):
        return ""
    finite, positive = expression_masks(expression)
    n, total = int(positive.sum()), int(finite.sum())
    if not total:
        return _tr("No finite expression values available.", "没有可用的表达值。")
    lines = [_tr(f"{gene} > 0: {n:,}/{total:,} cells with valid values ({100*n/total:.1f}%).",
                 f"{gene} > 0：有效读数中 {n:,}/{total:,} 个细胞表达（{100*n/total:.1f}%）。")]
    if total < data.n_obs:
        lines.append(_tr(f"Missing: {data.n_obs-total:,}.", f"另有 {data.n_obs-total:,} 个缺失值，未计入分母。"))
    if not n:
        lines.append(_tr("No signal detected here does not prove absence.", "当前未检出信号，不代表该基因一定不表达。"))
        return "\n".join(lines)
    step = "s10_annotation"
    if "cell_type" in data.obs and result_available(context, step):
        types = data.obs["cell_type"].astype("string").str.strip()
        types = types.mask(missing_labels(types), "Unknown")
        counts = types[positive].value_counts()
        labels = [f"{name} {count:,}" for name, count in counts.iloc[:3].items()]
        if len(counts) > 3:
            labels.append(t("Other {n}").format(n=f"{counts.iloc[3:].sum():,}"))
        lines.append(_tr("Labels among positive cells: ", "表达细胞的标签分布：") + " · ".join(labels))
        assigned = counts.drop("Unknown", errors="ignore")
        if not assigned.empty and (len(assigned) == 1 or assigned.iloc[0] > assigned.iloc[1]):
            top = assigned.index[0]
            hits = int(assigned.iloc[0])
            baseline = int((types[finite & ~positive] == top).sum())
            within = f"{hits:,}/{n:,} ({100*hits/n:.1f}%)"
            text = _tr(f"{top} label: {within} of positives", f"{top} 标签占比：阳性组 {within}")
            if total > n:
                other = f"{baseline:,}/{total-n:,} ({100*baseline/(total-n):.1f}%)"
                text += _tr(f"; {other} of other measured cells.", f"；其余有效读数组 {other}。")
            else:
                text += _tr("; no measured comparison group.", "；没有其他有效读数可供比较。")
            lines.append(text)
        if types[finite].eq("Unknown").any():
            lines.append(_tr("Denominators include unassigned cells.", "分母包含未分配的细胞。"))
        if context.step_status(step) == "warning":
            lines.append(_tr("Review the annotation warnings.", "请复核注释页的警告。"))
    lines.append(_tr("One gene cannot establish annotation accuracy. Compare with independent cell-type labels "
                     "for the same cells, not donor IDs.",
                     "单个基因不能证明注释准确率。请逐细胞对照独立的细胞类型标签，供体编号不能代替类型标签。"))
    return "\n".join(lines)


def _matching_run(attempt, record):
    run = attempt.get("run_id")
    saved = (record.get("metrics") or {}).get("analysis_run_id")
    return not run or run == saved


def explain_step(context, step="", *, highlight=None):
    """Interpret only the selected page, or the latest known attempt from Home."""
    from scatelier.engine.registry import get_module

    if context is None:
        return _tr("Open a project to interpret its results.", "请打开项目后再解读结果。")
    step = step or latest_step(context)
    if not step:
        return _tr("Open the analysis page you want to review.", "请打开要解读的分析页面。")
    module = get_module(step)
    record, attempt = _current_record(context, step)
    params = record.get("params", context.params.get(step, {})) or {}
    name = t(module.name) if module else _tr("Result", "结果")
    if step == "s13_deg" and params.get("test_method") == "cell_proportions":
        name = _tr("Cell proportions", "细胞比例")
    if step == "s08_clustering" and getattr(context.adata, "isbacked", False):
        name = t("Reference Analysis")
    status = context.step_status(step)
    prefix = name + "\n"
    if context.latest_attempt(step).get("status") == "invalidated":
        return prefix + _tr("An upstream change invalidated this result. Rerun this step first.",
                            "上游分析已变更，旧结果失效。请先重新运行这一步。")
    if status == "failed" or attempt.get("status") in ("failed", "interrupted") or record.get("success") is False:
        return prefix + _tr("The last attempt failed or was interrupted. Check the error before using any earlier result.",
                            "最近一次运行失败或中断。请先检查错误，不能把之前保存的结果当成本次结果。")
    if context.latest_attempt(step).get("status") in ("running", "cancelled", "canceled"):
        return prefix + _tr("The latest run did not finish. No new result is ready.",
                            "本次运行尚未完成或已取消，没有可解读的新结果。")
    if status == "skipped":
        return prefix + (_tr("Batch correction was skipped. No correction was applied.",
                             "本次跳过批次校正，没有应用校正。") if step == "s07_batch" else
                         _tr("Skipped. No result was produced.", "本次已跳过，没有生成结果。"))
    if status not in ("success", "warning") or not record:
        return prefix + _tr("No current result. Check the inputs and run this step first.",
                            "当前没有可用结果。请核对输入并先完成此步骤。")
    if step == "s10_annotation":
        from .annotation_advice import merge_annotation
        info = merge_annotation(record)
    else:
        info = {**(record.get("artifacts") or {}), **(record.get("metrics") or {})}
    if not result_available(context, step):
        return prefix + _tr("Saved results belong to a different run. Check the analysis history.",
                            "保存结果与当前运行编号不一致，请核对分析记录。")
    summary = _summary(step, info, params) or _tr(
        "The record lacks sufficient metrics. Review the result table before drawing conclusions.",
        "记录中的指标不足，请先核对结果表，暂不能据此下结论。")
    if step == "s08_clustering" and highlight is not None:
        detail = _highlight_summary(context, highlight)
        if detail:
            summary = detail + "\n\n" + summary
    if status == "warning" or record.get("warnings"):
        summary += _tr("\nReview the warnings on this page.", "\n请核对本页的警告信息。")
    return prefix + summary
