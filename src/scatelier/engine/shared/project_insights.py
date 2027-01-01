"""Short cross-step findings from saved aggregates; no matrix reads or provider calls."""

from dataclasses import dataclass
from math import isfinite
from numbers import Real

from .result_insights import _count, _summary, _tr, result_available


@dataclass(frozen=True)
class Insight:
    steps: tuple[str, ...]
    finding: str
    limitation: str
    check: str

    def render(self):
        return (self.finding + "\n" + _tr("Caution: ", "注意：") + self.limitation
                + "\n" + _tr("Check: ", "验证：") + self.check)


def project_insights(context):
    """Use explicit denominators and report conflicts instead of reconciling them silently."""
    if context is None:
        return []

    def evidence(step):
        if not result_available(context, step):
            return {}
        record = context.step_results[step]
        if step == "s10_annotation":
            from .annotation_advice import merge_annotation
            return merge_annotation(record)
        return {**(record.get("artifacts") or {}), **(record.get("metrics") or {})}

    results = []
    qc, filt, dbl = map(evidence, ("s02_qc", "s04_filter", "s03_doublets"))
    clusters, markers, labels = map(evidence, ("s08_clustering", "s09_markers", "s10_annotation"))
    comparison, pathways = map(evidence, ("s13_deg", "s14_gsea"))
    before, kept = filt.get("n_before"), filt.get("n_after")
    failed = sorted(k for k in set(context.step_results) | set(context.plugin_data.get("analysis_attempts", {}))
                    if context.step_status(k) == "failed")
    if failed:
        results.append(Insight(tuple(failed),
            _tr(f"{len(failed)} steps failed or were interrupted.", f"{len(failed)} 个步骤失败或中断。"),
            _tr("Saved downstream results can predate the retry.", "下游结果可能来自重跑前。"),
            _tr("Resolve the failed step and recompute its dependents.", "先检查失败步骤，再重算依赖它的结果。")))
        return results

    if comparison:
        params = context.step_results["s13_deg"].get("params") or {}
        method = params.get("test_method")
        proportions = comparison.get("analysis_kind") == "cell_proportions" or method == "cell_proportions"
        summary = _summary("s13_deg", comparison, params)
        if summary:
            steps = ("s13_deg",)
            finding = summary.splitlines()[0]
            if proportions:
                if filt and _count(kept):
                    steps = ("s04_filter", *steps)
                    finding = _tr(f"{kept:,} cells retained. ", f"过滤保留 {kept:,} 个细胞。") + finding
                caution = _tr("Changes in the denominator can shift relative proportions.",
                              "不同样本过滤后的分母变化也会改变相对比例。")
                check = _tr("Compare counts and retention per donor, not gene-set enrichment.",
                            "按供体比较细胞数和保留率，不能用比例变化做基因集富集。")
            else:
                linked = comparison.get("comparison_run_id")
                if pathways and linked and linked == pathways.get("comparison_run_id"):
                    enrichment = _summary("s14_gsea", pathways, context.step_results["s14_gsea"].get("params") or {})
                else:
                    enrichment = ""
                if enrichment:
                    finding += " " + enrichment.splitlines()[0]
                    steps += ("s14_gsea",)
                caution = (_tr("Cells are not independent donors. Cell-level tests are exploratory.",
                               "细胞不等于独立供体，逐细胞检验仅供探索。") if method == "wilcoxon" else
                           _tr("Aggregate totals hide contrast directions and repeated genes.",
                               "汇总数可能包含重复基因，不能判断各比较的方向。"))
                check = _tr("Check replicates and the direction of each comparison.",
                            "逐组核对生物学重复和比较方向。")
                if enrichment:
                    check += _tr(" Verify the gene ranking and NES sign.", " 核对富集用的基因排序和 NES 方向。")
                elif pathways:
                    caution += _tr(" Enrichment not linked to this comparison.", " 富集与本次比较的关联未核实。")
                    check += _tr(" Rerun enrichment on this comparison.", " 请基于本次比较重跑富集。")
            if any(context.step_status(k) == "warning" for k in steps):
                caution += _tr(" Review step warnings.", " 请核对这些步骤的警告。")
            results.append(Insight(steps, finding, caution, check))

    n, types, unknown = clusters.get("n_clusters"), labels.get("n_cell_types"), labels.get("unassigned_cells")
    if "reliability" in labels:
        from .annotation_advice import advice
        if alert := advice(labels, _tr):
            results.insert(0, Insight(("s10_annotation",), *alert))
    if "label_comparison" in labels:
        from .label_agreement import agreement_note
        note = agreement_note(labels, _tr)
        if note:
            results.append(Insight(("s10_annotation",), note,
                _tr("A reference column does not establish independence.", "参考列本身不能证明独立性。"),
                _tr("Compare retention and recall by sample and type.", "分样本、类别核对保留率和召回率。")))
    if _count(n) and n and _count(types) and _count(unknown):
        steps = ("s08_clustering", "s10_annotation")
        finding = _tr(f"{n:,} clusters, {types:,} assigned label categories; {unknown:,} cells unassigned.",
                      f"{n:,} 个群对应 {types:,} 种已分配标签，另有 {unknown:,} 个细胞未分配。")
        mixed = labels.get("mixed_clusters")
        if isinstance(mixed, list) and mixed:
            # Cluster names can be user-supplied. Only quote short numeric IDs.
            ids = [str(x) for x in mixed[:5]]
            target = ""
            if all(s.isascii() and s.isdecimal() and len(s) <= 4 for s in ids):
                target = _tr(": ", "：") + _tr(", ", "、").join(ids) + ("..." if len(mixed) > 5 else "")
            noun = "cluster" if len(mixed) == 1 else "clusters"
            finding += _tr(f" {len(mixed)} mixed {noun}{target}.", f" 有 {len(mixed)} 个混合群{target}。")
        hits = markers.get("unique_markers")
        if _count(hits):
            steps = ("s08_clustering", "s09_markers", "s10_annotation")
            finding += _tr(f" {hits:,} distinct marker hits.", f" 群间检出 {hits:,} 个不同标记基因。")
        results.append(Insight(steps, finding,
            _tr("Clusters and labels need not match one-to-one. Marker overlap is not independent validation.",
                "分群与标签不必一一对应，标记重合不是独立验证。"),
            _tr("Review mixed or small clusters by sample with several markers and independent labels.",
                "分样本核对混合群或小群的多个标记，并用独立标签复核。")))

    flagged, initial = qc.get("n_flagged"), qc.get("n_cells_before")
    if all(map(_count, (before, kept, flagged, initial))) and initial and kept <= before and flagged <= initial:
        steps = ("s02_qc", "s04_filter")
        if initial != before:
            results.append(Insight(steps,
                _tr(f"QC had {initial:,} cells, but filtering started with {before:,}.",
                    f"质控有 {initial:,} 个细胞，过滤输入却为 {before:,} 个。"),
                _tr("The denominators differ.", "两步分母不同，不能直接比较。"),
                _tr("Check the input and run history.", "核对输入和运行记录。")))
        else:
            finding = _tr(f"QC flagged {flagged:,}/{initial:,}. Filtering excluded {before-kept:,} and retained {kept:,}.",
                          f"质控标记 {flagged:,}/{initial:,} 个，过滤实际排除 {before-kept:,} 个，保留 {kept:,} 个。")
            excluded, extra = filt.get("excluded_qc"), filt.get("excluded_doublets")
            if _count(excluded) and _count(extra) and excluded + extra == before - kept and dbl:
                steps = ("s02_qc", "s03_doublets", "s04_filter")
                finding += _tr(f" Doublet rules excluded {extra:,} beyond QC.", f" 双细胞规则在质控之外额外排除 {extra:,} 个。")
            gap = qc.get("qc_retention_gap_pp")
            if isinstance(gap, Real) and not isinstance(gap, bool) and isfinite(gap) and 0 <= gap <= 100:
                caution = _tr(f"Largest within-sample QC pass-rate gap: {gap:g} pp across reference types (20+ cells each).",
                              f"样本内参考类型间质控通过率最大相差 {gap:g} 个百分点（每类至少 20 个细胞）。")
                check = _tr("Compare sequencing depth and thresholds before attributing this to type bias.",
                            "先比较测序深度和阈值，再判断是否存在类型偏倚。")
            else:
                caution = _tr("Surviving cells cannot identify type-specific losses.",
                              "不能从留存细胞推断各类型的损失。")
                check = _tr("Compare retention by sample using independent pre-QC labels.",
                            "用质控前的独立标签，分样本比较各类保留率。")
            results.append(Insight(steps, finding, caution, check))

    untested = dbl.get("untested_cells")
    if filt and (filt.get("filter_doublets") is False or (_count(untested) and untested)):
        data = context.adata
        if filt.get("filter_doublets") is False:
            finding = _tr("Doublet filtering was disabled.", "过滤时未启用双细胞排除。")
        elif data is not None and data.n_obs == kept and "doublet_status" in data.obs:
            unresolved = int(data.obs["doublet_status"].astype("string").ne("tested").fillna(True).sum())
            if not unresolved:
                return results
            finding = _tr(f"{unresolved:,}/{kept:,} retained cells lack a doublet test.",
                          f"保留的 {kept:,} 个细胞中，有 {unresolved:,} 个未完成双细胞检测。")
        else:
            finding = _tr(f"{untested:,} cells were not tested for doublets before filtering. Retained count unknown.",
                          f"过滤前有 {untested:,} 个细胞未接受双细胞检测，无法确认其中多少被保留。")
        results.append(Insight(("s03_doublets", "s04_filter") if dbl else ("s04_filter",), finding,
            _tr("Retained cells are not confirmed singlets.", "保留细胞不一定都是单细胞。"),
            _tr("Check retained cells by library before interpreting mixed labels.",
                "解释混合标签前，按文库核对保留细胞的检测状态。")))
    return results


def interpret_project(context, limit=4):
    items = project_insights(context)
    if not items:
        return _tr("Not enough current results for a combined review. Check the individual steps.",
                   "当前结果还不足以综合解读，请先核对各步骤。")
    return "\n\n".join(item.render() for item in items[:limit])
