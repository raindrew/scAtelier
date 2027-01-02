"""Local, aggregate-only review. Never infer donors from library or cell IDs."""

from .i18n import get_language
from .samples import missing_labels


def _tr(en, zh):
    return zh if get_language() == "zh" else en


def _column(obs, chosen, names):
    if chosen:
        return chosen if isinstance(chosen, str) and chosen in obs else None
    matches = [k for k in obs if str(k).casefold() in names]
    if matches and all(obs[key].equals(obs[matches[0]]) for key in matches[1:]):
        return matches[0]
    return None


def design_review(obs, params=None, batch_key="sample", *, batch_only=False):
    """Return a description and actionable caveats for the current metadata, not a fitted model."""
    params = params or {}
    if obs is None or obs.empty:
        return "", []
    donor = _column(obs, params.get("replicate_col"),
                    {"donor", "donor_id", "patient", "patient_id", "individual", "subject", "subject_id"})
    condition = _column(obs, params.get("group_col"), {"condition", "treatment", "stim", "group"})
    # A single-file import supplies a constant group if none was provided.
    if not params.get("group_col") and "group" in obs and obs["group"].nunique() <= 1:
        condition = _column(obs, None, {"condition", "treatment", "stim"}) or condition
    issues = []
    batch = ""
    if condition is None or missing_labels(obs[condition]).any():
        if batch_only:
            return "", []
        return "", [_tr("Confirm one complete condition column before comparing groups.",
                        "组间比较前，请确认一列完整且明确的实验条件。")]
    groups = obs[condition].astype("string").str.strip()
    pair = [str(params.get(k) or "").strip() for k in ("group_1", "group_2")]
    if any(pair):
        if not all(pair) or len(set(pair)) != 2 or not set(pair).issubset(groups.unique()):
            return "", [_tr("Select two distinct observed conditions.", "请选择两个不同且实际存在的条件。")]
        groups = groups[groups.isin(pair)]
    n_groups = groups.nunique()
    if n_groups < 2:
        if batch_only:
            return "", []
        return "", [_tr("Only one condition is visible. Check group labels before comparison.",
                        "仅识别到一个条件，组间比较前请核对分组。")]
    if isinstance(batch_key, str) and batch_key in obs:
        captures = obs[batch_key].loc[groups.index]
        if not missing_labels(captures).any() and groups.groupby(captures, observed=True).nunique().eq(1).all():
            batch = _tr("Each batch contains only one condition. Correction may erase biology; compare uncorrected results.",
                        "每个批次只含一个条件，校正可能消去生物差异。请对照未校正结果。")
    if batch:
        issues.append(batch)
    if batch_only:
        return "", issues
    if params.get("test_method") == "wilcoxon":
        issues.append(_tr("Cell-level Wilcoxon is exploratory; cells are not independent donors.",
                          "逐细胞 Wilcoxon 仅供探索，细胞不能作为独立供体。"))
    if (not donor or donor == condition or str(donor).casefold() in
            {"sample", "library", "library_id", "barcode", "cell_id", "batch", "capture", "sample_id"}
            or missing_labels(obs[donor].loc[groups.index]).any()):
        issues.append(_tr("Confirm complete biological donor IDs. Libraries and cells are not replicates.",
                          "请确认完整的供体编号，文库和细胞都不能代替生物学重复。"))
        return "", issues
    if not params.get("replicate_col") and params.get("test_method", "pseudobulk") != "wilcoxon":
        issues.append(_tr("Confirm the candidate donor column before fitting a model.",
                          "拟合模型前请确认候选供体列。"))
    donors = obs[donor].loc[groups.index].astype("string").str.strip()
    if donors.nunique() == len(donors):
        issues.append(_tr("Every cell has a different ID. Check for cell barcodes.", "每个细胞的编号都不同，请排查是否误选了条形码。"))
        return "", issues
    sizes = donors.groupby(groups, observed=True).nunique()
    low = int(sizes.min())
    total = donors.nunique()
    summary = _tr(f"Metadata: {total} candidate donors, {n_groups} conditions; minimum {low} donors per condition.",
                  f"按当前元数据：疑似 {total} 位供体，{n_groups} 个条件，每个条件最少 {low} 位供体。")
    if low < 2:
        issues.append(_tr("Fewer than two donors in a group. Report descriptively, not as replicated evidence.",
                          "有组不足两位供体，只宜描述，不能当成有重复支持的差异。"))
    if n_groups == 2:
        shared = int(groups.groupby(donors, observed=True).nunique().eq(2).sum())
        summary += _tr(f" Shared donors: {shared}.", f"两组共有 {shared} 位供体。")
        if shared and (not params.get("paired_design") or shared < total):
            issues.append(_tr("Use a paired comparison; review incomplete pairs and recheck donors after filtering.",
                              "请按供体配对，检查缺失配对，并在过滤后重新核对供体。"))
        if params.get("paired_design") and shared < 2:
            issues.append(_tr("Fewer than two complete pairs; do not fit a paired model.",
                              "完整配对不足两对，请勿拟合配对模型。"))
    else:
        issues.append(_tr("Select the two conditions before assessing pairing.", "请先指定两个比较条件，再核对配对。"))
    return summary, issues


def plan_warnings(data, module, params):
    if module not in {"s07_batch", "s13_deg"} or data is None:
        return []
    params = params or {}
    if module == "s07_batch":
        if not params.get("batch_enabled", True):
            return []
        _, issues = design_review(getattr(data, "obs", None), batch_key=params.get("batch_key", "sample"), batch_only=True)
        return issues
    _, issues = design_review(getattr(data, "obs", None), params, batch_key=None)
    return issues


def selection_notes(info):
    """Use the saved pre-filter denominators, never infer them from survivors."""
    from .i18n import t

    notes = []
    loss = info.get("qc_loss_signal")
    if (isinstance(loss, dict) and isinstance(loss.get("proxy"), str)
            and type(loss.get("flagged")) is int and type(loss.get("cells")) is int
            and 0 <= loss["flagged"] <= loss["cells"] and loss["cells"]
            and type(loss.get("library_pct")) in (int, float) and 0 <= loss["library_pct"] <= 100):
        proxy = t(loss["proxy"])
        n, total, rate = loss["flagged"], loss["cells"], loss["library_pct"]
        notes.append(_tr(
            f"Adaptive MT% alone flagged {n:,}/{total:,} with the {proxy} RNA signal vs {rate:.1f}% in that library. "
            "Not cell labels. Compare fixed limits on a branch.",
            f"仅自适应 MT% 额外标记了 {n:,}/{total:,} 个带有{proxy}信号的细胞，同文库为 {rate:.1f}%。"
            "RNA 信号不等于类型真值，建议在分支中对照固定阈值。"))
    counts = info.get("doublet_tag_counts")
    if not isinstance(counts, dict):
        return notes
    for tag, metric in (("doublet", "retained"), ("singlet", "excluded_doublets")):
        group = counts.get(tag)
        if not isinstance(group, dict):
            continue
        n, total = group.get(metric), group.get("cells")
        if type(n) is not int or type(total) is not int or not 0 <= n <= total or not total:
            continue
        if tag == "doublet":
            notes.append(_tr(f"HTO doublets retained: {n:,}/{total:,}.", f"HTO 双标签仍保留 {n:,}/{total:,} 个。"))
        else:
            notes.append(_tr(f"HTO singlets removed by doublet filtering: {n:,}/{total:,}.",
                             f"双细胞过滤排除的 HTO 单标签：{n:,}/{total:,} 个。"))
    if counts:
        notes.append(_tr("Tags are a cross-check, not ground truth. Review by library and CLR margin.",
                         "样本标签仅供交叉核对，不是真值。请按文库和 CLR 归一化方向复核。"))
    return notes


def review_project(context, *, design_notes=None):
    """Read only current-step evidence; prior successes can survive failed retries."""
    from .result_insights import result_available

    data = getattr(context, "adata", None)
    if data is None:
        return []
    settings = getattr(context, "params", {})
    results = context.step_results

    def evidence(key):
        if result_available(context, key):
            if key == "s10_annotation":
                from .annotation_advice import merge_annotation
                return merge_annotation(results.get(key, {}))
            return results.get(key, {}).get("artifacts") or {}
        return {}

    notes = []
    if any(context.step_status(k) == "failed" for k in set(results) | set(
            getattr(context, "plugin_data", {}).get("analysis_attempts", {}))):
        notes.append(_tr("A retry failed; saved outputs may be older. Resolve the failure first.",
                         "最近有步骤失败，已保存的结果可能来自上一轮。请先处理失败步骤。"))
    qc = evidence("s02_ambient")
    if "n_flagged" not in qc:
        qc = evidence("s02_qc")
    filt, doublets = evidence("s04_filter"), evidence("s03_doublets")
    if "n_flagged" in qc and "n_cells_before" in qc:
        flagged, total = int(qc["n_flagged"]), int(qc["n_cells_before"])
        notes.append(_tr(f"QC flagged {flagged:,}/{total:,}; a preview does not remove cells.",
                         f"质控标记 {flagged:,}/{total:,} 个细胞，预览本身不会删除细胞。"))
        reasons = qc.get("qc_reason_counts") or {}
        if flagged and reasons:
            counts = int(reasons.get("total_counts", 0))
            genes = int(reasons.get("n_genes_by_counts", 0))
            mt = int(reasons.get("pct_counts_mt", 0))
            notes.append(_tr(f"Overlapping flags: counts {counts:,}, genes {genes:,}, MT% {mt:,}. Compare sample thresholds before changing limits.",
                             f"触发项可重叠：总计数 {counts:,}，基因数 {genes:,}，线粒体比例 {mt:,}。调整前先对照各样本阈值。"))
        if qc.get("qc_zero_mt_libraries"):
            n = int(qc["qc_zero_mt_libraries"])
            notes.append(_tr(f"{n} libraries had no MT counts. Check feature coverage before interpreting zero MT%.",
                             f"{n} 个文库的线粒体计数全为零，请检查基因覆盖，不能据此判断质量良好。"))
        elif qc.get("qc_mt_available") is False:
            notes.append(_tr("MT% unavailable, not zero. Verify species and gene identifiers.",
                             "线粒体比例不可用，不是零。请核对物种和基因编号。"))
        if qc.get("qc_reference_cells") is not None and int(qc["qc_reference_cells"]) < total:
            labeled = int(qc["qc_reference_cells"])
            notes.append(_tr(f"Pre-QC labels cover {labeled:,}/{total:,} cells. Check missing IDs before interpreting retention.",
                             f"质控前参考标签覆盖 {labeled:,}/{total:,} 个细胞。请先检查缺失的编号，再解释保留率。"))
        if qc.get("qc_retention_gap_pp") is not None:
            gap = float(qc["qc_retention_gap_pp"])
            notes.append(_tr(f"Largest within-sample QC gap: {gap:g} percentage points across reference groups of 20+ cells. Check coverage and depth; this alone does not prove bias.",
                             f"样本内参考类型的质控通过率最大相差 {gap:g} 个百分点（每类至少 20 个）。请对照测序深度和标记覆盖，差距本身不能证明偏倚。"))
        if qc.get("qc_fixed_gap_pp") is not None and qc.get("qc_method") != "manual":
            fixed = float(qc["qc_fixed_gap_pp"])
            notes.append(_tr(f"With fixed limits alone, the largest gap was {fixed:g} pp. Compare exclusions within the same sample and type before changing MAD.",
                             f"仅用固定界限时最大差距为 {fixed:g} 个百分点。调整 MAD 前，请在表格中核对同一样本、同一类型的排除来源。"))
        if qc.get("qc_boundary_review"):
            n = int(qc["qc_boundary_review"])
            notes.append(_tr(f"Scaled MAD retained {n:,} borderline cells. Compare depth and mitochondrial fraction by sample.",
                             f"缩放 MAD 保留了 {n:,} 个边界细胞，请分样本比较测序深度与线粒体比例。"))
        if qc.get("qc_rna_review"):
            n = int(qc["qc_rna_review"])
            notes.append(_tr(f"{n:,} high-RNA outliers passed QC. Check doublets and retention by sample and type.",
                             f"{n:,} 个高 RNA 离群细胞通过质控。请检查双细胞，并分样本、分类型核对保留率。"))
        if qc.get("qc_adaptive_only"):
            n = int(qc["qc_adaptive_only"])
            notes.append(_tr(f"Adaptive QC flagged {n:,} extra cells. Compare fixed limits before interpreting missing populations.",
                             f"自适应质控额外标记 {n:,} 个细胞。解释缺失群体前，请用固定阈值对照。"))
            if qc.get("qc_retention_gap_pp") is None:
                notes.append(_tr("Type-specific loss cannot be inferred from surviving cells. Check independent labels before QC.",
                                 "不能从留存细胞反推各类型损失，请用质控前的独立标签核对。"))
    notes.extend(selection_notes(qc))
    notes.extend(selection_notes(filt))
    if "n_after" in filt:
        left = int(filt["n_after"])
        notes.append(_tr(f"Filter retained {left:,} cells. Check the exclusion log.", f"过滤实际保留 {left:,} 个细胞，可核对逐细胞排除记录。"))
    untested = max(0, int(doublets.get("untested_cells", 0)) - int(doublets.get("qc_excluded", 0)))
    if filt.get("graph_guard_status") in ("blocked", "unavailable"):
        notes.append(_tr("The graph check did not approve any changes. The default filter was used.",
                         "建图复核未批准改动，仍采用默认过滤。"))
    elif filt.get("boundary_version") in ("boundary-v1", "boundary-v2"):
        notes.append(_tr("Experimental retest: compare retention by type and doublet evidence by library on a separate branch.",
                         "已用试验性复测。请在独立分支按细胞类型对比保留率、按文库检查双细胞证据。"))
    if qc.get("qc_mt_kept"):
        n = int(qc["qc_mt_kept"])
        notes.append(_tr(f"Skewed MT%: inspect the {n:,} cells retained by upper-tail review for stress.",
                         f"线粒体比例分布偏斜，请检查上侧复核保留的 {n:,} 个细胞是否存在应激。"))
    elif qc.get("qc_mt_candidates"):
        n = int(qc["qc_mt_candidates"])
        notes.append(_tr(f"{n:,} exclusions qualify for MT review. Compare on a branch and recheck doublet thresholds.",
                         f"{n:,} 个待排除细胞可做线粒体复核。建议在分支中比较并重新检查双细胞阈值。"))
    if qc.get("qc_low_rna_kept"):
        n = int(qc["qc_low_rna_kept"])
        notes.append(_tr(f"QC retained {n:,} low-RNA cells below a default floor. Review their markers and complexity.",
                         f"质控保留了 {n:,} 个低于默认下限的低 RNA 细胞，请核对标记与复杂度。"))
    if doublets.get("low_coverage_libraries"):
        n = int(doublets["low_coverage_libraries"])
        notes.append(_tr(f"Possible missed doublets in {n} libraries. Check simulated scores and review candidates. Do not treat the expected rate as a removal target.",
                         f"{n} 个文库可能漏检双细胞。请对照模拟分数复核候选，不要按预期比例凑数删除。"))
    if doublets.get("threshold_review_libraries"):
        n = int(doublets["threshold_review_libraries"])
        notes.append(_tr(f"Review {n} doublet thresholds: unusually few simulated or many observed scores exceed the cutoff. Inspect per-library distributions before filtering.",
                         f"{n} 个文库的双细胞阈值可疑，模拟超阈值过少或实测超阈值过多。过滤前请逐文库对照分数分布。"))
    if (untested and filt.get("n_after") == data.n_obs and "doublet_status" in data.obs
            and data.obs["doublet_status"].astype("string").eq("tested").fillna(False).all()):
        untested = 0
    if untested or filt.get("filter_doublets") is False or (filt and not doublets):
        notes.append(_tr("Doublet filtering was incomplete or disabled. Retained cells are not verified singlets.",
                         "双细胞检测不完整或未启用过滤，保留细胞不等于已证实的单细胞。"))
    elif doublets.get("tested_cells") and "total_doublets" in doublets:
        tested, called = int(doublets["tested_cells"]), int(doublets["total_doublets"])
        if doublets.get("doublet_recovered"):
            n = int(doublets["doublet_recovered"])
            notes.append(_tr(f"Flagged {called:,}/{tested:,}, including {n:,} joint calls. Review these before filtering.",
                             f"{tested:,} 个受检细胞中标记 {called:,} 个，含 {n:,} 个联合判定，请在过滤前复核。"))
        else:
            notes.append(_tr(f"Scrublet flagged {called:,}/{tested:,} tested cells. Negative calls do not prove singlets.",
                             f"Scrublet 在 {tested:,} 个受检细胞中标记 {called:,} 个。阴性不等于确认是单细胞。"))
    if doublets.get("mix_recovered"):
        n = int(doublets["mix_recovered"])
        notes.append(_tr(f"{n:,} joint calls depended on mixture fitting. These are kept by default. Review before removing.",
                         f"{n:,} 个联合判定依赖表达谱混合拟合，默认保留。请先核对再决定是否移除。"))
    if doublets.get("doublet_candidates"):
        n = int(doublets["doublet_candidates"])
        removed = int(filt.get("excluded_candidates", 0))
        notes.append(_tr(f"Secondary review: {n:,} extra candidates, {removed:,} removed as candidates. Check high-RNA singlets.",
                         f"二次复核另有 {n:,} 个候选，其中按候选规则移除 {removed:,} 个。请核对高 RNA 单细胞。"))
    ann = evidence("s10_annotation")
    if "reliability" in ann:
        from .annotation_advice import advice
        if alert := advice(ann, _tr):
            notes.append(" ".join(alert))
    if ann.get("bridge_updates"):
        n = int(ann["bridge_updates"])
        notes.append(_tr(f"Cross-tissue evidence added {n:,} DC2 calls. Check by donor against monocyte and macrophage markers.",
                         f"跨组织证据补注 {n:,} 个 DC2。请按供体对照单核和巨噬细胞标记。"))
    states = ann.get("state_counts") or {}
    if states:
        check = sum(int(states.get(key, 0)) for key in ("uncertain", "discordant", "insufficient"))
        if check:
            notes.append(_tr(
                f"Blood mapping left {check:,} DC2 calls unresolved. Check tissue markers by donor; stability under gene omission is not accuracy.",
                f"血液映射仍有 {check:,} 个 DC2 需复核。请按供体检查组织标记，去除部分基因后的稳定性不代表准确率。"))
    if ann.get("atlas_updates"):
        n = int(ann["atlas_updates"])
        notes.append(_tr(f"Atlas agreement added {n:,} DC2 labels. Check these cells by donor and tissue; rank margins are not probabilities.",
                         f"图谱支持补注 {n:,} 个 DC2。请按供体和组织核对，秩相似度差值不是概率。"))
    audit = ann.get("dc2_audit_counts")
    if ann.get("dc2_audit_missing"):
        notes.append(_tr("Missing panel genes prevented independent DC2 review. Check feature IDs and filtering.",
                         "缺少所需基因，无法独立复核 DC2。请检查基因编号及过滤条件。"))
    elif audit and any(audit.values()):
        conflicts, leads = int(audit["conflict"]), int(audit["candidate"])
        unclear = int(audit["ambiguous"]) + int(audit["insufficient"])
        notes.append(_tr(
            f"Independent DC2 review: {conflicts:,} conflicts, {unclear:,} unclear and {leads:,} extra leads. Labels unchanged. Check tissue and donor; tail ranks are not probabilities of identity.",
            f"独立 DC2 复核：冲突 {conflicts:,} 个，不确定 {unclear:,} 个，另有 {leads:,} 个候选。未改标签。请按组织和供体核对，尾部占比不是身份概率。"))
    if ann.get("dc2_consensus_updates"):
        n = int(ann["dc2_consensus_updates"])
        notes.append(_tr(f"Consensus added {n:,} DC2 labels. Check conflicting myeloid markers by sample.",
                         f"参考一致性复核补充 {n:,} 个 DC2 标签，请逐样本核对髓系标记冲突。"))
    if ann.get("sorted_conflicts"):
        n = int(ann["sorted_conflicts"])
        notes.append(_tr(f"Sorted reference disagrees on {n:,} DC2 calls. Labels kept. Compare monocyte and macrophage markers by donor.",
                         f"分选参考与 {n:,} 个 DC2 判断冲突，已保留原判。请分供体核对单核和巨噬细胞标记。"))
    if (ann.get("stable_version") == "stable-mt-v1"
            and all(type(ann.get(k)) is int for k in ("stable_suggested", "stable_tagged", "stable_conflicts"))):
        total, tagged, conflicts = (int(ann[k]) for k in ("stable_suggested", "stable_tagged", "stable_conflicts"))
        notes.append(_tr(
            f"Of {total:,} RNA suggestions for excluded cells, {tagged:,} have singlet tags and {conflicts:,} have doublet tags. Compare the sensitivity table by library. Tags do not establish cell type. No cells were restored.",
            f"排除细胞中有 {total:,} 个 RNA 提示，其中 {tagged:,} 个带单细胞标签，{conflicts:,} 个带双细胞标签。请分文库比较敏感性表。标签不能证明细胞类型，未实际补回细胞。"))
    if ann.get("graph_version") == "graph-consensus-v1":
        n = int(ann.get("graph_low", 0))
        notes.append(_tr(f"{n:,} cells have low graph support. Compare conflicting markers and independent tags by donor. Support is not accuracy.",
                         f"{n:,} 个细胞的跨图证据较弱。请按供体对照冲突标记和独立标签。支持程度不是正确率。"))
    elif ann.get("partition_version") == "partition-review-v1":
        notes.append(_tr("Five related partitions are not independent validation. Inspect competing markers and Unknown separately.",
                         "五次分群不是独立验证。请分别检查标记冲突和未分配细胞。"))
    if "unassigned_cells" in ann:
        n = int(ann["unassigned_cells"])
        uncertain = sum(int(ann.get("lineage_" + k, 0)) for k in ("conflict", "isolated", "limited_panel"))
        notes.append(_tr(f"Annotation: {n:,} unassigned. Weak or competing evidence can obscure rare types. Check markers by donor.",
                         f"注释：{n:,} 个未分配。信号弱或多类标记重叠可能掩盖稀有类型，请按供体核对标记。"))
        if uncertain:
            notes.append(_tr(f"{uncertain:,} uncertain lineage calls retained. Check the lineage review table.",
                             f"{uncertain:,} 个谱系证据不确定、保留原判。请查看逐细胞复核表。"))
    summary, issues = design_review(getattr(data, "obs", None), settings.get("s13_deg"),
                                    settings.get("s07_batch", {}).get("batch_key", "sample"))
    design = ([summary] if summary else []) + issues
    if design_notes is not None:
        design_notes.extend(design)
    return notes + design
