"""Local annotation warnings from reconciled counts, never free text or cell IDs."""

from numbers import Integral, Real

from . import annotation_reliability as review, myeloid_state as axis


def valid(n):
    return isinstance(n, Integral) and not isinstance(n, bool) and 0 <= n < 10**12


def _valid_samples(info, total):
    from .sample_reliability import MIN_CELLS, MIN_DONORS, VERSION

    structural, withheld = info.get("structural"), info.get("structural_withheld")
    if (not valid(structural) or not valid(withheld) or structural + info["assessed"] > total
            or withheld > min(structural, info["scope"])):
        return False
    samples = info["sample_review"]
    if not isinstance(samples, dict) or samples.get("version") != VERSION:
        return False
    counts = [samples.get(k) for k in ("samples", "mixed", "compared", "gaps", "ungrouped")]
    if not all(map(valid, counts)):
        return False
    n, mixed, compared, gaps, ungrouped = counts
    comparable = info.get("comparison", {}).get("n", 0)
    outside = samples.get("outside")
    mono, macro = samples.get("monocytes"), samples.get("macrophages")
    if (not all(map(valid, (outside, mono, macro))) or mono + macro + outside != comparable
            or outside > comparable - info.get("comparison", {}).get("matches", 0)
            or not gaps <= compared <= n <= total - ungrouped or bool(n) != bool(total - ungrouped) or mixed > n
            or mixed * MIN_CELLS > min(structural, total - ungrouped)
            or compared * MIN_CELLS > min(comparable, total - ungrouped)):
        return False
    if "holdout" not in samples:
        return True
    test = samples["holdout"]
    if not isinstance(test, dict):
        return False
    fields = ("donors", "cells", "trained", "switched", "adjusted", "improved", "worse")
    if not all(valid(test.get(k)) for k in fields):
        return False
    return (min(mono, macro) >= MIN_CELLS
            and MIN_DONORS <= test["donors"] and test["donors"] * MIN_CELLS <= test["cells"] <= comparable - outside
            and 1 <= test["trained"] <= test["donors"]
            and max(test["switched"], test["adjusted"]) <= test["trained"]
            and test["improved"] + test["worse"] <= min(test["switched"] + test["adjusted"], test["trained"])
            and all(isinstance(v, Real) and not isinstance(v, bool) and 0 <= v <= 1
                    for v in (test.get("original"), test.get("candidate"))))


def merge_annotation(record):
    """Never silently replace the saved audit with a second version from metrics."""
    items = record.get("artifacts") or {}
    metrics = record.get("metrics") or {}
    if not isinstance(items, dict) or not isinstance(metrics, dict):
        return {"reliability": None}
    data = {**items, **metrics}
    if "reliability" in data:
        keys = {"method", "composition", "unassigned_cells", "input_shape", "output_shape",
                "n_cell_types", "reliability", "label_comparison"}
        for key in items.keys() & metrics.keys():
            if (key in keys or str(key).startswith("axis_")) and items[key] != metrics[key]:
                data["reliability"] = None
                break
        # True equals 1 in Python. Validate the original types in *both* copies.
        if not verify({**metrics, **items}):
            data["reliability"] = None
    return data


def _valid_embedding(fit, composition):
    from . import embedding_atlas as atlas, scimilarity
    if (not isinstance(fit, dict) or fit.get("version") != atlas.VERSION or fit.get("sha256") != atlas.SHA256
            or fit.get("encoder") != scimilarity.ENCODER or fit.get("revision") != scimilarity.REVISION):
        return False
    actions = ("agree", "conflict", "switch", "provisional")
    if not all(valid(fit.get(k)) for k in (*atlas.STATES, *actions, "features", "structural")):
        return False
    total = sum(composition.values())
    detail = fit.get("by_label")
    if (not isinstance(detail, dict) or set(detail) != set(review.ENDPOINTS)
            or any(not valid(n) or n > composition.get(k, 0) for k, n in detail.items())):
        return False
    others = total - sum(composition.get(k, 0) for k in review.ENDPOINTS)
    limited = total if fit["features"] < atlas.MIN_PANEL else 0
    if "panels" in fit:
        panels = fit["panels"]
        if (not isinstance(panels, dict) or not panels
                or any(not isinstance(p, dict) or not valid(p.get("cells")) or not p["cells"]
                       or not valid(p.get("features")) or p["features"] > scimilarity.WIDTH
                       for p in panels.values())
                or sum(p["cells"] for p in panels.values()) != total
                or min(p["features"] for p in panels.values()) != fit["features"]):
            return False
        limited = sum(p["cells"] for p in panels.values() if p["features"] < atlas.MIN_PANEL)
    rules = ("min_panel", "min_detected", "min_fraction", "min_similarity", "min_other", "min_gap")
    return (all(fit.get(k) == getattr(atlas, k.upper()) for k in rules)
            and fit["features"] <= scimilarity.WIDTH
            and fit["panel"] == limited
            and sum(fit[k] for k in atlas.STATES) == total
            and sum(fit[k] for k in actions) == fit["matched"]
            and fit["switch"] + fit["provisional"] <= sum(detail.values()) <= fit["matched"]
            and fit["matched"] - sum(detail.values()) <= others
            and fit["structural"] <= fit["conflict"])


def verify(record):
    info = record.get("reliability")
    comp = record.get("composition")
    if (not isinstance(info, dict) or not isinstance(comp, dict) or not comp
            or record.get("method") != "immune_transfer" or record.get("axis_version") != axis.VERSION
            or record.get("axis_sha256") != axis.SHA256 or info.get("version") != review.VERSION
            or info.get("sha256") != review.SHA256):
        return False
    fields = ("axis_scored", "axis_revised", "axis_uncertain", "axis_disagreed", "axis_conflict",
              "axis_insufficient", "unassigned_cells")
    values = [record.get(k) for k in fields]
    counts = [info.get(k) for k in ("assessed", "paired", "low", "shift", "gate", "scope")]
    if not all(map(valid, [*values, *counts, *comp.values()])):
        return False
    scored, revised, uncertain, disagreed, conflict, insufficient, unknown = values
    limited = 0
    if "granulocyte_reference" in info:
        from . import granulocyte_reference as ref
        model = info["granulocyte_reference"]
        screen = info.get("lineage")
        if (not isinstance(screen, dict) or not isinstance(model, dict) or model.get("version") != ref.VERSION
                or model.get("sha256") != ref.SHA256
                or not all(valid(model.get(k)) for k in ("scored", "revised", "withheld", "limited"))
                or not all(valid(screen.get(k)) for k in ("granulocytes", "withheld"))
                or not model["limited"] <= model["revised"] <= model["scored"] <= sum(comp.values())
                or model["revised"] > screen["granulocytes"] or model["withheld"] > screen["withheld"]):
            return False
        limited = model["limited"]
    if "lineage" in info:
        from . import lineage_scope
        if not lineage_scope.valid(info["lineage"], comp, record.get("transfer_rejected"), limited):
            return False
    n, paired, low, shift, gate, scope = counts
    if "comparison" in info:
        from .label_agreement import agreement_note
        sub = info["comparison"]
        if not isinstance(sub, dict) or not agreement_note(record, lambda en, zh: en):
            return False
        ref = record["label_comparison"]
        size, matches, expected = (sub.get(k) for k in ("n", "matches", "expected"))
        if (not valid(size) or not valid(matches) or not isinstance(expected, Real)
                or isinstance(expected, bool) or not 0 <= expected <= size <= min(n, ref["assigned"])
                or matches > min(size, ref["matched"]) or size - matches > ref["assigned"] - ref["matched"]):
            return False
    if "n_cell_types" in record and (not valid(record["n_cell_types"]) or
            record["n_cell_types"] != sum(k != "Unknown" and v > 0 for k, v in comp.items())):
        return False
    for k in ("input_shape", "output_shape"):
        if k in record:
            shape = record[k]
            if (not isinstance(shape, (list, tuple)) or len(shape) != 2
                    or not valid(shape[0]) or shape[0] != sum(comp.values())):
                return False
    endpoints = sum(comp.get(k, 0) for k in review.ENDPOINTS)
    unresolved = sum(comp.get(k, 0) for k in axis.AMBIGUOUS)
    switches = provisional = 0
    if "embedding" in info:
        if not _valid_embedding(info["embedding"], comp):
            return False
        switches = info["embedding"]["switch"]
        provisional = info["embedding"]["provisional"]
        if switches + provisional > endpoints:
            return False
    if "consensus" in info:
        from . import myeloid_consensus as model
        check = info["consensus"]
        if (not isinstance(check, dict) or check.get("version") != model.VERSION
                or check.get("sha256") != model.SHA256
                or not all(valid(check.get(k)) for k in (*review.ENDPOINTS, "evaluated", "recovered"))):
            return False
        flips = sum(check[k] for k in review.ENDPOINTS)
        changes = flips + check["recovered"]
        if (any(check[k] > comp.get(k, 0) for k in review.ENDPOINTS)
                or changes > revised or not changes <= check["evaluated"] <= changes + min(disagreed, n + switches)):
            return False
    return (unknown == comp.get("Unknown", 0) and sum(comp.values()) > 0
            and ("sample_review" not in info or _valid_samples(info, sum(comp.values())))
            and gate <= min(paired, disagreed, comp.get("Monocytes", 0))
            and paired <= n and low + shift + gate <= n
            and n + scope + revised + switches <= min(endpoints - provisional, scored)
            and scored - n - scope - revised - switches <= unresolved
            and uncertain + disagreed + revised <= scored
            and scored + conflict + insufficient <= endpoints + unresolved)


def sample_note(info, tr):
    """Use only verified summaries. Never quote donor or sample IDs."""
    samples = info.get("sample_review")
    if not samples:
        return ""
    lines = []
    mixed, n = samples["mixed"], samples["samples"]
    if mixed:
        lines.append(tr(f"Possible mixed tissue in {mixed:,}/{n:,} samples. Check immune selection first.",
                        f"{mixed:,}/{n:,} 个样本可能混有非免疫细胞，请先核对免疫细胞范围。"))
    elif not n and info["structural"] >= 20:
        count = info["structural"]
        lines.append(tr(f"Structural RNA dominates in {count:,} cells. Check sample metadata and tissue composition.",
                        f"{count:,} 个细胞的结构细胞信号较强。请核查样本信息和组织组成。"))
    if n and samples["ungrouped"]:
        missing = samples["ungrouped"]
        lines.append(tr(f"{missing:,} cells lack a sample ID and are outside the sample table.",
                        f"{missing:,} 个细胞缺少样本编号，未计入分样本表。"))
    if samples["outside"]:
        outside = samples["outside"]
        lines.append(tr(f"{outside:,} reference labels are outside the two expected names. Check the vocabulary "
                        "and immune subset. These remain in exact agreement but not donor calibration.",
                        f"{outside:,} 个参考标签不属于预期的两个类别名，请核对命名和免疫细胞范围。"
                        "这些细胞计入同名一致率，不用于供体校准。"))
    mono, macro = samples["monocytes"], samples["macrophages"]
    if bool(mono) != bool(macro):
        lines.append(tr(f"Comparable references: {mono:,} monocytes, {macro:,} macrophages. "
                        "One class is missing; agreement cannot establish two-class accuracy.",
                        f"可比参考中单核细胞 {mono:,} 个，巨噬细胞 {macro:,} 个。"
                        "仅覆盖一类，不能据此判断两类细胞的区分准确率。"))
    if samples["gaps"]:
        gaps, compared = samples["gaps"], samples["compared"]
        lines.append(tr(f"Support differs from agreement by at least 10 points in {gaps:,}/{compared:,} "
                        "samples with at least 20 comparisons.",
                        f"在至少有 20 个可比细胞的样本中，{gaps:,}/{compared:,} 个样本的支持度"
                        "与一致率相差至少 10 个百分点。"))
    if test := samples.get("holdout"):
        donors, cells, better, worse = (test[k] for k in ("donors", "cells", "improved", "worse"))
        old, new = test["original"], test["candidate"]
        lines.append(tr(
            f"Donor holdout ({donors:,} donors, {cells:,} cells): mean Brier loss {old:.4f} vs {new:.4f} "
            f"for the candidate (lower is better); {better:,} improved, {worse:,} worsened. "
            "Audit only; no scores replaced.",
            f"逐供体留出（{donors:,} 名供体、{cells:,} 个细胞）：原综合分与候选分的供体等权 Brier 误差"
            f"分别为 {old:.4f}、{new:.4f}（越低越好），{better:,} 名改善、{worse:,} 名变差。仅供核对，未替换分数。"))
    elif info.get("comparison", {}).get("n"):
        lines.append(tr("No donor holdout. Check donor IDs and coverage of both reference classes.",
                        "未进行供体留出验证，请核对供体编号及两类参考的覆盖情况。"))
    return " ".join(lines)


def advice(record, tr):
    """Finding, limitation and next action, or no alert for older projects."""
    if "reliability" not in record:
        return None
    if not verify(record):
        return (tr("Annotation evidence does not reconcile.", "注释证据不一致。"),
                tr("No reliability counts shown.", "不展示可靠性计数。"),
                tr("Verify the saved annotation run and cell totals.", "请核对注释运行记录和细胞总数。"))
    info = record["reliability"]
    n, paired, low, shift, gate = (info[k] for k in ("assessed", "paired", "low", "shift", "gate"))
    missing = record["axis_insufficient"]
    conflict = record["axis_conflict"]
    flagged = low + shift + gate
    disagreements = record["axis_disagreed"]
    small = 0 < n < 20
    scope = info["scope"]
    sub = info.get("comparison")
    note = sample_note(info, tr)
    consensus = info.get("consensus", {})
    mono, macro = (consensus.get(k, 0) for k in review.ENDPOINTS)
    recovered = consensus.get("recovered", 0)
    fit = info.get("embedding")
    screen = info.get("lineage")
    model = info.get("granulocyte_reference")
    unscored = sum(record["composition"].values()) - model["scored"] if model else 0
    limited = sum(record["composition"].values()) - screen["supported"] if screen else 0
    signal = screen and (limited or screen["withheld"] or screen["granulocytes"] or screen["protected"]
                         or screen["review"] or screen["sparse"])
    if not (flagged or missing or conflict or disagreements or small or scope or sub or note or mono or macro
            or recovered or fit or signal or unscored):
        return None
    findings, actions = [note] if note else [], []
    if model and (model["revised"] or unscored):
        findings.append(tr(
            f"Low-RNA reference: {model['revised']:,} of the granulocyte updates; {unscored:,} cells lacked "
            "sufficient coverage to score. RNA support is not accuracy.",
            f"粒细胞改判中 {model['revised']:,} 个来自低 RNA 参考；{unscored:,} 个细胞面板不足，未评分。"
            "RNA 支持度不是准确率。"))
        if unscored and not limited:
            actions.append(tr("Check the reference gene list by library before comparing calls.",
                              "比较标签前，先按文库核对参考基因清单。"))
    if signal:
        gran, withheld = screen["granulocytes"], screen["withheld"]
        findings.append(tr(f"Lineage review: {gran:,} granulocyte assignments, {withheld:,} immune calls "
                           f"withheld and {limited:,} cells with limited panels.",
                           f"谱系复核：{gran:,} 个判为粒细胞，{withheld:,} 个暂不采用免疫标签，"
                           f"{limited:,} 个细胞的检查面板覆盖有限。"))
        if screen["review"] or screen["sparse"]:
            findings.append(tr(
                f"{screen['review']:,} granulocyte signals need review; {screen['sparse']:,} monocyte or "
                "macrophage calls lack distinguishing RNA. Neither flag establishes identity.",
                f"{screen['review']:,} 个粒细胞信号待核对，{screen['sparse']:,} 个单核或巨噬细胞标签缺少区分标记。"
                "这些提示不能确定细胞身份。"))
        if gran or screen["review"] or screen["sparse"]:
            actions.append(tr("Compare FCGR3B/CXCR2 with CD14/CSF1R and check paired CD66b and CD14 where available.",
                              "对照 FCGR3B、CXCR2 与 CD14、CSF1R，有配对蛋白时核对 CD66b 和 CD14。"))
        if withheld or screen["protected"]:
            actions.append(tr("Check structural and immune markers together; mixed signals can also reflect doublets.",
                              "同时核对结构细胞和免疫标记，混合信号也可能来自双细胞。"))
        if limited:
            actions.append(tr("Compare probe lists by library. A missing target is not negative expression evidence.",
                              "按文库对照探针清单。未测到的靶点不能作为不表达的证据。"))
    if fit:
        total = sum(record["composition"].values())
        findings.append(tr(
            f"SCimilarity: {fit['matched']:,}/{total:,} atlas matches; {fit['conflict']:,} conflicts kept, "
            f"{fit['switch']:,} switches and {fit['provisional']:,} provisional labels.",
            f"SCimilarity：图谱匹配 {fit['matched']:,}/{total:,}，{fit['conflict']:,} 个分歧保留原判，"
            f"改判 {fit['switch']:,} 个，暂定补注 {fit['provisional']:,} 个。"))
        if fit["matched"] * 2 < total:
            findings.append(tr("Limited fit. Do not generalize from the matched subset.",
                               "图谱适用性有限，不能从匹配子集推断整体。"))
        from .embedding_atlas import limited_labels
        limited = list(limited_labels(fit, record["composition"]))
        for label, matched, size in limited:
            zh = "单核细胞" if label == "Monocytes" else "巨噬细胞"
            findings.append(tr(f"Low atlas coverage among predicted {label}: {matched:,}/{size:,}.",
                               f"预测为{zh}的细胞中，仅 {matched:,}/{size:,} 个通过图谱适用性检查。"))
        if limited:
            actions.append(tr("Check unmatched myeloid calls for granulocyte markers and compare by library. "
                              "Low coverage alone is not a reason to discard cells.",
                              "在未匹配的髓系细胞中检查粒细胞标记，分文库对比。不要仅凭图谱覆盖低删除细胞。"))
        if fit["panel"] or fit["shallow"]:
            actions.append(tr("Check gene symbols, probe coverage and RNA depth, especially in fixed samples.",
                              "请核对基因符号、探针覆盖和 RNA 深度，尤其是固定组织。"))
        actions.append(tr("Inspect competing atlas classes and verify changed calls by sample with matched protein.",
                          "对照图谱候选与原判，分样本用配对蛋白验证调整后的标签。"))
    if mono or macro or recovered:
        findings.append(tr(f"Cross-tissue review changed {mono:,} calls to monocytes and {macro:,} to macrophages.",
                           f"跨组织复核改判为单核细胞 {mono:,} 个、巨噬细胞 {macro:,} 个。"))
        if recovered:
            findings.append(tr(f"Separately, {recovered:,} previously unassigned cells received provisional labels.",
                               f"另有 {recovered:,} 个原未分配细胞获得暂定标签，请单独复核。"))
        actions.append(tr("Compare the original calls with matched protein evidence. The RNA models share input; "
                          "old support scores do not apply to changed calls.",
                          "请在逐细胞表对照原判和配对蛋白。多个模型共用同一份 RNA，原支持度不适用于改判后的标签。"))
    if note and info["sample_review"]["samples"]:
        actions.append(tr("Compare coverage and RNA depth in Sample review.", "在分样本复核表对照覆盖情况，并检查测序深度。"))
    if sub:
        size, matches, expected = (sub[k] for k in ("n", "matches", "expected"))
        if size:
            findings.append(tr(f"On the same {size:,} cells: mean pooled support {expected/size:.1%}, "
                               f"exact reference agreement {matches/size:.1%}.",
                               f"同一批 {size:,} 个细胞：平均综合支持度 {expected/size:.1%}，"
                               f"与参考标签同名的比例 {matches/size:.1%}。"))
            if abs(expected - matches) >= .10 * size:
                findings.append(tr("Large support gap.", "支持度与参考一致率差距较大。"))
            if size < 20:
                findings.append(tr("Small comparison set.", "可比细胞较少。"))
        else:
            findings.append(tr("No comparable cells with pooled support.", "没有可对照综合支持度的细胞。"))
        actions.append(tr("Verify names, independence and coverage by tissue and donor before trusting scores.",
                          "请按组织和供体核查标签命名、独立性和覆盖率，再判断能否采信分数。"))
    if scope:
        findings.append(tr(f"Weak or conflicting immune evidence: support withheld for {scope:,} cells.",
                           f"免疫证据弱或有冲突，{scope:,} 个细胞暂不评分。"))
        actions.append(tr("Verify the human immune subset first (PTPRC, LST1, TYROBP or matched CD45). "
                          "Low RNA depth can also weaken these signals.",
                          "请先核对人免疫细胞范围（PTPRC、LST1、TYROBP 或配对 CD45），低测序深度也会削弱信号。"))
    if flagged:
        findings.append(tr(f"Review {flagged:,}/{n:,} assessed myeloid labels: {low:,} low support, "
                           f"{shift:,} tissue-sensitive, {gate:,} sorted contrasts.",
                           f"髓系标签中 {flagged:,}/{n:,} 个已评估细胞需复核：低支持 {low:,} 个，"
                           f"对参考组织敏感 {shift:,} 个，分选对照分歧 {gate:,} 个。"))
    if shift:
        actions.append(tr("Compare within donor and tissue, not only pooled cells.",
                          "按供体和组织分别比较，不要只看合并结果。"))
    if gate:
        actions.append(tr("Check matched CD163/CD206 protein and CD14/CCR2. A sorted RNA contrast "
                          "is not a protein measurement in this sample.",
                          "核对配对的 CD163、CD206 蛋白及 CD14、CCR2。分选 RNA 对照不是本样本的蛋白实测值。"))
    if low:
        actions.append(tr("Compare FCN1/VCAN with C1QA/APOE in individual cells and verify independent labels.",
                          "逐细胞对照 FCN1、VCAN 与 C1QA、APOE，并核查独立标签。"))
    if small:
        findings.append(tr(f"Only {n:,} retained labels assessed.", f"仅评估了 {n:,} 个保留的标签。"))
        actions.append(tr("Check coverage in additional samples before generalizing.",
                          "先在更多样本中核查覆盖情况，避免外推。"))
    if disagreements:
        findings.append(tr(f"RNA disagreements: {disagreements:,} (may overlap review flags).",
                           f"RNA 倾向分歧 {disagreements:,} 个，可能与复核提示重叠。"))
        if not (low or gate):
            actions.append(tr("Compare against independently measured protein labels.",
                              "请对照独立实测的蛋白标签。"))
    if conflict:
        findings.append(tr(f"Separate DC conflicts: {conflict:,}.", f"另有树突证据冲突 {conflict:,} 个。"))
        actions.append(tr("Check CD1C and FCER1A alongside monocyte markers.", "结合单核标记检查 CD1C 和 FCER1A。"))
    if missing:
        findings.append(tr(f"Insufficient RNA evidence: {missing:,}.", f"RNA 证据不足 {missing:,} 个。"))
        actions.append(tr("Check gene symbols and detected genes per cell.", "核对基因符号及逐细胞检出数。"))
    if paired < n:
        findings.append(tr(f"Sorted contrast available: {paired:,}/{n:,}.", f"可比较分选对照：{paired:,}/{n:,}。"))
    return (" ".join(findings),
            tr("Reference support is not accuracy. Do not remove or relabel cells on this alone.",
               "参考支持度不是准确率，不能仅凭提示删除或改判细胞。"),
            " ".join(actions))
