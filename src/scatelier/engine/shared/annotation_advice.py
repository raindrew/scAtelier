"""Local annotation warnings from reconciled counts, never free text or cell IDs."""

from numbers import Integral, Real

from . import annotation_reliability as review, myeloid_state as axis


def valid(n):
    return isinstance(n, Integral) and not isinstance(n, bool) and 0 <= n < 10**12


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
    return (unknown == comp.get("Unknown", 0) and sum(comp.values()) > 0
            and gate <= min(paired, disagreed, comp.get("Monocytes", 0))
            and paired <= n and low + shift + gate <= n
            and n + scope + revised <= min(endpoints, scored)
            and scored - n - scope - revised <= unresolved
            and uncertain + disagreed + revised <= scored
            and scored + conflict + insufficient <= endpoints + unresolved)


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
    if not (flagged or missing or conflict or disagreements or small or scope or sub):
        return None
    findings, actions = [], []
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
        findings.append(tr(f"Weak immune evidence: support withheld for {scope:,} additional cells.",
                           f"免疫证据弱，另有 {scope:,} 个细胞暂不评分。"))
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
