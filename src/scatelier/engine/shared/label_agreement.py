"""Post-call comparison only. A metadata column cannot certify its own independence."""

from numbers import Integral

import pandas as pd

from .samples import REFERENCE_COLUMNS, missing_labels

LEVELS = ("high", "moderate", "low")


def comparable(labels):
    return ~missing_labels(labels) & labels.astype("string").str.strip().str.casefold().ne("excluded")


def score_labels(reference, predictions):
    """Exact harmonized names, never a fitted mapping or a positional join."""
    if (not reference.index.is_unique or reference.index.hasnans or not predictions.index.is_unique
            or predictions.index.hasnans or len(reference.index.symmetric_difference(predictions.index))):
        raise ValueError("Expected the same unique cell IDs for reference and predictions.")
    labels = reference.astype("string").str.strip()
    calls = predictions.reindex(labels.index).astype("string").str.strip()
    eligible = comparable(labels)
    assigned = eligible & comparable(calls)
    return pd.DataFrame({"eligible": eligible, "assigned": assigned,
                         "matched": assigned & labels.eq(calls).fillna(False)})


def support_agreement(scored, levels):
    """One entry per retained cell. Keep unanswered calls in the denominator."""
    if (not levels.index.is_unique or levels.index.hasnans or not levels.isin(LEVELS).all()
            or not scored.index.is_unique or len(levels.index.symmetric_difference(scored.index))):
        raise ValueError("Expected aligned per-cell support levels.")
    result = {}
    for level in LEVELS:
        subset = scored.loc[levels.reindex(scored.index).eq(level)]
        result[level] = {"total": len(subset), **{k: int(subset[k].sum()) for k in ("eligible", "assigned", "matched")}}
    return result


def annotation_audit(obs, cluster_key, method, *, levels=None):
    """Use just one source, after prediction. Do not export names or identifiers."""
    columns = [key for key in REFERENCE_COLUMNS if key in obs]
    if not columns:
        return {}
    if (len(columns) != 1 or cluster_key in columns or method == "apply" or not obs.index.is_unique
            or obs.index.hasnans or not obs.columns.is_unique):
        return {"status": "skipped"}
    reference = obs[columns[0]]
    calls = obs["cell_type"]
    scored = score_labels(reference, calls)
    by_class = scored.loc[scored.eligible, "matched"].groupby(
        reference.astype("string").str.strip(), observed=True).any()
    return {"status": "compared", "total": len(scored),
            **({"by_support": support_agreement(scored, levels)} if levels is not None else {}),
            "classes": len(by_class), "no_match": int((~by_class).sum()),
            **{key: int(value) for key, value in scored.sum().items()}}


def _support_note(record, audit, tr):
    by = audit["by_support"]
    fields = ("total", "eligible", "assigned", "matched")
    if (not isinstance(by, dict) or set(by) != set(LEVELS)
            or record.get("graph_version") != "graph-consensus-v1"):
        return ""
    values = []
    for level in LEVELS:
        row = by[level]
        if not isinstance(row, dict) or set(row) != set(fields):
            return ""
        if not all(isinstance(v, Integral) and not isinstance(v, bool) and v >= 0 for v in row.values()):
            return ""
        if not row["matched"] <= row["assigned"] <= row["eligible"] <= row["total"]:
            return ""
        if level != "low" and row["assigned"] != row["eligible"]:
            return ""
        values.append(f'{row["matched"]:,}/{row["eligible"]:,}' if row["eligible"] else tr("n/a", "无对照"))
    if (any(sum(row[k] for row in by.values()) != audit[k] for k in fields)
            or by["high"]["total"] != record.get("graph_high")
            or by["low"]["total"] != record.get("graph_low")
            or by["low"]["eligible"] - by["low"]["assigned"] > record["unassigned_cells"]
            or by["low"]["assigned"] + record["unassigned_cells"] > by["low"]["total"]):
        return ""
    return tr(" Matches by support (high, moderate, low): ", " 按高、中、低支持分层匹配：") + ", ".join(values) + tr(".", "。")


def agreement_note(record, tr):
    """Reconcile with the saved annotation population before reporting any counts."""
    audit = record.get("label_comparison")
    if not isinstance(audit, dict) or audit.get("status") != "compared":
        return ""
    composition = record.get("composition")
    if not isinstance(composition, dict) or not composition:
        return ""
    values = tuple(audit.get(k) for k in ("total", "eligible", "assigned", "matched", "classes", "no_match"))
    total, n, assigned, matched, classes, missed = values
    if not all(isinstance(v, Integral) and not isinstance(v, bool) and 0 <= v < 10**12
               for v in (*values, *composition.values())):
        return ""
    unknown = composition.get("Unknown", 0)
    if any(key in record and (not isinstance(record[key], (list, tuple)) or len(record[key]) != 2
                              or record[key][0] != total) for key in ("input_shape", "output_shape")):
        return ""
    if (not 0 <= matched <= assigned <= n <= total or not total or total != sum(composition.values())
            or assigned > total - unknown or record.get("unassigned_cells") != unknown
            or not missed <= classes <= n or bool(n) != bool(classes)
            or not classes-missed <= matched <= n-missed or bool(classes-missed) != bool(matched)):
        return ""
    support = ""
    if "by_support" in audit:
        support = _support_note(record, audit, tr)
        if not support:
            return ""
    if not n:
        return tr("No comparable reference labels among annotated cells.",
                  "注释细胞中没有可用于核对的参考标签。")
    note = tr(
        f"Reference coverage: {n:,}/{total:,} annotated cells. Exact matches: {matched:,}/{n:,} "
        f"({100*matched/n:.2f}%), including {n-assigned:,} unassigned in the denominator. "
        "Verify label definitions and independence. This is agreement, not validated accuracy.",
        f"参考覆盖：{n:,}/{total:,} 个注释阶段细胞。标签同名：{matched:,}/{n:,}（{100*matched/n:.2f}%），"
        f"分母含 {n-assigned:,} 个未分配细胞。请确认标签口径与独立性。一致率不是经验证的准确率。")
    if missed:
        note += tr(f" Reference classes with no matches: {missed:,}/{classes:,}. Check names and rare classes.",
                   f" {missed:,}/{classes:,} 个参考类别无任何同名匹配，请复查命名和稀有类别。")
    if n < total:
        note += tr(" Do not extrapolate to cells without a reference.",
                   " 不能将此结果直接外推到缺少参考的细胞。")
    return note + support
