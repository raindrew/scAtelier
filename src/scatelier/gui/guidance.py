"""Read-only desktop guidance. Never run steps or change saved parameters."""

from scatelier.engine.registry import get_module
from scatelier.engine.shared.i18n import t


def continuation(ctx):
    """Return (target page, previous page, action) for the core workflow only."""
    if ctx is None:
        return None
    if ctx.adata is None or ctx.step_status("s01_load") == "failed" or not ctx.is_complete("s01_load"):
        return "setup", "home", "Review: {page}" if ctx.step_status("s01_load") == "failed" else "Next: {page}"
    profile = ctx.step_results.get("s01_load", {}).get("artifacts", {}).get("input_profile", {})
    if getattr(ctx.adata, "isbacked", False):
        if ctx.step_status("s08_clustering") == "failed":
            return "s08_clustering", "setup", "Review: {page}"
        return "s08_clustering", "setup", "View: {page}" if ctx.is_complete("s08_clustering") else "Next: {page}"
    if profile.get("counts") in {"non_counts", "unavailable"} and not ctx.is_complete("s02_qc"):
        return "setup", "home", "Review: {page}"

    previous = "setup"
    for step in ("s02_qc", "s03_doublets", "s04_filter", "s05_normalize", "s07_batch",
                 "s08_clustering", "s09_markers", "s10_annotation", "s19_export"):
        status = ctx.step_status(step)
        if status == "failed":
            return step, previous, "Review: {page}"
        if step == "s03_doublets" and not ctx.is_complete(step):
            if ctx.is_complete("s04_filter") or profile.get("assay") == "plate":
                continue
        if step == "s07_batch" and status == "pending":
            if ctx.is_complete("s08_clustering") or "s07_batch" not in get_module("s08_clustering").required_steps(ctx.adata):
                continue
        if status not in {"success", "warning", "skipped"}:
            return step, previous, "Next: {page}"
        previous = step
    return "s19_export", "home", "View: {page}"


def cell_summary(ctx):
    """Use recorded decisions, not current matrix dimensions or sums of overlapping flags."""
    if getattr(ctx.adata, "isbacked", False):
        return ""
    profile = ctx.step_results.get("s01_load", {}).get("artifacts", {}).get("input_profile", {})
    if profile.get("counts") in {"non_counts", "unavailable"} and not ctx.is_complete("s02_qc"):
        return t("QC needs raw counts in X or layers['counts'].")
    for step in ("s02_qc", "s03_doublets", "s04_filter"):
        if ctx.step_status(step) == "failed":
            return ""
    if ctx.is_complete("s04_filter"):
        info = ctx.step_results.get("s04_filter", {}).get("metrics", {})
        before, after = info.get("n_before"), info.get("n_after")
        if isinstance(before, int) and isinstance(after, int) and 0 <= after <= before:
            return t("Filter: {kept:,} retained, {removed:,} excluded from {total:,} cells.").format(
                kept=after, removed=before-after, total=before)
        return ""
    if not ctx.is_complete("s02_qc"):
        return ""
    count = ctx.step_results.get("s02_qc", {}).get("metrics", {}).get("n_flagged")
    if isinstance(count, int) and count >= 0:
        lines = [t("QC flagged {n:,} cells. No filtering applied.").format(n=count)]
        calls = ctx.step_results.get("s03_doublets", {}).get("metrics", {}).get("total_doublets")
        if ctx.step_status("s03_doublets") in {"warning", "success"} and isinstance(calls, int):
            lines.append(t("Predicted doublets: {n:,}.").format(n=calls))
        elif profile.get("assay") == "plate":
            lines.append(t("Plate assay: review whether doublet filtering applies."))
        return " ".join(lines)
    return ""
