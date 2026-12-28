"""Embedded LLM Skills — built-in capabilities for scAtelier's AI assistant.

Skills are discrete functions that the LLM can invoke via /skill_name syntax.
Each skill returns structured text that the LLM incorporates into its response.
"""

from __future__ import annotations

import json
import urllib.request
from datetime import datetime


# ===================================================================
# Skill: Literature Search
# ===================================================================

def search_literature(query: str, max_results: int = 5) -> str:
    """Search PubMed for papers matching the query.

    Returns a structured summary with title, authors, journal, year, DOI.
    """
    results = []
    query_encoded = urllib.request.quote(query)

    # PubMed E-utilities API
    try:
        search_url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            f"?db=pubmed&retmax={max_results}&retmode=json&sort=relevance"
            f"&term={query_encoded}"
        )
        with urllib.request.urlopen(search_url, timeout=10) as resp:
            data = json.loads(resp.read())
            pmids = data.get("esearchresult", {}).get("idlist", [])

        if pmids:
            fetch_url = (
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                f"?db=pubmed&retmode=json&id={','.join(pmids)}"
            )
            with urllib.request.urlopen(fetch_url, timeout=10) as resp:
                summary = json.loads(resp.read())

            for pmid in pmids[:max_results]:
                info = summary.get("result", {}).get(pmid, {})
                results.append({
                    "title": info.get("title", ""),
                    "authors": ", ".join(
                        [a.get("name", "") for a in info.get("authors", [])[:3]]
                    ),
                    "journal": info.get("source", ""),
                    "year": info.get("pubdate", "")[:4],
                    "doi": info.get("elocationid", ""),
                    "pmid": pmid,
                })
    except Exception as e:
        results.append({"error": f"PubMed search failed: {e}"})

    # Format output
    if not results:
        return f"No results found for '{query}'."

    lines = [f"## Literature Search: {query}\n"]
    for i, r in enumerate(results, 1):
        if "error" in r:
            lines.append(f"Warning: {r['error']}")
            continue
        authors = r.get("authors", "Unknown")
        journal = r.get("journal", "Unknown Journal")
        year = r.get("year", "")
        title = r.get("title", "Untitled")
        doi = r.get("doi", "")
        pmid = r.get("pmid", "")

        lines.append(
            f"{i}. **{title}**\n"
            f"   {authors} · *{journal}* ({year})\n"
            f"   PMID: {pmid}" + (f" · DOI: {doi}" if doi else "")
        )
        lines.append("")

    return "\n".join(lines)


# ===================================================================
# Skill: Generate Analysis Report
# ===================================================================

def generate_report(
    project_name: str = "",
    completed_steps: list[str] = None,
    n_cells: int = 0,
    n_genes: int = 0,
    cell_types: list[str] = None,
    step_results: dict[str, str] = None,
) -> str:
    """Generate a structured analysis report from completed steps.

    This produces a Markdown report suitable for methods sections or
    supplementary materials.
    """
    completed_steps = completed_steps or []
    cell_types = cell_types or []
    step_results = step_results or {}

    lines = [
        "# scAtelier Analysis Report",
        f"**Date:** {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        f"**Project:** {project_name or '(unnamed)'}",
        "",
        "## Data Summary",
        f"- Cells analyzed: {n_cells:,}" if n_cells else "- Cells: N/A",
        f"- Genes detected: {n_genes:,}" if n_genes else "- Genes: N/A",
        "",
    ]

    if cell_types:
        lines.append("## Cell Type Composition")
        lines.append(f"- {len(cell_types)} cell types identified")
        for ct in cell_types[:15]:
            lines.append(f"  - {ct}")
        lines.append("")

    if completed_steps:
        lines.append("## Analysis Pipeline")
        lines.append(f"Steps executed ({len(completed_steps)} total):")
        for s in completed_steps:
            result_text = step_results.get(s, "")
            result_short = result_text[:120] + "..." if len(result_text) > 120 else result_text
            lines.append(f"- **{s}**: {result_short}")
        lines.append("")

    lines.append("## Software")
    from scatelier import __version__
    lines.append(f"- scAtelier v{__version__} (local desktop application)")
    lines.append("- Exact methods, parameters, and package versions are recorded in the project export.")
    lines.append("")

    lines.append("## To Reproduce")
    lines.append("1. Open scAtelier and load the project file")
    lines.append(f"2. Run the pipeline: {' → '.join(completed_steps)}")
    lines.append("3. Export results via S19 Export module")
    lines.append("")

    return "\n".join(lines)


# ===================================================================
# Skill: Generate Citations
# ===================================================================

def generate_citations() -> str:
    """Generate BibTeX citations for core tools used by scAtelier."""
    from scatelier import __version__
    from scatelier.engine.modules.s19_export import _generate_bibtex, _detect_installed_packages

    installed = _detect_installed_packages()
    bibtex = _generate_bibtex(installed)

    return f"""## Auto-Generated Citations

The following BibTeX entries cover the key tools used in this analysis:

```bibtex
{bibtex}
```

To cite scAtelier itself:
```bibtex
@software{{scatelier2026,
  title={{scAtelier: Open-source single-cell RNA-seq analysis platform}},
  version={{{__version__}}},
  year={{2026}}
}}
```
"""


# ===================================================================
# Skill: Explain Results
# ===================================================================

def explain_results(
    last_step: str = "",
    last_result: str = "",
    cell_types: list[str] = None,
    n_clusters: int = 0,
) -> str:
    """Generate a plain-language explanation of the most recent analysis result.

    This is a structured template that the LLM can expand upon.
    """
    cell_types = cell_types or []

    context = f"The most recent analysis step was '{last_step}'."

    if "cluster" in last_step.lower():
        context += (
            f"\n\nClustering identified {n_clusters} cell clusters. "
            f"These clusters represent transcriptionally distinct cell populations. "
            f"The next step is typically marker gene detection (S09) followed by "
            f"cell type annotation (S10) to assign biological identities to each cluster."
        )

    elif "annotation" in last_step.lower() or "annot" in last_step.lower():
        context += (
            f"\n\nCell type annotation identified {len(cell_types)} distinct cell types: "
            f"{', '.join(cell_types[:10])}. "
            f"Each cell type was assigned based on the expression of canonical marker genes."
        )

    elif "deg" in last_step.lower():
        context += (
            "\n\nDifferential expression analysis identified genes that are "
            "significantly up- or down-regulated between conditions. "
            "The top DEGs can provide insights into biological pathways and "
            "potential therapeutic targets."
        )

    elif "gsea" in last_step.lower():
        context += (
            "\n\nGene set enrichment analysis identified biological pathways "
            "associated with the differentially expressed genes. "
            "Significant pathways (FDR < 0.25) may indicate activated or "
            "suppressed biological processes."
        )

    return context


# ===================================================================
# Skill: Suggest Next Step
# ===================================================================

def suggest_next(completed_steps: list[str] = None, input_profile=None, skipped_steps=None) -> str:
    """Suggest the next logical analysis step based on completed steps."""
    from scatelier.engine.shared.i18n import t
    completed = set(completed_steps or []) | set(skipped_steps or [])
    profile = input_profile or {}
    if profile.get("counts") == "on_demand":
        return t("On-demand browsing: project a subset in s08_clustering or reload in memory for preprocessing.")
    if profile.get("counts") in {"non_counts", "unavailable"} and "s02_qc" not in completed:
        return t("QC needs raw counts in X or layers['counts'].")
    if "s04_filter" in completed:
        completed.add("s03_doublets")
    if "s02_qc" in completed and "s03_doublets" not in completed and profile.get("assay") == "plate":
        return t("Plate assay: review whether doublet filtering applies.") + " " + t("If not, turn off doublet filtering in s04_filter.")

    workflow = [
        ("s01_load", "Load your single-cell data (10X, h5ad, or expression matrix)."),
        ("s02_qc", "Preview sample-aware QC metrics and exclusion recommendations; all cells remain available."),
        ("s03_doublets", "Detect doublets per capture library and review detection coverage."),
        ("s04_filter", "Apply reviewed QC recommendations and valid doublet predictions; record every exclusion."),
        ("s05_normalize", "Normalize data and select highly variable genes."),
        ("s06_cell_cycle", "Review cell cycle scores before deciding on regression."),
        ("s07_batch", t("One library: no batch correction needed.") if profile.get("libraries") == 1
         else t("Check whether library and condition are confounded before batch correction.")),
        ("s08_clustering", "Cluster cells with Leiden algorithm and visualize with UMAP."),
        ("s09_markers", "Find marker genes for each cluster."),
        ("s10_annotation", "Annotate cell types using marker genes or reference models."),
        ("s11_modules", "Score functional gene modules across cell types."),
        ("s12_subcluster", "Perform deeper subclustering within major lineages."),
        ("s13_deg", "Run differential expression between conditions or cell types."),
        ("s14_gsea", "Perform gene set enrichment analysis on DEG results."),
        ("s15_genepanel", "Generate UMAP/violin/dotplot panels for key genes."),
        ("s16_trajectory", "Infer developmental trajectories with pseudotime analysis."),
        ("s17_cellchat", "Analyze cell-cell communication networks."),
        ("s18_knk", "Perform virtual knock-out to study gene regulatory networks."),
        ("s19_export", "Export source code, citations, and analysis archive."),
    ]

    suggestions = []
    for step_id, description in workflow:
        if step_id not in completed:
            suggestions.append(f"- **{step_id}**: {description}")

    if not suggestions:
        return (
            "All analysis steps are complete! 🎉\n\n"
            "Next you can:\n"
            "- Export your results with **S19 Export**\n"
            "- Generate a comprehensive report with `/generate_report`\n"
            "- Explore specific genes with **S15 Gene Panel**\n"
            "- Ask me to write figure legends or interpret specific findings"
        )

    return (
        "Based on your progress, here are the recommended next steps:\n\n"
        + "\n".join(suggestions[:5])
        + "\n\nWould you like me to run any of these?"
    )




# ===================================================================
# Skill: Single-cell Basics
# ===================================================================

def single_cell_basics(topic: str = "") -> str:
    """Explain a beginner-friendly single-cell RNA-seq concept."""
    from scatelier.engine.agent import SC_RNA_BASICS, infer_basics_topic

    topic_key = infer_basics_topic((topic or "").lower()) if topic else ""
    if topic_key and topic_key in SC_RNA_BASICS:
        return f"## {topic_key}\n\n{SC_RNA_BASICS[topic_key]}"

    lines = ["## Single-cell RNA-seq Basics", ""]
    for key in ["project", "qc", "doublet", "normalization", "batch", "clustering", "markers", "annotation", "deg", "gsea"]:
        lines.append(f"- **{key}**: {SC_RNA_BASICS[key]}")
    return "\n".join(lines)


# ===================================================================
# Skill: Assistant Capabilities
# ===================================================================

def assistant_capabilities() -> str:
    """Explain what the built-in assistant can and cannot do."""
    return """## scAtelier AI Assistant

I can help in two layers:

- **Offline, no API key required:** explain single-cell concepts, summarize project state, suggest next steps, generate basic reports/citations, and convert simple natural-language requests into confirmed scAtelier module plans.
- **With an LLM provider/API key:** reason over richer user requests, choose parameters, interpret results in context, and draft analysis narratives.

Guardrails:

- I never run analysis without showing a confirmation plan first.
- I only execute real scAtelier modules and validated parameters.
- Missing dependencies are reported before they block the user when possible.
- Biological annotation remains reviewable: marker evidence and Cell Explorer inspection are part of the workflow.
"""


# ===================================================================
# Skill: Project Status
# ===================================================================

def project_status(
    project_name: str = "",
    completed_steps: list[str] = None,
    failed_steps: list[str] = None,
    n_cells: int = 0,
    n_genes: int = 0,
    cell_types: list[str] = None,
    available_embeddings: list[str] = None,
    obs_columns: list[str] = None,
    step_results: dict[str, str] = None,
) -> str:
    """Summarize the current project in beginner-friendly terms."""
    completed_steps = completed_steps or []
    failed_steps = failed_steps or []
    cell_types = cell_types or []
    available_embeddings = available_embeddings or []
    obs_columns = obs_columns or []
    step_results = step_results or {}

    lines = [
        "## Project Status",
        f"- Project: {project_name or '(unnamed)'}",
        f"- Data: {n_cells:,} cells × {n_genes:,} genes" if n_cells and n_genes else "- Data: not loaded yet",
    ]
    if completed_steps:
        lines.append("- Completed: " + " → ".join(completed_steps))
    else:
        lines.append("- Completed: none yet")
    if failed_steps:
        lines.append("- Failed: " + ", ".join(failed_steps))
    if available_embeddings:
        lines.append("- Embeddings: " + ", ".join(available_embeddings))
    if cell_types:
        lines.append(f"- Cell types/labels detected: {len(cell_types)}")
        lines.append("  " + ", ".join(cell_types[:12]))
    if obs_columns:
        lines.append("- Metadata columns: " + ", ".join(obs_columns[:12]))
    if step_results:
        lines.append("")
        lines.append("Recent module summaries:")
        for step, summary in list(step_results.items())[-5:]:
            lines.append(f"- {step}: {summary}")
    return "\n".join(lines)


# ===================================================================
# Skill registry
# ===================================================================

SKILL_HANDLERS = {
    "search_literature": search_literature,
    "generate_report": lambda **kw: generate_report(**kw),
    "generate_citations": generate_citations,
    "explain_results": explain_results,
    "suggest_next": suggest_next,
    "single_cell_basics": single_cell_basics,
    "assistant_capabilities": assistant_capabilities,
    "project_status": lambda **kw: project_status(**kw),
}
