"""LLM Bridge — 3-agent architecture connecting LLM to scAtelier modules.

Architecture:
  Planner:   Understand intent → generate execution plan (JSON)
  Executor:  Execute plan step by step, calling scAtelier modules
  Interpreter: Explain results, suggest next steps

All agents share a common SYSTEM_PROMPT that describes scAtelier's
capabilities, then each role has a role-specific prefix.

Skills (embedded tools the LLM can invoke):
  - literature_search: search PubMed for relevant papers
  - generate_report: compile analysis results into a structured report
  - generate_citations: produce BibTeX citations for tools used
  - explain_results: interpret the current analysis output
  - suggest_next: recommend the next analysis step
"""

from __future__ import annotations

from dataclasses import dataclass, field

from scatelier.engine.agent import (
    AgentResponse, build_agent_system_prompt, local_assist, parse_agent_response,
)

# ===================================================================
# System Prompt — the LLM's knowledge of scAtelier
# ===================================================================

MODULE_CATALOG = """
## Available Modules

| ID | Name | Description | Key Parameters | Depends On |
|----|------|-------------|----------------|------------|
| s01_load | Load Data | Load 10X/h5ad/expression matrices | samples (JSON list with name/path/group) | — |
| s02_qc | QC | Quality control metrics + filtering | min_genes (500), max_mt_pct (10), species | s01_load |
| s03_doublets | Doublet Detection | Scrublet doublet detection | expected_doublet_rate (0.05) | s02_qc |
| s04_filter | Cell Filtering | Filter low-quality cells | min_genes, min_counts, max_counts, max_mt | s03_doublets |
| s05_normalize | Normalize + HVG | CP10K + log1p + HVG selection | n_hvg (2000), hvg_flavor (seurat) | s04_filter |
| s06_cell_cycle | Cell Cycle | Score S/G2M phases; optional regression | regress_cc (false) | s05_normalize |
| s07_batch | Batch Correction | Harmony or BBKNN integration | batch_key, batch_method | s05_normalize |
| s08_clustering | Clustering + UMAP | Leiden clustering + UMAP embedding | leiden_resolution (0.5), n_neighbors (15) | s07_batch |
| s09_markers | Marker Genes | Wilcoxon marker gene detection | min_pct (0.25), logfc_threshold (0.25) | s08_clustering |
| s10_annotation | Cell Type Annotation | Marker scoring, CellTypist, or reviewed labels | method, celltypist_model | s09_markers |
| s11_modules | Module Scoring | 14 functional module scores | modules (all) | s10_annotation |
| s12_subcluster | Subcluster | Two-pass: broad→fine annotation | lineages (SC,T_cell,Myeloid) | s10_annotation |
| s13_deg | DEG | Differential expression + volcano | test_method (wilcoxon), logfc_threshold (0.6) | s10_annotation |
| s14_gsea | GSEA | Preranked gene set enrichment | gmt_path, ranking_metric (Z), fdr_threshold (0.25) | s13_deg |
| s15_genepanel | Gene Panel | UMAP/violin/dotplot for gene sets | genes, output_type (umap+violin) | s10_annotation |
| s16_trajectory | Trajectory | DPT/PAGA pseudotime inference | method (DPT), root_celltype | s10_annotation |
| s17_cellchat | Cell Communication | Python permutation, LIANA, optional R CellChat | celltype_col, n_permutations (200) | s10_annotation |
| s18_knk | Virtual KO | scTenifoldKnk gene network perturbation | ko_genes | s05_normalize |
| s19_export | Export | Project scripts + citations + parameters | include_source, include_citations | — |
| s20_llm | LLM Analysis | Single-prompt LLM interpretation | task, provider, model | — |
"""

WORKFLOW_TEMPLATES = """
## Analysis Workflow Templates

**Standard PBMC/Immune:** S01→S02→S03→S04→S05→S06→S07→S08→S09→S10
**Tumor Microenvironment:** S01→S02→S03→S04→S05→S07→S08→S10→S12→S13→S14→S17
**Developmental/Atlas:** S01→S02→S05→S07→S08→S10→S16→S15
**Deep Subcluster:** S01→...→S10→S12 (with SC, T_cell, Myeloid lineages)
**Cell Communication Focus:** S01→...→S10→S17
**Virtual KO Focus:** S01→...→S05→S18
"""

PARAMETER_GUIDE = """
## Parameter Recommendations

- Human PBMC QC: min_genes=500, max_mt_pct=10
- Mouse data QC: min_genes=200, max_mt_pct=20
- Leiden resolution: 0.3 (fine) to 0.8 (coarse), default 0.5
- SC subcluster resolution: 0.3 (recommended)
- HVG count: 2000 for most datasets, 3000-5000 for large atlases
- DEG logFC threshold: 0.25 (exploratory), 0.6 (stringent)
- DEG padj cutoff: 0.05 (standard)
"""

SKILL_CATALOG = """
## Embedded Skills (invoke with /skill_name)

- /search_literature <topic> — Search PubMed for relevant papers, return structured summary
- /generate_report — Compile all completed analysis steps into a structured analysis report
- /generate_citations — Produce BibTeX citations for all tools and packages used
- /explain_results — Interpret the current analysis output with biological context
- /suggest_next — Recommend the next analysis step based on completed steps
"""


def build_system_prompt(llm_language: str = "en") -> str:
    """Build the current software-aware prompt for the LLM."""
    return build_agent_system_prompt(llm_language)


# ===================================================================
# Agent Loop
# ===================================================================

@dataclass
class ConversationTurn:
    role: str  # "user" | "assistant" | "system"
    content: str


@dataclass
class AgentContext:
    """Current state of the analysis session for the LLM."""
    project_name: str = ""
    completed_steps: list[str] = field(default_factory=list)
    current_step: str = ""
    last_result: str = ""
    n_cells: int = 0
    n_genes: int = 0
    cell_types: list[str] = field(default_factory=list)
    failed_steps: list[str] = field(default_factory=list)
    available_embeddings: list[str] = field(default_factory=list)
    obs_columns: list[str] = field(default_factory=list)
    step_results: dict[str, str] = field(default_factory=dict)
    quality_notes: list[str] = field(default_factory=list)
    input_profile: dict = field(default_factory=dict)
    skipped_steps: list[str] = field(default_factory=list)
    messages: list[ConversationTurn] = field(default_factory=list)

    def to_summary(self) -> str:
        """Generate a concise context summary for the LLM."""
        lines = [
            f"Project: {self.project_name or '(new)'}",
            f"Cells: {self.n_cells:,}" if self.n_cells else "Cells: N/A",
            f"Genes: {self.n_genes:,}" if self.n_genes else "Genes: N/A",
        ]
        if self.cell_types:
            lines.append(f"Cell types identified: {', '.join(self.cell_types[:10])}")
        if self.quality_notes:
            lines.append("Data quality and uncertainty: " + "; ".join(self.quality_notes))
        if self.completed_steps:
            lines.append(f"Completed steps: {' → '.join(self.completed_steps)}")
        if self.failed_steps:
            lines.append(f"Failed steps: {', '.join(self.failed_steps)}")
        if self.available_embeddings:
            lines.append(f"Embeddings available: {', '.join(self.available_embeddings)}")
        if self.obs_columns:
            lines.append(f"Observation columns: {', '.join(self.obs_columns[:20])}")
        if self.step_results:
            recent = list(self.step_results.items())[-5:]
            lines.append("Recent step summaries: " + "; ".join(f"{k}: {v[:120]}" for k, v in recent))
        if self.current_step:
            lines.append(f"Current step: {self.current_step}")
        if self.last_result:
            lines.append(f"Last result: {self.last_result[:500]}")
        return "\n".join(lines)


class LLMBridge:
    """Bridge between LLM and scAtelier's 20 modules.

    Usage:
        bridge = LLMBridge(provider="anthropic", model="claude-sonnet-4-6")
        bridge.load_context(analysis_context)
        response = bridge.chat("Analyze my PBMC data")
        # If response indicates module execution, bridge returns an action plan.
    """

    def __init__(
        self,
        provider: str = "offline",
        model: str = "",
        api_key: str = "",
        base_url: str = "",
        llm_language: str = "en",
    ):
        self.provider = provider
        self.model = model
        self.api_key = api_key
        self.base_url = base_url
        self.llm_language = llm_language
        self.ctx = AgentContext()
        self._context_identity = None
        self._provider_cfg = self._resolve_provider(provider, model)

    def _resolve_provider(self, provider: str, model: str) -> dict:
        """Resolve provider defaults from the provider registry."""
        from scatelier.engine.modules.s20_llm import PROVIDERS
        if provider not in PROVIDERS:
            raise ValueError(f"Unknown LLM provider: {provider}")
        cfg = PROVIDERS[provider]
        return {
            "provider": provider,
            "model": model or cfg.get("default_model", "claude-sonnet-4-6"),
            "base_url": self.base_url or cfg.get("base_url", ""),
            "api_key": self.api_key,
        }

    def load_context(self, analysis_context=None):
        """Load the current AnalysisContext into the agent's state."""
        if analysis_context:
            identity = (getattr(analysis_context, "project_dir", "") or id(analysis_context),
                        getattr(analysis_context, "active_branch", "main"))
            if identity != self._context_identity:
                self.ctx = AgentContext()
                self._context_identity = identity
            self.ctx.n_cells = self.ctx.n_genes = 0
            self.ctx.cell_types = []
            self.ctx.obs_columns = []
            self.ctx.available_embeddings = []
            self.ctx.quality_notes = []
            from scatelier.engine.shared.input_profile import profile_hint
            load = analysis_context.step_results.get("s01_load", {})
            self.ctx.input_profile = load.get("artifacts", {}).get("input_profile", {})
            self.ctx.skipped_steps = [key for key in analysis_context.step_results if analysis_context.step_status(key) == "skipped"]
            hint = profile_hint(self.ctx.input_profile)
            if hint:
                self.ctx.quality_notes.append(hint)
            self.ctx.project_name = getattr(analysis_context, "project_name", "")
            self.ctx.completed_steps = sorted(analysis_context.completed_steps)
            self.ctx.failed_steps = sorted(
                key for key in set(analysis_context.step_results) | set(analysis_context.plugin_data.get("analysis_attempts", {}))
                if analysis_context.step_status(key) == "failed"
            )
            self.ctx.step_results = {}
            for key, value in getattr(analysis_context, "step_results", {}).items():
                messages = value.get("messages") or value.get("errors") or []
                metrics = value.get("metrics") or {}
                summary = "; ".join(map(str, messages[:2]))
                if metrics:
                    metric_bits = [f"{k}={v}" for k, v in list(metrics.items())[:5]]
                    summary = (summary + "; " if summary else "") + ", ".join(metric_bits)
                self.ctx.step_results[key] = summary
            for key in self.ctx.failed_steps:
                details = analysis_context.latest_attempt(key).get("errors", [])
                self.ctx.step_results[key] = "Latest attempt failed; previous saved results retained. " + "; ".join(map(str, details[:2]))
            self.ctx.last_result = self.ctx.step_results.get(self.ctx.current_step, "")
            if not self.ctx.last_result:
                self.ctx.current_step = ""
            if analysis_context.adata is not None:
                adata = analysis_context.adata
                self.ctx.n_cells = adata.n_obs
                self.ctx.n_genes = adata.n_vars
                self.ctx.obs_columns = list(map(str, adata.obs.columns[:30]))
                from scatelier.engine.shared.integration_quality import representation_keys
                self.ctx.available_embeddings = sorted(set(map(str, adata.obsm)) | set(representation_keys(adata)))
                if "sample" in adata.obs:
                    self.ctx.quality_notes.append(
                        f"{adata.obs['sample'].nunique()} sample/library labels; biological independence must be verified before group statistics"
                    )
                if "qc_pass" in adata.obs:
                    self.ctx.quality_notes.append(f"QC flagged {int((~adata.obs['qc_pass'].fillna(False)).sum())} cells")
                if "doublet_status" in adata.obs:
                    untested = int(adata.obs["doublet_status"].astype(str).ne("tested").sum())
                    self.ctx.quality_notes.append(f"{untested} cells have no doublet prediction; do not call these singlets")
                else:
                    self.ctx.quality_notes.append("Doublet detection coverage has not been verified")
                for col in ["cell_type", "celltype", "celltype_curated", "annotation"]:
                    if col in adata.obs.columns:
                        self.ctx.cell_types = sorted(map(str, adata.obs[col].dropna().unique().tolist()))
                        unknown = int(adata.obs[col].astype(str).str.lower().isin(["unknown", "unassigned"]).sum())
                        self.ctx.quality_notes.append(f"{unknown} cells have Unknown/Unassigned annotation")
                        break

    def local_response(self, user_message: str) -> AgentResponse | None:
        """Return a local response for simple commands or beginner basics."""
        response = local_assist(user_message, self.ctx)
        if response is None and self.provider == "offline":
            from scatelier.engine.shared.i18n import get_language
            reply = (
                "离线助手不能可靠理解这条完整指令，因此没有执行任何分析。请在对应分析页面设置参数后点击运行，"
                "或在 Home 配置在线模型或 Ollama，再让助手制定计划。"
                if get_language() == "zh" else
                "The offline helper cannot reliably interpret this complete request, so no analysis was run. "
                "Set the parameters on the analysis page and run it there, or configure an online model or Ollama on Home to prepare a plan."
            )
            return AgentResponse(reply=reply, raw=user_message)
        return response

    def respond(self, user_message: str) -> AgentResponse:
        """Return a parsed assistant response with optional structured action."""
        local = self.local_response(user_message)
        if local is not None:
            self.ctx.messages.append(ConversationTurn(role="user", content=user_message))
            self.ctx.messages.append(ConversationTurn(role="assistant", content=local.reply))
            return local

        reply = self.chat(user_message)
        return parse_agent_response(reply)

    def chat(self, user_message: str) -> str:
        """Send a message to the LLM and get a response.

        Returns a dict with:
            - reply: natural language response
            - action: None | {"type": "execute_plan", "plan": [...]} | {"type": "skill", ...}
        """
        system_prompt = build_system_prompt(self.llm_language)

        # Build messages
        messages = [{"role": "system", "content": system_prompt}]

        # Add context
        from scatelier.engine.export_archive import portable_snapshot
        context_text = "\n".join(portable_snapshot(line, None) for line in self.ctx.to_summary().splitlines())
        if context_text:
            messages.append({
                "role": "system",
                "content": f"Current analysis context:\n{context_text}",
            })

        # Add conversation history (last 10 turns)
        for turn in self.ctx.messages[-10:]:
            messages.append({"role": turn.role, "content": turn.content})

        # Add user message
        messages.append({"role": "user", "content": user_message})
        self.ctx.messages.append(ConversationTurn(role="user", content=user_message))

        prompt_parts = []
        for message in messages[1:]:
            role = message["role"].upper()
            prompt_parts.append(f"{role}:\n{message['content']}")
        prompt = "\n\n".join(prompt_parts) or user_message

        # Call LLM
        from scatelier.engine.modules.s20_llm import _call_llm
        reply = _call_llm(
            prompt=prompt,
            system=system_prompt,
            provider=self.provider,
            model=self._provider_cfg["model"],
            api_key=self._provider_cfg["api_key"],
            base_url=self._provider_cfg["base_url"],
            max_tokens=4000,
        )

        self.ctx.messages.append(ConversationTurn(role="assistant", content=reply))
        return reply

    def update_context(self, step_id: str, result_summary: str):
        """Update the agent context after a step completes."""
        if step_id not in self.ctx.completed_steps:
            self.ctx.completed_steps.append(step_id)
        self.ctx.current_step = step_id
        self.ctx.last_result = result_summary

    def reset(self):
        self.ctx = AgentContext()
        self._context_identity = None
