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
    interpretations: dict[str, str] = field(default_factory=dict, repr=False)
    latest_step: str = ""
    quality_notes: list[str] = field(default_factory=list)
    review_notes: list[str] = field(default_factory=list)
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
            keys = list(self.step_results)[-5:]
            if self.latest_step in self.step_results:
                keys = [self.latest_step] + [k for k in keys if k != self.latest_step][:4]
                lines.append(f"Latest attempt: {self.latest_step}")
            lines.append("Step summaries: " + "; ".join(f"{k}: {self.step_results[k][:120]}" for k in keys))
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
            from scatelier.engine.shared.decision_review import review_project
            self.ctx.review_notes = review_project(analysis_context)
            self.ctx.quality_notes.extend(self.ctx.review_notes)
            from scatelier.engine.shared.input_profile import profile_hint
            load = analysis_context.step_results.get("s01_load", {})
            self.ctx.input_profile = load.get("artifacts", {}).get("input_profile", {})
            self.ctx.skipped_steps = [key for key in analysis_context.step_results if analysis_context.step_status(key) == "skipped"]
            hint = profile_hint(self.ctx.input_profile)
            if hint:
                self.ctx.quality_notes.append(hint)
            self.ctx.project_name = getattr(analysis_context, "project_name", "")
            from scatelier.engine.shared.result_insights import explain_step, latest_step, result_available
            self.ctx.completed_steps = sorted(key for key in analysis_context.completed_steps
                                              if result_available(analysis_context, key))
            steps = set(analysis_context.step_results) | set(analysis_context.plugin_data.get("analysis_attempts", {}))
            self.ctx.failed_steps = sorted(key for key in steps if analysis_context.step_status(key) == "failed")
            self.ctx.latest_step = latest_step(analysis_context)
            self.ctx.interpretations = {key: explain_step(analysis_context, key) for key in steps}
            self.ctx.step_results = {}
            for key, value in getattr(analysis_context, "step_results", {}).items():
                if not result_available(analysis_context, key):
                    self.ctx.step_results[key] = "Skipped" if key in self.ctx.skipped_steps else "No current result"
                    continue
                messages = value.get("messages") or []
                metrics = value.get("metrics") or {}
                summary = "; ".join(map(str, messages[:2]))
                if metrics:
                    metric_bits = [f"{k}={v}" for k, v in list(metrics.items())[:5]]
                    summary = (summary + "; " if summary else "") + ", ".join(metric_bits)
                self.ctx.step_results[key] = summary
            for key in self.ctx.failed_steps:
                self.ctx.step_results[key] = "Latest attempt failed or interrupted; do not interpret prior results."
            if self.ctx.current_step not in self.ctx.completed_steps:
                self.ctx.current_step = ""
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
                if "qc_pass" in adata.obs and "s04_filter" not in self.ctx.completed_steps:
                    self.ctx.quality_notes.append(f"QC flagged {int((~adata.obs['qc_pass'].fillna(False)).sum())} cells")
                if "doublet_status" in adata.obs:
                    untested = int(adata.obs["doublet_status"].astype(str).ne("tested").sum())
                    self.ctx.quality_notes.append(f"{untested} cells have no doublet prediction; do not call these singlets")
                else:
                    self.ctx.quality_notes.append("Doublet detection coverage has not been verified")
                if "s10_annotation" in steps and "s10_annotation" not in self.ctx.completed_steps:
                    return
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
