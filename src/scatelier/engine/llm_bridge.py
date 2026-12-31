"""Route local help or one provider turn. This bridge never runs a model's plan.

The GUI owns user confirmation and execution. Provider context is built explicitly
from recorded aggregates, not the full local assistant context.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json

from scatelier.engine.agent import (
    AgentResponse, build_agent_system_prompt, local_assist, model_question, parse_agent_response, permits_plan,
    standalone_hypothesis,
)

# ===================================================================
# System Prompt — the LLM's knowledge of scAtelier
# ===================================================================

def build_system_prompt(llm_language: str = "en", *, read_only: bool = False) -> str:
    """Build the current software-aware prompt for the LLM."""
    return build_agent_system_prompt(llm_language, read_only=read_only)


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
    verified_steps: dict[str, str] = field(default_factory=dict, repr=False)
    qc_limits: str = field(default="", repr=False)
    overview: str = field(default="", repr=False)
    latest_step: str = ""
    online: bool = False
    focused_step: str = ""
    quality_notes: list[str] = field(default_factory=list)
    review_notes: list[str] = field(default_factory=list)
    design_notes: list[str] = field(default_factory=list, repr=False)
    input_profile: dict = field(default_factory=dict)
    skipped_steps: list[str] = field(default_factory=list)
    messages: list[ConversationTurn] = field(default_factory=list)

    def provider_summary(self):
        """Allowlist counts and local interpretations; never serialize arbitrary project text."""
        from .registry import list_modules
        from .shared.input_profile import public_profile

        keys = {module.module_id for module in list_modules()} - {"s20_llm"}
        focus = self.focused_step if self.focused_step in keys else ""
        latest = self.latest_step if self.latest_step in keys else ""
        return {
            "cells": self.n_cells, "genes": self.n_genes,
            "input_profile": public_profile(self.input_profile),
            "completed": sorted(keys.intersection(self.completed_steps)),
            "failed": sorted(keys.intersection(self.failed_steps)),
            "skipped": sorted(keys.intersection(self.skipped_steps)),
            "focus": focus, "latest_attempt": latest,
            "evidence": {key: self.interpretations[key][:800] for key in (focus, latest)
                         if key and key in self.interpretations},
            "review": self.overview[:2400],
        }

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
    """Route questions and return proposed actions, not execution results.

    Usage:
        bridge = LLMBridge(provider="anthropic", model="claude-sonnet-4-6")
        bridge.load_context(analysis_context)
        response = bridge.respond("Analyze my PBMC data")
        # The caller must validate any action and ask before executing a plan.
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
        self.ctx = AgentContext(online=provider != "offline")
        self._context_identity = None
        self._revision = None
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
                self.ctx = AgentContext(online=self.provider != "offline")
                self._context_identity = identity
            if self._revision != analysis_context.revision:
                self.ctx.messages.clear()
                self._revision = analysis_context.revision
            self.ctx.n_cells = self.ctx.n_genes = 0
            self.ctx.cell_types = []
            self.ctx.obs_columns = []
            self.ctx.available_embeddings = []
            self.ctx.quality_notes = []
            from scatelier.engine.shared.decision_review import review_project
            from scatelier.engine.shared.project_insights import interpret_project
            self.ctx.overview = interpret_project(analysis_context)
            self.ctx.design_notes = []
            self.ctx.review_notes = review_project(analysis_context, design_notes=self.ctx.design_notes)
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
            from .research_evidence import mt_limits, project_lines, tr
            self.ctx.verified_steps = project_lines(analysis_context)
            self.ctx.qc_limits = ""
            if self.ctx.verified_steps.get("s02_qc"):
                qc = analysis_context.step_results["s02_qc"].get("artifacts") or {}
                limit = mt_limits(qc)
                settings = analysis_context.params.get("s02_qc")
                cap = settings.get("max_mt_percent") if isinstance(settings, dict) else None
                if type(cap) in (int, float) and 0 < cap <= 100:
                    limit = tr(f"Saved Max MT% setting: {cap:g}%. ", f"上次运行的 Max MT% 设置：{cap:g}%。") + limit
                self.ctx.qc_limits = limit.strip()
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

    def _evidence(self, message):
        from .research_evidence import for_question
        direct = model_question(message)
        question = direct if direct is not None else message
        if len(question) > 6000:
            from .research_evidence import Evidence, tr
            return Evidence((tr("Question too long. Split it into shorter requests.",
                                "问题过长，请拆分后再试。"),), blocked=True)
        if not question.strip() or (direct is None and question.startswith("/")):
            return None
        return for_question(question, self.ctx.verified_steps, self.ctx.focused_step,
                            project=not standalone_hypothesis(question) and not permits_plan(message))

    def _selection(self, message):
        from .evidence_routing import selection
        if self._context_identity is None:
            return None
        direct = model_question(message)
        if direct is None:
            if permits_plan(message) or message.lstrip().startswith("/"):
                return None
            direct = message
        if not direct or len(direct) > 6000 or standalone_hypothesis(direct):
            return None
        return selection(direct, self.ctx.focused_step)

    def local_response(self, user_message: str) -> AgentResponse | None:
        """Return a local response for simple commands or beginner basics."""
        from .claim_review import claim_intent, review
        topics = claim_intent(user_message)
        if topics:
            if self.provider == "offline" or model_question(user_message) is None:
                return review(topics, self.ctx)
            return None
        evidence = self._evidence(user_message)
        if (not user_message.lstrip().startswith("/") and len(user_message) <= 6000
                and (self.provider == "offline" or evidence)
                and not (evidence and (evidence.blocked or evidence.external))
                and not standalone_hypothesis(user_message) and not permits_plan(user_message)):
            from .research_evidence import local_question
            answer = local_question(user_message, self.ctx)
            if answer and not (evidence and answer in evidence.lines):
                return AgentResponse(reply=answer)
        if evidence:
            if evidence.blocked or self.provider == "offline" or model_question(user_message) is None:
                return AgentResponse(reply=evidence.report)
            return None
        response = local_assist(user_message, self.ctx)
        if response is None and (route := self._selection(user_message)):
            if self.provider == "offline" or any(not self.ctx.verified_steps.get(s) for s in route.required):
                facts = route.resolve(self.ctx.verified_steps, route.required)
                return AgentResponse(reply=facts.report, local_caution="" if facts.blocked else route.guidance(route.required))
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
        from .assistant_harness import ProviderError, check_qc_intent, looks_like_credential
        if looks_like_credential(user_message):
            raise ProviderError("credential")
        local = self.local_response(user_message)
        if local is not None:
            return local

        from .claim_review import claim_intent, instruction, review
        if topics := claim_intent(user_message):
            try:
                raw = self._request(user_message, claim_prompt=instruction(self.llm_language))
            except ProviderError as exc:
                return review(topics, self.ctx, raw="", error=str(exc))
            except (ValueError, RuntimeError):
                from .research_evidence import tr
                return review(topics, self.ctx, raw="", error=tr("Check model settings.", "请检查模型设置。"))
            return review(topics, self.ctx, raw=raw)
        evidence = self._evidence(user_message)
        if not (evidence and evidence.external) and (route := self._selection(user_message)):
            return self._select_evidence(user_message, route)
        if evidence:
            return self._explain_evidence(user_message, evidence)
        reply = self.chat(user_message)
        try:
            response = parse_agent_response(reply)
            if response.action and (model_question(user_message) is not None or
                                    (response.action.action == "execute_plan" and not permits_plan(user_message))):
                raise ProviderError("format")
            if response.action and response.action.action == "execute_plan":
                check_qc_intent(user_message, response.action.plan)
        except (ValueError, RuntimeError):
            self.ctx.messages.clear()
            raise
        if not response.action:
            from .assistant_harness import interpretation_caution
            response.local_caution = interpretation_caution(user_message, response.reply)
        return response

    def _select_evidence(self, message, route):
        """Select by intent, then bind the result to this turn's checked local snapshot."""
        from .assistant_harness import ProviderError
        from .research_evidence import tr

        records = self.ctx.verified_steps
        raw = error = ""
        try:
            raw = self._request(message, selection=route)
        except ProviderError as exc:
            error = str(exc)
        except (ValueError, RuntimeError):
            error = tr("Check model settings.", "请检查模型设置。")
        chosen, prose = route.parse(raw)
        facts = route.resolve(records, chosen)
        if facts.blocked:
            return AgentResponse(reply="", local_evidence=facts.report, local_caution=error)
        if route.interpretation_allowed(chosen, prose, message):
            return AgentResponse(reply=prose, raw=raw, local_evidence=facts.report)
        return AgentResponse(reply="", local_evidence=facts.report,
                             local_caution=error or route.guidance(chosen))

    def _explain_evidence(self, message, evidence):
        """Keep untrusted responses out of both history and the local calculation."""
        from .assistant_harness import ProviderError, looks_like_credential
        from .research_evidence import tr

        raw = ""
        try:
            raw = self._request(message, evidence)
            parsed = parse_agent_response(raw)
            if not parsed.action and not looks_like_credential(raw):
                explanation = evidence.explanation(parsed.reply, message)
                if explanation:
                    if explanation != parsed.reply:
                        parsed.reply = tr("Model excerpt (not verified): ", "模型解释节选（未经核实）：") + explanation
                    parsed.local_evidence = evidence.report
                    return parsed
        except ProviderError as exc:
            return AgentResponse(reply="", local_evidence=evidence.report, local_caution=str(exc))
        except (ValueError, RuntimeError):
            return AgentResponse(reply="", local_evidence=evidence.report,
                                 local_caution=tr("Check model settings.", "请检查模型设置。"))
        return AgentResponse(reply="", raw="" if looks_like_credential(raw) else raw,
                             local_evidence=evidence.report,
                             local_caution=tr("Model explanation withheld. Only the local calculation is shown.",
                                              "模型解释未通过检查，仅显示本地复算。"))

    def chat(self, user_message: str) -> str:
        from .claim_review import claim_intent
        if claim_intent(user_message):
            response = self.respond(user_message)
            return "\n".join(filter(None, (response.local_evidence, response.reply, response.local_caution)))
        evidence = self._evidence(user_message)
        if evidence:
            return evidence.report
        if self._selection(user_message):
            response = self.respond(user_message)
            return "\n".join(filter(None, (response.local_evidence, response.reply, response.local_caution)))
        return self._request(user_message)

    def _request(self, user_message: str, evidence=None, *, selection=None, claim_prompt="") -> str:
        """Send one bounded request with data separate from the trusted software instructions."""
        from .assistant_harness import ProviderError
        direct = model_question(user_message)
        if direct is not None:
            user_message = direct
        if not user_message.strip() or len(user_message) > 6000:
            raise ProviderError("invalid")
        isolated = direct is not None and standalone_hypothesis(user_message)
        system_prompt = claim_prompt or (selection.instruction(self.llm_language) if selection else
                         build_system_prompt(self.llm_language, read_only=direct is not None))
        if evidence:
            system_prompt += evidence.instruction()
        if isolated:
            system_prompt += (
                "\nThis is a hypothetical design, not a project review. Use only the stated assumptions. "
                "Do not speculate about project status. Give a concise decision, its reason and the requested "
                "design change. A risk is not a predicted outcome: do not infer a probability of significance "
                "or predict how correction will change the signal. State what is unidentifiable instead."
            )
        scoped = evidence or selection or claim_prompt
        history = [] if isolated or scoped else self.ctx.messages[-6:]
        project = {} if isolated or scoped else self.ctx.provider_summary()
        if not any(project.values()) and not scoped:
            project = {}
            system_prompt += "\nNo project evidence was supplied. Do not infer a project state from this."
        prompt = json.dumps({
            "recorded_project": project,
            "previous_turns": [{"role": turn.role, "text": turn.content[:1000]} for turn in history],
            "question": user_message,
        }, ensure_ascii=False)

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

        if scoped:
            return reply
        self.ctx.messages.append(ConversationTurn(role="user", content=user_message))
        self.ctx.messages.append(ConversationTurn(role="assistant", content=reply))
        self.ctx.messages = self.ctx.messages[-6:]
        return reply

    def update_context(self, step_id: str, result_summary: str):
        """Update the agent context after a step completes."""
        if step_id not in self.ctx.completed_steps:
            self.ctx.completed_steps.append(step_id)
        self.ctx.current_step = step_id
        self.ctx.last_result = result_summary

    def reset(self):
        self.ctx = AgentContext(online=self.provider != "offline")
        self._context_identity = None
