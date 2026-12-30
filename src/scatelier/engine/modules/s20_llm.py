"""S20: LLM-Assisted Analysis — AI-powered interpretation and annotation.

Supports multiple backends:
  - Anthropic Claude (via anthropic SDK)
  - OpenAI GPT (via openai SDK)
  - Local models (via Ollama API)

Capabilities:
  1. Interpret DEG results — "these top markers suggest..."
  2. Suggest cell type names from marker genes
  3. Write figure legends
  4. Generate analysis summaries
  5. Answer biological questions about the data
"""

from __future__ import annotations

import os
from typing import Any
from urllib.parse import urlsplit

import anndata

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.utils import ensure_dir


# ===================================================================
# LLM Backend Abstraction
# ===================================================================

# ===================================================================
# LLM Provider Registry — pre-configured base URLs and default models
# ===================================================================

PROVIDERS = {
    "offline": {
        "name": "Offline helper",
        "base_url": "",
        "default_model": "local-rule-based",
        "env_key": "",
        "requires": "",
    },
    "anthropic": {
        "name": "Anthropic Claude",
        "base_url": "",
        "default_model": "claude-sonnet-4-6",
        "env_key": "ANTHROPIC_API_KEY",
        "requires": "anthropic",
    },
    "openai": {
        "name": "OpenAI GPT",
        "base_url": "",
        "default_model": "gpt-5.4-mini",
        "env_key": "OPENAI_API_KEY",
        "requires": "openai",
    },
    "deepseek": {
        "name": "DeepSeek (深度求索)",
        "base_url": "https://api.deepseek.com",
        "default_model": "deepseek-flash",
        "env_key": "DEEPSEEK_API_KEY",
        "requires": "openai",
    },
    "qwen": {
        "name": "Qwen 通义千问 (阿里)",
        "base_url": "https://dashscope.aliyuncs.com/compatible-mode/v1",
        "default_model": "qwen-plus",
        "env_key": "DASHSCOPE_API_KEY",
        "requires": "openai",
    },
    "zhipu": {
        "name": "GLM 智谱清言",
        "base_url": "https://open.bigmodel.cn/api/paas/v4",
        "default_model": "glm-4.7-flash",
        "env_key": "ZHIPUAI_API_KEY",
        "requires": "openai",
    },
    "moonshot": {
        "name": "Moonshot 月之暗面 (Kimi)",
        "base_url": "https://api.moonshot.cn/v1",
        "default_model": "kimi-k3.2-flash",
        "env_key": "MOONSHOT_API_KEY",
        "requires": "openai",
    },
    "ollama": {
        "name": "Ollama (Local)",
        "base_url": "http://localhost:11434",
        "default_model": "llama3",
        "env_key": "",
        "requires": "requests",
    },
}


def _call_llm(
    prompt: str,
    system: str = "You are a bioinformatics assistant helping with single-cell RNA-seq analysis.",
    provider: str = "anthropic",
    model: str = "",
    api_key: str = "",
    base_url: str = "",
    temperature: float = 0.3,
    max_tokens: int = 2000,
) -> str:
    """Unified LLM call across providers.

    All Chinese LLM providers (DeepSeek, Qwen, GLM, Moonshot) use
    OpenAI-compatible APIs — they route through _call_openai with
    pre-configured base URLs.
    """
    provider = provider.lower()
    if provider not in PROVIDERS:
        raise ValueError("Unknown LLM provider.")
    cfg = PROVIDERS[provider]

    # Use default model if not specified
    if not model:
        model = cfg["default_model"]

    if provider == "offline":
        return _call_offline(prompt, system)

    default_url = cfg["base_url"]
    base_url = base_url or default_url
    custom = base_url.rstrip("/") != default_url.rstrip("/")
    if custom:
        target = urlsplit(base_url)
        local = target.hostname in {"localhost", "127.0.0.1", "::1"}
        if (not target.hostname or target.username is not None or target.query or target.fragment
                or not (target.scheme == "https" or (local and target.scheme == "http"))):
            raise ValueError("Use a trusted HTTPS endpoint without embedded credentials, or local HTTP.")
        if provider == "anthropic":
            raise ValueError("This provider does not support custom endpoints.")
        if provider == "ollama" and not local:
            raise ValueError("Ollama is configured as a local provider only.")
    # Credentials belong to one provider, never to an arbitrary server from a project.
    if not api_key and not custom and cfg["env_key"]:
        api_key = os.environ.get(cfg["env_key"], "")
    if provider != "ollama" and (not api_key or api_key == "[redacted]"):
        raise RuntimeError("API key is not configured for this provider and endpoint.")

    from scatelier.engine.assistant_harness import ProviderError, looks_like_credential, provider_error
    if looks_like_credential(model) or looks_like_credential(prompt):
        raise ProviderError("credential")
    if api_key and len(api_key) >= 8 and any(api_key in value for value in (model, prompt, system)):
        raise ProviderError("invalid")
    try:
        if provider == "anthropic":
            text = _call_anthropic(prompt, system, model, api_key, max_tokens)
        elif provider == "ollama":
            text = _call_ollama(prompt, system, model, base_url, max_tokens)
        else:
            text = _call_openai(prompt, system, model, api_key, base_url, max_tokens, temperature)
    except Exception as exc:
        raise provider_error(exc) from None
    if not isinstance(text, str) or not text.strip():
        raise ProviderError("empty")
    if api_key and len(api_key) >= 6:
        text = text.replace(api_key, "[redacted]")
    return text.strip()


def _call_anthropic(prompt, system, model, api_key, max_tokens):
    try:
        import anthropic
    except ImportError:
        raise RuntimeError("anthropic not installed. pip install anthropic")

    import httpx
    with anthropic.Anthropic(api_key=api_key, base_url="https://api.anthropic.com", max_retries=0,
                            http_client=httpx.Client(follow_redirects=False, timeout=60), timeout=60) as client:
        msg = client.messages.create(model=model, max_tokens=max_tokens, system=system,
                                     messages=[{"role": "user", "content": prompt}])
    if msg.stop_reason not in {"end_turn", "stop_sequence"} or any(
        block.type not in {"text", "thinking", "redacted_thinking"} for block in msg.content
    ):
        from scatelier.engine.assistant_harness import ProviderError
        raise ProviderError("truncated" if msg.stop_reason == "max_tokens" else "format")
    return "\n".join(block.text for block in msg.content if block.type == "text")


def _call_openai(prompt, system, model, api_key, base_url, max_tokens, temperature):
    try:
        import openai
    except ImportError:
        raise RuntimeError("openai not installed. pip install openai")

    import httpx
    options = {"max_tokens": max_tokens}
    if not base_url:
        options = {"max_completion_tokens": max_tokens}
        if model.startswith("gpt-5.4"):
            options["reasoning_effort"] = "none"
    elif base_url == PROVIDERS["moonshot"]["base_url"] and model.startswith("kimi-k3"):
        options["reasoning_effort"] = "low"
    elif base_url == PROVIDERS["deepseek"]["base_url"] and model == "deepseek-flash":
        options["extra_body"] = {"thinking": {"type": "disabled"}}
    elif base_url == PROVIDERS["qwen"]["base_url"] and model == "qwen-plus":
        options["extra_body"] = {"enable_thinking": False}
    elif base_url == PROVIDERS["zhipu"]["base_url"] and model == "glm-4.7-flash":
        options["extra_body"] = {"thinking": {"type": "disabled"}}
    elif not model.startswith(("gpt-5", "o1", "o3", "o4", "kimi-")):
        options["temperature"] = temperature
    with openai.OpenAI(api_key=api_key, base_url=base_url or "https://api.openai.com/v1", max_retries=0,
                       http_client=httpx.Client(follow_redirects=False, timeout=60), timeout=60) as client:
        resp = client.chat.completions.create(
            model=model, messages=[{"role": "system", "content": system}, {"role": "user", "content": prompt}],
            **options)
    if not resp.choices:
        return ""
    choice = resp.choices[0]
    if (len(resp.choices) != 1 or choice.finish_reason != "stop" or choice.message.role != "assistant"
            or choice.message.refusal or choice.message.tool_calls or choice.message.function_call):
        from scatelier.engine.assistant_harness import ProviderError
        raise ProviderError("truncated" if choice.finish_reason == "length" else "format")
    return choice.message.content


def _call_ollama(prompt, system, model, base_url, max_tokens):
    try:
        import requests
    except ImportError:
        raise RuntimeError("requests not installed")

    url = f"{base_url or 'http://localhost:11434'}/api/chat"
    with requests.Session() as session:
        session.trust_env = False
        resp = session.post(url, json={
            "model": model,
            "options": {"num_predict": max_tokens},
            "messages": [
                {"role": "system", "content": system},
                {"role": "user", "content": prompt},
            ],
            "stream": False,
        }, timeout=60, allow_redirects=False)
        if resp.is_redirect:
            raise RuntimeError("Local model requests cannot be redirected.")
        resp.raise_for_status()
        payload = resp.json()
        if (payload.get("done") is not True or payload.get("done_reason", "stop") != "stop"
                or payload["message"].get("role") != "assistant" or payload["message"].get("tool_calls")):
            from scatelier.engine.assistant_harness import ProviderError
            raise ProviderError("truncated" if payload.get("done_reason") == "length" else "format")
        return payload["message"]["content"]


def _call_offline(prompt, system):
    text = prompt.strip()
    if "Cells:" in text or "Cell types:" in text:
        return (
            "Offline summary: the dataset has been loaded and basic composition information is available. "
            "Use QC, clustering, marker detection, and annotation results together before making biological claims. "
            "For publication-style interpretation, configure an online LLM provider or Ollama on the Home page."
        )
    if "Genes:" in text:
        genes = text.split("Genes:", 1)[1].split("\n", 1)[0].strip()
        return (
            f"Offline marker note: detected marker list {genes}. "
            "Compare these genes against the built-in marker database and validate with UMAP/dotplot evidence."
        )
    return (
        "Offline helper: I can explain the current workflow and suggest next scAtelier steps without an API key. "
        "Configure a provider for deeper free-text biological interpretation."
    )


def _ranked_marker_genes(adata: anndata.AnnData, limit: int = 20) -> list[str]:
    """Extract unique marker names from Scanpy's structured result array."""
    try:
        names = adata.uns.get("rank_genes_groups", {}).get("names")
        if names is None:
            return []
        values = []
        dtype_names = getattr(getattr(names, "dtype", None), "names", None)
        if dtype_names:
            for group in dtype_names:
                values.extend(names[group][:limit])
        else:
            values.extend(list(names)[:limit])
        genes = []
        for value in values:
            gene = str(value).strip()
            if gene and gene.lower() != "nan" and gene not in genes:
                genes.append(gene)
            if len(genes) >= limit:
                break
        return genes
    except Exception:
        return []


# ===================================================================
# LLM Task Prompts
# ===================================================================

def _prompt_interpret_markers(gene_list: list[str], n_cells: int, context: str = "") -> str:
    genes_str = ", ".join(gene_list[:20])
    return f"""Analyze these top marker genes from a single-cell RNA-seq cluster:

Genes: {genes_str}
Cells in cluster: {n_cells:,}
{context}

Please provide:
1. Likely cell type identity (1-2 sentences)
2. Key supporting evidence from the markers (2-3 specific genes and their known roles)
3. Any alternative possibilities or caveats

Be concise. Use bullet points for evidence."""


def _prompt_suggest_cell_type(markers: dict[str, list[str]]) -> str:
    lines = []
    for ct, genes in markers.items():
        lines.append(f"  {ct}: {', '.join(genes[:6])}")
    return f"""Given these cell type marker gene sets:
{chr(10).join(lines)}

For each set, suggest the most likely broad cell type category (e.g. T cell, B cell, Myeloid, Epithelial, etc.)
and briefly explain your reasoning based on the specific marker genes. Be concise."""


def _prompt_write_figure_legend(figure_type: str, findings: str) -> str:
    return f"""Write a Nature-style figure legend for a {figure_type} from a single-cell RNA-seq study.

Key findings:
{findings}

The legend should:
- Start with a brief title sentence describing what is shown
- Describe the visualization method (UMAP, volcano plot, heatmap, etc.)
- State the main biological findings
- Be 3-5 sentences total
- Use past tense for observations, present for descriptions

Write only the legend text, no additional commentary."""


def _prompt_summarize_analysis(summary_data: str) -> str:
    return f"""Summarize the following single-cell RNA-seq analysis results in 3-4 paragraphs
suitable for a results section:

{summary_data}

Focus on:
- Cell type composition
- Key differentially expressed genes and pathways
- Notable biological findings
- Reproducibility notes

Use scientific language appropriate for a Nature Communications paper."""


# ===================================================================
# Main Module
# ===================================================================

@register
class S20LLMAnalysis(BaseModule):
    """LLM-assisted analysis interpretation.

    Uses Claude/GPT/Ollama to help interpret results, suggest cell types,
    write figure legends, and generate analysis summaries.
    """

    module_id = "s20_llm"
    name = "LLM Analysis"
    description = "AI-powered interpretation using Claude/GPT/Ollama"
    category = "export"
    dependencies = []

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "task": ParamDefinition(
                "task", "LLM Task",
                "choice", default="interpret_markers",
                choices=[
                    "interpret_markers", "suggest_cell_types",
                    "write_figure_legend", "summarize_analysis",
                    "custom_prompt",
                ],
            ),
            "provider": ParamDefinition(
                "provider", "LLM Provider",
                "choice", default="offline",
                choices=["offline", "anthropic", "openai", "deepseek", "qwen", "zhipu", "moonshot", "ollama"],
                help="deepseek/qwen/zhipu/moonshot are OpenAI-compatible Chinese LLMs",
            ),
            "model": ParamDefinition(
                "model", "Model Name",
                "str", default="",
                help="Leave blank for the provider default.",
            ),
            "api_key": ParamDefinition(
                "api_key", "API Key",
                "str", default="",
                help="Leave blank to use env var: DEEPSEEK_API_KEY / DASHSCOPE_API_KEY / ZHIPUAI_API_KEY / MOONSHOT_API_KEY / ANTHROPIC_API_KEY / OPENAI_API_KEY",
                advanced=True,
            ),
            "base_url": ParamDefinition(
                "base_url", "Base URL (override)",
                "str", default="",
                help="Custom HTTPS endpoints require an explicit key. Ollama must be local.",
                advanced=True,
            ),
            "custom_prompt": ParamDefinition(
                "custom_prompt", "Custom Prompt",
                "str", default="",
                help="Prompt text for 'custom_prompt' task",
                advanced=True,
            ),
            "gene_list": ParamDefinition(
                "gene_list", "Gene List (for interpret_markers)",
                "str", default="",
            ),
            "figure_findings": ParamDefinition(
                "figure_findings", "Figure Findings (for legend)",
                "str", default="",
            ),
        }

    def run(
        self,
        adata: anndata.AnnData = None,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        params = params or {}
        task = params.get("task", "interpret_markers")
        provider = params.get("provider", "offline")
        if provider not in PROVIDERS:
            return StepResult.fail([f"Unknown LLM provider: {provider}"])
        model = params.get("model", "") or PROVIDERS[provider]["default_model"]
        api_key = params.get("api_key", "")
        base_url = params.get("base_url", "")

        llm_dir = ensure_dir(f"{output_dir}/20-llm")

        if progress:
            progress.step_start(100, f"Calling {provider}/{model}...")

        try:
            # Build prompt based on task
            if task == "interpret_markers":
                gene_text = params.get("gene_list", "")
                genes = [g.strip() for g in gene_text.replace("\n", ",").split(",") if g.strip()]
                if not genes and adata is not None:
                    genes = _ranked_marker_genes(adata)
                if not genes:
                    return StepResult.fail(["No genes provided. Set gene_list or run DEG first."])
                prompt = _prompt_interpret_markers(genes, adata.n_obs if adata else 0)

            elif task == "suggest_cell_types":
                from scatelier.engine.shared.markers import canonical_markers
                prompt = _prompt_suggest_cell_type(canonical_markers)

            elif task == "write_figure_legend":
                findings = params.get("figure_findings", "")
                if not findings:
                    return StepResult.fail(["No figure findings provided"])
                prompt = _prompt_write_figure_legend("UMAP", findings)

            elif task == "summarize_analysis":
                # Build summary from adata
                if adata is None:
                    return StepResult.fail(["No data loaded"])
                info = f"Cells: {adata.n_obs:,}\nGenes: {adata.n_vars:,}\n"
                if "cell_type" in adata.obs.columns:
                    comp = adata.obs["cell_type"].value_counts().head(10).to_dict()
                    info += f"Cell types: {comp}\n"
                prompt = _prompt_summarize_analysis(info)

            elif task == "custom_prompt":
                prompt = params.get("custom_prompt", "")
                if not prompt:
                    return StepResult.fail(["No custom prompt provided"])

            else:
                return StepResult.fail([f"Unknown task: {task}"])

            # Call LLM
            response = _call_llm(
                prompt=prompt,
                model=model,
                provider=provider,
                api_key=api_key,
                base_url=base_url,
            )

            # Save
            result_path = os.path.join(llm_dir, f"{task}_{provider}.md")
            prompt_preview = prompt[:500] + ("..." if len(prompt) > 500 else "")
            with open(result_path, "w", encoding="utf-8") as f:
                f.write(f"# LLM Analysis: {task}\n\n")
                f.write(f"**Model:** {provider}/{model}\n\n")
                f.write(f"**Prompt:**\n```\n{prompt_preview}\n```\n\n")
                f.write(f"**Response:**\n\n{response}\n")

            if progress:
                progress.step_complete(f"LLM response: {len(response)} chars")

            return StepResult.ok(
                adata=adata,
                data_changed=False,
                messages=[f"LLM ({provider}/{model}): {len(response)} chars"],
                artifacts={
                    "response": response,
                    "result_md": os.path.basename(result_path),
                    "task": task,
                    "model": f"{provider}/{model}",
                },
            )

        except Exception as e:
            return StepResult.fail([f"LLM call failed: {e}"])
