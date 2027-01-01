"""Preflight checks before running an analysis module."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
from typing import Any, Optional

from scatelier.engine.shared.i18n import get_language, t


MODULE_DISPLAY_NAMES = {
    "s01_load": "Load Multi-Sample Data",
    "s02_qc": "Quality Control",
    "s02_ambient": "Ambient RNA Correction",
    "s03_doublets": "Doublet Detection",
    "s04_filter": "Filter Cells",
    "s05_normalize": "Normalization + HVG",
    "s06_cell_cycle": "Cell Cycle Scoring",
    "s07_batch": "Batch Correction",
    "s08_clustering": "Clustering + UMAP",
    "s09_markers": "Marker Gene Detection",
    "s10_annotation": "Cell Type Annotation",
    "s12_subcluster": "Subcluster Analysis",
    "s13_deg": "Differential Expression",
    "s14_gsea": "GSEA Enrichment",
    "s16_trajectory": "Trajectory Inference",
    "s17_cellchat": "Cell Communication",
    "s18_knk": "scTenifoldKnk Virtual KO",
    "s19_export": "Export Archive",
}


@dataclass
class DependencyStatus:
    """One Python dependency and how it affects the desktop app."""

    import_name: str
    package_name: str
    installed: bool
    required: bool
    purpose: str
    install_hint: str = ""
    version: str = ""


@dataclass
class EnvironmentReport:
    """Project-wide runtime readiness summary shown on Home and to the AI assistant."""

    dependencies: list[DependencyStatus] = field(default_factory=list)
    llm_provider: str = ""
    llm_ready: bool = False
    llm_message: str = ""

    @property
    def required_missing(self) -> list[DependencyStatus]:
        return [d for d in self.dependencies if d.required and not d.installed]

    @property
    def optional_missing(self) -> list[DependencyStatus]:
        return [d for d in self.dependencies if not d.required and not d.installed]

    @property
    def ready(self) -> bool:
        return not self.required_missing


REQUIRED_DEPENDENCIES = [
    ("scanpy", "scanpy", "Core single-cell analysis engine", "pip install scanpy"),
    ("anndata", "anndata", "AnnData project data format", "pip install anndata"),
    ("numpy", "numpy", "Numerical matrix operations", "pip install numpy"),
    ("pandas", "pandas", "Tables and metadata handling", "pip install pandas"),
    ("scipy", "scipy", "Sparse matrices and statistics", "pip install scipy"),
    ("matplotlib", "matplotlib", "Figure generation", "pip install matplotlib"),
    ("PySide6", "PySide6", "Native desktop GUI", "pip install PySide6"),
    ("plotly", "plotly", "Large-data WebGL viewer", "pip install 'plotly>=6,<7'"),
]

OPTIONAL_DEPENDENCIES = [
    ("scrublet", "scrublet", "Doublet detection", "pip install scrublet"),
    ("harmonypy", "harmonypy", "Harmony batch correction", "pip install harmonypy"),
    ("bbknn", "bbknn", "BBKNN batch-balanced neighbor graph", "pip install bbknn"),
    ("celltypist", "celltypist", "Reference-based cell type annotation", "pip install celltypist"),
    ("pydeseq2", "pydeseq2", "Pseudobulk differential expression", "pip install pydeseq2"),
    ("liana", "liana", "Ligand-receptor communication analysis", "pip install liana"),
    ("gseapy", "gseapy", "GSEA enrichment", "pip install gseapy"),
    ("sklearn", "scikit-learn", "Metrics and machine-learning utilities", "pip install scikit-learn"),
    ("statsmodels", "statsmodels", "Statistical models and multiple testing", "pip install statsmodels"),
    ("scTenifold", "scTenifoldpy", "scTenifoldKnk virtual knockout", "pip install scTenifoldpy==0.2.0"),
]


def check_environment(
    provider: str = "",
    api_key: str = "",
    include_optional: bool = True,
) -> EnvironmentReport:
    """Return a fast, side-effect-free readiness report for the installed runtime."""
    deps: list[DependencyStatus] = []
    for import_name, package_name, purpose, hint in REQUIRED_DEPENDENCIES:
        deps.append(_dependency_status(import_name, package_name, True, purpose, hint))
    if include_optional:
        for import_name, package_name, purpose, hint in OPTIONAL_DEPENDENCIES:
            deps.append(_dependency_status(import_name, package_name, False, purpose, hint))

    llm_ready, llm_message = check_llm_readiness(provider=provider, api_key=api_key)
    return EnvironmentReport(
        dependencies=deps,
        llm_provider=provider,
        llm_ready=llm_ready,
        llm_message=llm_message,
    )


def check_llm_readiness(provider: str = "", api_key: str = "") -> tuple[bool, str]:
    """Check whether the selected model provider has enough configuration to run."""
    provider = (provider or "").strip() or "offline"
    if provider == "offline":
        return True, "Offline helper selected; no API key is required."
    try:
        from scatelier.engine.modules.s20_llm import PROVIDERS
    except Exception as exc:
        return False, f"LLM provider registry could not be loaded: {exc}"
    cfg = PROVIDERS.get(provider)
    if cfg is None:
        return False, f"Unknown LLM provider: {provider}"
    required_import = cfg.get("requires", "")
    if required_import and find_spec(required_import) is None:
        return False, f"{provider} needs the '{required_import}' Python package."
    if provider == "ollama":
        return True, "Ollama client is ready; server connectivity is checked when a message is sent."
    env_key = cfg.get("env_key", "")
    credential = (api_key or (env_key and os.environ.get(env_key, "")) or "").strip()
    if credential and credential != "[redacted]":
        return True, (f"{provider} 已配置；实际连通性请用测试连接确认。" if get_language() == "zh"
                      else f"{provider} is configured. Use Test connection to verify access.")
    if get_language() == "zh":
        return False, f"请在首页填写 {provider} 密钥，或配置环境变量 {env_key}。"
    return False, f"{provider} needs an API key on Home or in ${env_key}."


def format_environment_report(report: EnvironmentReport, max_optional: int = 8) -> str:
    """Format a concise beginner-readable environment report."""
    zh = get_language() == "zh"
    lines = []
    if report.ready:
        lines.append("核心运行环境：已就绪。" if zh else "Core runtime: ready.")
    else:
        missing = ", ".join(d.package_name for d in report.required_missing)
        lines.append(
            f"核心运行环境：缺少必要依赖：{missing}。"
            if zh else f"Core runtime: missing required packages: {missing}."
        )
    ai_state = "已配置" if report.llm_ready else "仅离线/本地能力"
    if not zh:
        ai_state = "ready" if report.llm_ready else "offline/local only"
    lines.append(
        (f"AI 助手：{ai_state}" if zh else f"AI assistant: {ai_state}")
        + (f" ({report.llm_message})" if report.llm_message else "")
    )
    optional = report.optional_missing[:max_optional]
    if optional:
        lines.append("当前不可用的可选功能：" if zh else "Optional features currently unavailable:")
        for dep in optional:
            lines.append(f"- {dep.purpose}: {dep.package_name} ({dep.install_hint})")
    else:
        lines.append("可选功能依赖：全部检测到。" if zh else "Optional feature dependencies: all detected.")
    return "\n".join(lines)


def _dependency_status(
    import_name: str,
    package_name: str,
    required: bool,
    purpose: str,
    install_hint: str,
) -> DependencyStatus:
    installed = find_spec(import_name) is not None
    detected_version = ""
    if installed:
        try:
            detected_version = version(package_name)
        except PackageNotFoundError:
            detected_version = ""
        except Exception:
            detected_version = ""
    return DependencyStatus(
        import_name=import_name,
        package_name=package_name,
        installed=installed,
        required=required,
        purpose=purpose,
        install_hint=install_hint,
        version=detected_version,
    )


@dataclass
class PreflightResult:
    """Outcome of checking whether a module can run now."""

    ready: bool = True
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    missing_dependencies: list[str] = field(default_factory=list)
    missing_r_packages: list[str] = field(default_factory=list)

    def add_error(self, message: str) -> None:
        self.ready = False
        self.errors.append(message)

    def add_warning(self, message: str) -> None:
        self.warnings.append(message)


def check_module_packages(module: Any, params: Optional[dict[str, Any]] = None, *,
                          missing_r_packages: Optional[list[str]] = None) -> tuple[list[str], list[str]]:
    """Return blocking and non-blocking package issues for the selected method."""
    params = params or {}
    module_id = getattr(module, "module_id", "")
    required: list[tuple[tuple[str, ...], str]] = []
    optional: list[tuple[tuple[str, ...], str]] = []

    if module_id == "s03_doublets":
        required.append((("scrublet",), "Install scrublet before detecting doublets. Untested cells cannot be labeled as singlets."))
    elif module_id == "s08_clustering":
        required.append((("igraph",), "Install igraph before clustering."))
        required.append((("leidenalg",), "Install leidenalg before clustering."))
    elif module_id == "s02_ambient":
        required.append((("igraph",), "Install igraph for the preliminary SoupX clusters."))
    elif module_id == "s07_batch" and params.get("batch_enabled", True):
        method = str(params.get("batch_method", "Harmony"))
        if "Harmony" in method:
            required.append((("harmonypy",), "Install harmonypy or disable batch correction."))
        elif "BBKNN" in method:
            required.append((("bbknn",), "Install bbknn or choose Harmony."))
    elif module_id == "s10_annotation" and params.get("method") in {
        "celltypist", "pbmc_reference", "rare_immune", "immune_transfer"
    }:
        required.append((("celltypist",), "Install celltypist or choose marker scoring."))
    elif module_id == "s11_modules" and params.get("score_method", "scanpy") == "aucell":
        required.append((("decoupler",), "From the source directory, install the AUCell dependencies with python -m pip install '.[programs]'."))
    elif module_id == "s14_gsea":
        required.append((("gseapy",), "Install gseapy to run enrichment."))
    elif module_id == "s07_assess":
        required.append((("scib",), "From the source directory run python -m pip install '.[quality]' before assessing integration. The selected backend is never silently replaced."))
    elif module_id == "s13_deg" and params.get("test_method", "pseudobulk") == "pseudobulk":
        required.append((("pydeseq2",), "Install pydeseq2 or choose Wilcoxon."))
    elif module_id == "s18_knk":
        required.append((("scTenifold", "scTenifoldpy"), "Install scTenifoldpy==0.2.0 to run virtual knockout."))
    elif module_id == "s17_cellchat":
        if params.get("run_liana", True):
            optional.append((("liana",), "Requested LIANA cannot complete without its package; illustrative Python LR is a separate backend, not a replacement."))

    errors = []
    warnings = []
    if module_id == "s07_assess":
        import sys
        if sys.version_info < (3, 11):
            errors.append("Integration assessment requires Python 3.11 or newer and scatelier[quality].")
    if module_id == "s11_modules" and params.get("score_method") == "aucell":
        import sys
        if sys.version_info < (3, 11):
            errors.append("AUCell requires Python 3.11 or newer and the optional scatelier[programs] dependencies.")
    if module_id == "s02_ambient":
        from scatelier.engine.rbridge.environment import check_r_environment, missing_packages, REQUIRED_R_PACKAGES
        from scatelier.engine.rbridge.manager import RManager
        runtime = RManager()
        status = check_r_environment(runtime.r_path, packages=REQUIRED_R_PACKAGES["soupx"])
        missing = missing_packages(status, "soupx")
        if missing:
            if not runtime.available:
                errors.append(t("SoupX needs R. Install R from https://cran.r-project.org and try again."))
            else:
                errors.append(t("Missing R packages: {packages}").format(packages=", ".join(missing)))
                if missing_r_packages is not None:
                    missing_r_packages.extend(missing)
    for names, hint in required:
        if not any(find_spec(name) is not None for name in names):
            errors.append(f"Missing package: {' or '.join(names)}. {hint}")
    for names, hint in optional:
        if not any(find_spec(name) is not None for name in names):
            warnings.append(f"Optional package missing: {' or '.join(names)}. {hint}")
    return errors, warnings


def check_module_ready(
    module: Any,
    context: Any,
    params: Optional[dict[str, Any]] = None,
) -> PreflightResult:
    """Check data, upstream steps, and optional runtime packages."""
    result = PreflightResult()

    if context is None or getattr(context, "adata", None) is None:
        result.add_error(t("No data loaded. Set up your project first."))
        return result
    module_id = getattr(module, "module_id", "")
    if hasattr(context, "rerun_input_error"):
        error = context.rerun_input_error(module_id)
        if error:
            result.add_error(error)
    if module_id == "s02_qc" and params and "qc_batch_key" in params:
        from scatelier.engine.shared.qc import validate_sample_column
        try:
            validate_sample_column(context.adata, params)
        except ValueError as exc:
            result.add_error(str(exc))
    if module_id == "s10_annotation":
        from scatelier.engine.shared.input_profile import reference_error
        error = reference_error(context.adata, (params or {}).get("method"))
        if error:
            result.add_error(error)
    if module_id in {"s02_qc", "s03_doublets"}:
        load = getattr(context, "step_results", {}).get("s01_load", {})
        profile = load.get("artifacts", {}).get("input_profile", {})
        if profile.get("counts") in {"non_counts", "unavailable"}:
            result.add_error(t("QC needs raw counts in X or layers['counts']."))
        if module_id == "s03_doublets" and profile.get("assay") == "plate":
            result.add_warning(t("Plate assay: review whether doublet filtering applies."))
    if module_id == "s07_assess" and not (params or {}).get("label_key"):
        result.add_error(t("Select a reviewed cell-type column before assessing integration."))
    if getattr(context.adata, "isbacked", False) and module_id not in {"s19_export", "s20_llm", "s08_clustering", "s07_assess", "s14_gsea"}:
        if module_id != "s13_deg" or (params or {}).get("test_method", "pseudobulk") not in {"pseudobulk", "cell_proportions"}:
            result.add_error("This project reads expression on demand. Use the interactive viewer or replicate-level pseudobulk, or reload in memory before preprocessing.")
            return result

    if module_id in {"s07_batch", "s13_deg"}:
        from scatelier.engine.shared.decision_review import plan_warnings
        for warning in plan_warnings(context.adata, module_id, params):
            result.add_warning(warning)
    dependencies = module.required_steps(context.adata) if hasattr(module, "required_steps") else list(getattr(module, "dependencies", []) or [])
    if module_id == "s16_trajectory" and (params or {}).get("method", "DPT") == "DPT":
        if not (params or {}).get("root_celltype") and not (params or {}).get("root_cell_id"):
            result.add_error(t("Select a biologically justified root group before running DPT; no root was guessed."))
    if getattr(context.adata, "isbacked", False) and module_id == "s13_deg":
        dependencies = []
    if module_id == "s14_gsea" and getattr(context, "params", {}).get("s13_deg", {}).get("test_method") == "cell_proportions":
        result.add_error(t("GSEA requires gene-expression results, not cell-proportion results."))
    if getattr(context.adata, "isbacked", False) and module_id == "s08_clustering":
        dependencies = ["s01_load"]
        result.add_warning(t("Large-data mode fits a reference subset and projects all cells. It does not run all-cell Leiden/UMAP, doublet or batch correction."))
    if getattr(module, "module_id", "") == "s04_filter" and (params or {}).get("filter_doublets", True):
        dependencies.append("s03_doublets")
    missing = [dep for dep in dependencies if not context.is_complete(dep)]
    if missing:
        result.missing_dependencies = missing
        result.add_error(f"{t('Run required steps first')}: " + ", ".join(_module_names(missing)))

    optional_packages = dict(getattr(module, "optional_packages", {}) or {})
    for package, hint in optional_packages.items():
        if find_spec(package) is None:
            suffix = f" {hint}" if hint else ""
            result.add_warning(f"{t('Optional package')} '{package}' {t('is not installed')}.{suffix}")

    package_errors, package_warnings = check_module_packages(module, params, missing_r_packages=result.missing_r_packages)
    for message in package_errors:
        result.add_error(message)
    for message in package_warnings:
        result.add_warning(message)

    return result


def validate_module_params(module: Any, params: dict[str, Any]) -> list[str]:
    """Validate runtime params against a module's ParamDefinition objects."""
    errors: list[str] = []
    definitions = module.parameters() if hasattr(module, "parameters") else {}
    for key, value in (params or {}).items():
        definition = definitions.get(key)
        if definition is None:
            continue
        error = definition.validate(value)
        if error:
            errors.append(error)
    return errors


def _module_names(module_ids: list[str]) -> list[str]:
    try:
        from scatelier.engine.registry import get_module, load_builtin_modules
        load_builtin_modules()
    except Exception:
        return module_ids

    names = []
    for module_id in module_ids:
        module = get_module(module_id)
        names.append(getattr(module, "name", MODULE_DISPLAY_NAMES.get(module_id, module_id)) if module else MODULE_DISPLAY_NAMES.get(module_id, module_id))
    return names
