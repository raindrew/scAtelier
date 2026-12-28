"""S19: Export the saved branch's results, metadata and provenance, not matrices."""

from __future__ import annotations

import os
import hashlib
import re
import tempfile
import zipfile
from datetime import datetime
from importlib.metadata import distributions
from pathlib import Path
from typing import Any
from uuid import uuid4

import anndata as _anndata

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.export_archive import (
    collect_scripts, copy_results, export_state, portable_snapshot, sha256, write_json, write_metadata,
)
from scatelier.engine.methods import render_methods
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import get_module, register
from scatelier.engine.runs import ATTEMPTS, source_output_root
from scatelier.engine.shared.i18n import get_language, t

from scatelier.engine.citations import candidate_references, generate_bibtex


def _expected_batch_skip(module_id, item):
    if (module_id != "s07_batch" or item.get("status") != "skipped" or not item.get("success")
            or item.get("warnings") or item.get("errors")):
        return False
    info = item.get("artifacts") or {}
    if info.get("correction_performed") is not False:
        return False
    return ((info.get("batch_status") == "pass_through" and info.get("n_batches") == 1)
            or (info.get("batch_status") == "skipped" and info.get("batch_enabled") is False))


def _without_diagnostics(record):
    """Keep progress and failure details on the local machine, including retries."""
    summary = dict(record)
    for field in ("messages", "warnings", "errors"):
        if field in summary:
            summary[field.removesuffix("s") + "_count"] = len(summary.pop(field) or [])
    return summary


def _without_assistant_content(state):
    """Export status only. Prompts and model replies also occur in metrics and attempts."""
    def status_only(records):
        records = dict(records or {})
        if "s20_llm" in records:
            item = records["s20_llm"]
            records["s20_llm"] = {key: item[key] for key in ("status", "success") if key in item}
        return records

    plugin = dict(state.get("plugin_data") or {})
    if ATTEMPTS in plugin:
        plugin[ATTEMPTS] = {key: _without_diagnostics(item)
                            for key, item in status_only(plugin[ATTEMPTS]).items()}
    return {**state, "step_results": status_only(state.get("step_results")),
            "params": {k: v for k, v in (state.get("params") or {}).items() if k != "s20_llm"},
            "plugin_data": plugin}


def _detect_installed_packages() -> dict[str, str]:
    """Read local distribution metadata without a subprocess or source URLs."""
    return {dist.metadata["Name"].lower(): dist.version for dist in distributions() if dist.metadata.get("Name")}


def _generate_bibtex(installed: dict[str, str], state=None) -> str:
    return generate_bibtex(installed, state)


def _analysis_summary(snapshot, adata, upstream, warnings):
    steps = snapshot["step_results"]
    annotation = steps.get("s10_annotation", {}).get("artifacts") or {}
    trained = str(annotation.get("sklearn_training", ""))
    runtime = str(annotation.get("sklearn_runtime", ""))
    model_note = []
    # Only emit structured version identifiers, never the raw warning text.
    version = r"[0-9][0-9a-zA-Z.+-]{0,39}"
    if re.fullmatch(version, runtime) and re.fullmatch(rf"{version}(?:, {version})?", trained):
        model_note.append("- " + t("Model trained with scikit-learn {trained}; runtime {runtime}. Review predictions.").format(
            trained=trained, runtime=runtime))
    if get_language() == "zh":
        labels = {"success": "Complete", "failed": "Failed", "warning": "Completed with warnings", "skipped": "Skipped"}
        statuses = "\n".join(f"- {k}: {t(labels.get(v.get('status'), 'Unknown'))}"
                             for k, v in sorted(steps.items())) or "- 暂无记录"
        review = [f"- {k}: {v['warning_count']} 条（详见本地项目）"
                  for k, v in steps.items() if v.get("warning_count")]
        branch = snapshot["branch_name"]
        if branch == "Main" and snapshot["active_branch"] == "main":
            branch = t("Main")
        ranking = ("\n\n## 标记基因排序\nall_markers.csv 按 Wilcoxon 得分排序（双侧时取绝对值）。"
                   "top_markers.csv 按 log2 倍数变化的绝对值排序，每群最多 10 个。"
                   "极小的 P 值可能因数值下溢记为 0，不代表真实概率为零。"
                   "具体检验与排序设置见 marker_provenance.json。" if "s09_markers" in steps else "")
        return (
            f"# scAtelier 分析结果\n\n日期：{datetime.now().isoformat()}\n\n"
            f"分支：{branch} ({snapshot['active_branch']})\n\n"
            f"细胞数：{adata.n_obs if adata is not None else '无数据'}\n\n"
            f"特征数：{adata.n_vars if adata is not None else '无数据'}\n\n"
            f"## 步骤记录\n{statuses}\n\n## 归档范围\n"
            "本归档是结果快照，不是可重新打开的项目或可执行的复现包。"
            "不含表达矩阵和源数据，请保留原始项目和输入文件。仅收录当前有效步骤已登记的结果，"
            "不含未登记或已失效的产物。快照不代表独立生物学验证。助手分析仅记录状态。\n\n"
            "如有细胞和特征元数据、UMAP 或 tSNE 坐标，则一同收录。快照使用项目相对路径或省略路径。"
            "分享前请检查结果、标识符、元数据、自由文本及可选脚本。已遮盖已知凭据字段，但不保证全面脱敏。"
            "参考文献是已安装工具的候选引用，不代表实际使用。\n\n"
            "## 需复核的上游步骤\n" + ("\n".join(f"- {note}" for note in upstream) or "- 无") +
            "\n\n## 分析警告记录\n" + ("\n".join(review) or "- 无") + ranking +
            ("\n\n## 环境兼容性\n" + "\n".join(model_note) if model_note else "") +
            "\n\n## 归档警告\n" + ("\n".join(f"- {warning}" for warning in warnings) or "- 无") + "\n"
        )
    statuses = "\n".join(f"- {key}: {value.get('status', 'unknown')}" for key, value in sorted(snapshot["step_results"].items())) or "- No recorded steps"
    review = [f"- {key}: {result['warning_count']} (see local project)"
              for key, result in steps.items() if result.get("warning_count")]
    ranking = ("\n\n## Marker ranking\nall_markers.csv: Wilcoxon score (absolute for two-sided ranking). "
               "top_markers.csv: 10 per cluster by absolute log2 fold change. "
               "Very small P values can underflow to 0; these are not exact zero probabilities. "
               "See marker_provenance.json for the run-specific ordering."
               if "s09_markers" in steps else "")
    return (
        f"# scAtelier Results\n\nDate: {datetime.now().isoformat()}\n\n"
        f"Branch: {snapshot['branch_name']} ({snapshot['active_branch']})\n\n"
        f"Cells: {adata.n_obs if adata is not None else 'N/A'}\n\nFeatures: {adata.n_vars if adata is not None else 'N/A'}\n\n"
        f"## Recorded Steps\n{statuses}\n\n## Scope\n"
        "This is a results snapshot, not a reopenable project or an executable reproduction. "
        "Expression matrices and source data are not included. Keep the original project and source files. "
        "Only registered results of current completed steps are collected; unregistered and invalidated outputs are excluded. "
        "The snapshot records existing results, not independent biological validation. "
        "Only status is included for the assistant analysis step.\n\n"
        "Cell/feature metadata and UMAP/tSNE coordinates are included when available. "
        "Snapshot paths are project-relative or omitted. Review copied results, identifiers, metadata, free text "
        "and optional scripts before sharing. Known credential fields are redacted; "
        "this is not a general privacy or secret-removal tool. Citations are candidates for installed tools, not proof of usage.\n\n"
        "## Upstream Steps to Review\n" + ("\n".join(f"- {note}" for note in upstream) or "- None") +
        "\n\n## Recorded Analysis Warnings\n" + ("\n".join(review) or "- None") +
        ranking +
        ("\n\n## Compatibility\n" + "\n".join(model_note) if model_note else "") +
        "\n\n## Export Warnings\n" + ("\n".join(f"- {warning}" for warning in warnings) or "- None") + "\n"
    )


@register
class S19Export(BaseModule):
    """Export results for one saved analysis branch in a checked, standalone ZIP."""

    module_id = "s19_export"
    name = "Export Archive"
    description = "Export current-branch figures, tables, labels, parameters and provenance"
    category = "export"
    dependencies = []

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "include_source": ParamDefinition(
                "include_source", "Include Project Scripts",
                "bool", default=False, advanced=True,
            ),
            "include_citations": ParamDefinition(
                "include_citations", "Include BibTeX Citations",
                "bool", default=True, advanced=True,
            ),
            "include_params": ParamDefinition(
                "include_params", "Include Parameter Snapshot",
                "bool", default=True, advanced=True,
            ),
            "project_dir": ParamDefinition(
                "project_dir", "Project Directory",
                "str", default="", advanced=True,
            ),
        }

    def run(
        self,
        adata: _anndata.AnnData = None,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        from scatelier.engine.project_io import project_lock

        project, _, _ = export_state(output_dir, str((params or {}).get("project_dir", "") or ""))
        with project_lock(project):
            return self._run_export(adata, params, output_dir, progress)

    def _run_export(self, adata=None, params=None, output_dir="", progress=None):
        params = params or {}
        if progress:
            progress.step_start(100, "Building export archive...")
        project, state, original = export_state(output_dir, str(params.get("project_dir", "") or ""))
        state = _without_assistant_content(state)
        source_output = source_output_root(output_dir)
        parent = Path(output_dir).resolve() / "19-export"
        parent.mkdir(parents=True, exist_ok=True)
        name = f"export-{datetime.now():%Y%m%d-%H%M%S}-{uuid4().hex[:8]}"
        destination = parent / name
        installed = _detect_installed_packages()
        artifacts = {"output_dir": str(destination), "archive": str(destination / "analysis_bundle.zip"),
                     "summary": str(destination / "analysis_summary.md"), "manifest": str(destination / "result_manifest.json"),
                     "versions": str(destination / "package_versions.txt")}
        warnings = []
        with tempfile.TemporaryDirectory(prefix=".building-", dir=parent) as temporary:
            stage = Path(temporary)
            copied, issues = copy_results(state, source_output, stage, project)
            if issues:
                warnings.append(t("Some registered results are missing or excluded; see result_manifest.json.") + f" ({len(issues)})")
            problem_steps = [key for key, item in state.get("step_results", {}).items()
                             if key != self.module_id and item.get("status") in {"failed", "skipped", "warning"}
                             and not _expected_batch_skip(key, item)]
            failed_attempts = [key for key, item in state.get("plugin_data", {}).get("analysis_attempts", {}).items()
                               if key != self.module_id and item.get("status") in {"failed", "interrupted"}]
            if failed_attempts:
                warnings.append(t("The latest attempt failed. Showing the previous saved result."))
            labels = {"failed": "Failed", "warning": "Completed with warnings", "skipped": "Skipped"}
            upstream = []
            for key in problem_steps:
                module = get_module(key)
                name = t(module.name) if module else key
                status = state["step_results"][key]["status"]
                upstream.append(f"{name}: {t(labels[status])}")
            artifacts["upstream_notes"] = upstream
            artifacts["upstream_statuses"] = {k: state["step_results"][k]["status"] for k in problem_steps}
            if progress:
                progress.step_progress(40, "Results collected")
            write_metadata(adata, stage)
            snapshot = {key: state.get(key) for key in (
                "project_name", "active_branch", "branch_name", "revision", "completed_steps", "step_results",
                "samples", "plugin_data", "checkpoint_paths", "browse_source", "browse_overlay",
            )}
            steps = {}
            for key, value in (snapshot["step_results"] or {}).items():
                if key == self.module_id:
                    continue
                steps[key] = _without_diagnostics(value)
            snapshot["step_results"] = steps
            snapshot.update(project_dir=str(project), output_dir=str(source_output))
            snapshot["completed_steps"] = [key for key in state.get("completed_steps", []) if key != self.module_id]
            if params.get("include_params", True):
                snapshot["params"] = state.get("params", {})
                write_json(stage / "parameters.json", portable_snapshot({
                    "analysis_parameters": state.get("params", {}), "step_results": snapshot["step_results"],
                    "samples": state.get("samples", []), "export_options": params,
                }, project))
                artifacts["params"] = str(destination / "parameters.json")
            else:
                snapshot["step_results"] = {key: {field: value for field, value in summary.items() if field != "params"}
                                            for key, summary in snapshot["step_results"].items()}
            snapshot = portable_snapshot(snapshot, project)
            write_json(stage / "project_snapshot.json", snapshot)
            if params.get("include_params", True):
                for lang, filename in (("en", "Methods.en.md"), ("zh", "Methods.zh-CN.md")):
                    (stage / filename).write_text(render_methods(snapshot, installed, lang=lang), encoding="utf-8")
                    artifacts[f"methods_{lang}"] = str(destination / filename)
            (stage / "package_versions.txt").write_text("\n".join(f"{pkg}=={version}" for pkg, version in sorted(installed.items())) + "\n", encoding="utf-8")
            if params.get("include_citations", True):
                (stage / "citations.bib").write_text("% DOI-verified candidate citations; check actual methods and resource references.\n\n" + _generate_bibtex(installed, state), encoding="utf-8")
                write_json(stage / "citation_evidence.json", candidate_references(installed, state))
                artifacts["citations"] = str(destination / "citations.bib")
                artifacts["citation_evidence"] = str(destination / "citation_evidence.json")
            if params.get("include_source", False):
                collect_scripts(project, stage / "project_scripts.zip", source_output)
                artifacts["project_scripts_zip"] = str(destination / "project_scripts.zip")
            (stage / "analysis_summary.md").write_text(
                _analysis_summary(snapshot, adata, upstream, warnings), encoding="utf-8",
            )
            records = {item["path"]: item for item in copied}
            for path in sorted(stage.rglob("*")):
                if path.is_file():
                    relative = path.relative_to(stage).as_posix()
                    records.setdefault(relative, {"path": relative, "kind": "snapshot"})
                    records[relative].update(bytes=path.stat().st_size, sha256=sha256(path))
            manifest = {
                "format_version": 1, "branch_id": state["active_branch"], "branch_name": state["branch_name"],
                "project_revision": state.get("revision", ""), "expression_matrices_included": False,
                "source_manifest_sha256": hashlib.sha256(original).hexdigest(),
                "files": list(records.values()), "issues": issues,
                "checksum_scope": "All payload files except result_manifest.json and the outer analysis_bundle.zip",
            }
            write_json(stage / "result_manifest.json", portable_snapshot(manifest, project))
            with zipfile.ZipFile(stage / "analysis_bundle.zip", "w", zipfile.ZIP_DEFLATED, allowZip64=True) as archive:
                for path in sorted(stage.rglob("*")):
                    if path.is_file() and path.name != "analysis_bundle.zip":
                        archive.write(path, path.relative_to(stage).as_posix())
                archive_files = len(archive.infolist())
            if (project / "project.scatelier").read_bytes() != original:
                raise RuntimeError("The project changed while exporting. Reopen it and export the saved branch again.")
            if progress:
                progress.step_progress(95, "Archive checked")
            os.replace(stage, destination)
        if progress:
            progress.step_complete(f"Export: {archive_files} files")
        return StepResult.ok(
            adata=adata, data_changed=False, artifacts=artifacts, warnings=warnings,
            messages=[t("Results archive saved: {path}").format(path=artifacts["archive"]),
                      t("Expression matrices are not included; keep the original project and source files.")],
            metrics={"result_files": len(copied), "missing_or_excluded_files": len(issues),
                     "archive_files": archive_files, "archive_bytes": Path(artifacts["archive"]).stat().st_size},
        )
