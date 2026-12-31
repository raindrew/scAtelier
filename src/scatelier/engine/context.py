"""Analysis context — holds all state for a single project session."""

from __future__ import annotations

import json
import os
import copy
import logging
import time
from uuid import uuid4
from dataclasses import dataclass, field
from pathlib import Path
from contextlib import nullcontext
from typing import Any, Optional

import anndata


def _read_checkpoint(path):
    data = anndata.read_h5ad(path)
    # Older scAtelier checkpoints encoded untested cells as negative.
    if "scatelier_doublets" in data.uns and {"doublet_status", "predicted_doublet"} <= set(data.obs):
        missing = data.obs["doublet_status"].astype(str) != "tested"
        if missing.any():
            calls = data.obs["predicted_doublet"].astype("boolean")
            data.obs["predicted_doublet"] = calls.mask(missing)
    return data


@dataclass
class AnalysisContext:
    """Central state container for an analysis project.

    Holds the AnnData object(s), completed step tracking, parameter
    overrides, and project metadata. Metadata is serialized to JSON while
    AnnData checkpoints are stored on disk.
    """

    # ---- Project identity ----
    project_dir: str = ""
    project_name: str = ""
    output_dir: str = ""

    # ---- Data ----
    adata: Optional[anndata.AnnData] = None
    browse_source: str = ""
    browse_overlay: str = ""
    sub_adata: dict[str, anndata.AnnData] = field(default_factory=dict)
    # e.g. {"sc": ..., "t_cells": ..., "myeloid": ...}

    # ---- Sample metadata ----
    samples: list[dict[str, Any]] = field(default_factory=list)
    # Each: {"name": str, "data_path": str, "data_type": str, "group": str}

    # ---- Execution state ----
    completed_steps: set[str] = field(default_factory=set)
    step_results: dict[str, dict[str, Any]] = field(default_factory=dict)
    # Stores serializable parts of StepResult (not adata)

    # ---- Parameters ----
    params: dict[str, dict[str, Any]] = field(default_factory=dict)
    # Per-module overrides: {"s02_qc": {"min_genes": 600}}

    # ---- Checkpoint tracking ----
    checkpoint_paths: dict[str, str] = field(default_factory=dict)
    # {"after_qc": "checkpoints/after_qc.h5ad", ...}

    # ---- Plugin state ----
    plugin_data: dict[str, Any] = field(default_factory=dict)
    active_branch: str = "main"
    branches: dict[str, dict[str, Any]] = field(default_factory=dict)
    revision: str = ""

    # ---- Constants ----
    CHECKPOINT_DIR = "checkpoints"
    FILTER_INPUT = "before_filter"
    PRE_FILTER_STEPS = {"s02_qc", "s02_ambient", "s03_doublets", "s04_filter"}

    def __post_init__(self):
        self.configure_expression_cache()

    def configure_expression_cache(self):
        if self.project_dir and hasattr(self.adata, "set_cache_directory"):
            self.adata.set_cache_directory(Path(self.project_dir) / "cache" / "gene-vectors")

    # ========================================================================
    # Step tracking
    # ========================================================================

    def mark_complete(self, module_id: str, result_summary: dict[str, Any]) -> None:
        """Record a completed step. Kept for compatibility with older callers."""
        summary = dict(result_summary or {})
        summary.setdefault("success", True)
        summary.setdefault("status", "success")
        self.completed_steps.add(module_id)
        self.step_results[module_id] = summary

    def record_step_result(
        self,
        module_id: str,
        result: Any,
        params: Optional[dict[str, Any]] = None,
        checkpoint_label: Optional[str] = None,
    ) -> dict[str, Any]:
        """Store the serializable part of a StepResult in one consistent shape."""
        from scatelier.runtime import analysis_environment

        success = bool(getattr(result, "success", False))
        messages = list(getattr(result, "messages", []) or [])
        warnings = list(getattr(result, "warnings", []) or [])
        errors = list(getattr(result, "errors", []) or [])
        artifacts = dict(getattr(result, "artifacts", {}) or {})
        metrics = dict(getattr(result, "metrics", {}) or {})

        for key, value in artifacts.items():
            if key in metrics:
                continue
            if isinstance(value, (str, int, float, bool)):
                metrics[key] = value

        status = getattr(result, "status", "") or (
            "failed" if not success else "warning" if warnings else "success"
        )
        if success and warnings and status == "success":
            status = "warning"

        summary = {
            "environment": analysis_environment(),
            "success": success,
            "status": status,
            "messages": messages,
            "warnings": warnings,
            "errors": errors,
            "artifact_keys": list(artifacts.keys()),
            "metrics": metrics,
            "params": params or {},
            "data_changed": bool(getattr(result, "data_changed", True)),
        }
        saved_artifacts = {}
        used_bytes = 0
        for key, value in artifacts.items():
            try:
                encoded = json.dumps(value, allow_nan=False)
            except (TypeError, ValueError):
                continue
            size = len(encoded.encode("utf-8"))
            if size <= 128 * 1024 and used_bytes + size <= 512 * 1024:
                saved_artifacts[key] = json.loads(encoded)
                used_bytes += size
        summary["artifacts"] = saved_artifacts
        from scatelier.engine.export_archive import redact
        safe_params = redact(params or {})
        summary["params"] = safe_params
        self.params[module_id] = safe_params
        if checkpoint_label:
            summary["checkpoint"] = checkpoint_label

        self.step_results[module_id] = summary
        if success and status != "skipped":
            self.completed_steps.add(module_id)
            if module_id == "s01_load":
                self.plugin_data.pop("interactive_annotations", None)
            if module_id == "s02_ambient" and "s02_qc" in self.completed_steps:
                self.record_step_result("s02_qc", result, params=self.params.get("s02_qc", {}))
        else:
            self.completed_steps.discard(module_id)
        return summary

    def record_step_failure(self, module_id: str, errors: list[str] | str) -> dict[str, Any]:
        """Record a failed step without marking it complete."""
        error_list = [errors] if isinstance(errors, str) else list(errors)
        summary = {
            "success": False,
            "status": "failed",
            "messages": [],
            "warnings": [],
            "errors": error_list,
            "artifact_keys": [],
            "metrics": {},
            "params": {},
        }
        self.completed_steps.discard(module_id)
        self.step_results[module_id] = summary
        return summary

    def step_status(self, module_id: str) -> str:
        if self.latest_attempt(module_id).get("status") in {"failed", "interrupted"}:
            return "failed"
        result = self.step_results.get(module_id, {})
        return str(result.get("status", "success" if module_id in self.completed_steps else "pending"))

    def latest_attempt(self, module_id):
        return self.plugin_data.get("analysis_attempts", {}).get(module_id, {})

    def is_complete(self, module_id: str) -> bool:
        return module_id in self.completed_steps

    def is_ready(self, dependencies: list[str]) -> bool:
        """Check if all dependencies are satisfied."""
        return all(dep in self.completed_steps for dep in dependencies)

    def downstream_steps(self, module_id: str) -> set[str]:
        """Find transitive dependents without changing project state."""
        try:
            from scatelier.engine.registry import list_modules, load_builtin_modules

            load_builtin_modules()
            modules = list_modules()
        except Exception:
            return set()

        invalidated: set[str] = set()
        frontier = {module_id}
        while frontier:
            next_frontier = set()
            for module in modules:
                candidate = getattr(module, "module_id", "")
                dependencies = set(getattr(module, "dependencies", []) or [])
                dependencies.update(getattr(module, "optional_dependencies", []) or [])
                if candidate == module_id or candidate in invalidated:
                    continue
                if dependencies & frontier:
                    invalidated.add(candidate)
                    next_frontier.add(candidate)
            frontier = next_frontier

        if module_id != "s19_export" and any(module.module_id == module_id for module in modules):
            invalidated.add("s19_export")
        affected = invalidated | {module_id}
        if {"s10_annotation", "s12_subcluster"} & affected:
            group = self._panel_group()
            if ("s10_annotation" in affected and group in {"cell_type", "celltype_curated"}) or (
                    "s12_subcluster" in affected and self._subset_group(group)):
                invalidated.add("s15_genepanel")
        return invalidated

    @staticmethod
    def _subset_group(group):
        return group == "cell_type_fine" or group.startswith(("scatelier_cell_type__", "subtype_sub_", "leiden_sub_"))

    def _panel_group(self):
        panel = self.step_results.get("s15_genepanel", {})
        params = panel.get("params", {})
        if params.get("output_type") == "umap":
            return ""
        return str(panel.get("artifacts", {}).get("group_column", params.get("celltype_col", "cell_type")))

    def invalidate_downstream(self, module_id: str) -> set[str]:
        """Clear completion state for every transitive dependent of a rerun step."""
        invalidated = self.downstream_steps(module_id)
        self._invalidate_steps(invalidated)
        return invalidated

    def _invalidate_steps(self, invalidated):
        self.completed_steps.difference_update(invalidated)
        for candidate in invalidated:
            self.step_results.pop(candidate, None)
            attempts = self.plugin_data.get("analysis_attempts", {})
            if candidate in attempts:
                from datetime import datetime, timezone
                attempts[candidate] = {"status": "invalidated", "started_at": datetime.now(timezone.utc).isoformat()}

    def assign_cluster_name(self, key, cluster, name, expected_basis):
        with self.operation():
            return self._assign_cluster_name(key, cluster, name, expected_basis)

    def _assign_cluster_name(self, key, cluster, name, expected_basis):
        """Save a reviewed name transactionally without copying the expression matrix."""
        from datetime import datetime, timezone
        from scatelier.engine.shared.annotation_state import (
            annotation_column, annotation_uns, annotation_names, apply_annotation_names, cluster_basis,
        )
        if self.adata is None or not self.project_dir:
            raise ValueError("Create or open a project before saving cluster names.")
        if not self.checkpoint_paths and not self.browse_source:
            raise ValueError("Save the loaded dataset before naming clusters, so the project can restore its annotations.")
        name, cluster = str(name).strip(), str(cluster)
        if not name or len(name) > 160 or any(ord(char) < 32 for char in name):
            raise ValueError("Cell-type names must contain 1-160 printable characters.")
        basis = cluster_basis(self.adata, key)
        if basis != expected_basis:
            raise ValueError("Clusters changed since this annotation view opened. Reopen it and review markers before naming the new clusters.")
        if cluster not in set(self.adata.obs[key].dropna().astype(str)):
            raise ValueError("The selected cluster is no longer present.")
        names, status = annotation_names(self.adata, self.plugin_data, key, basis)
        if status == "current" and names.get(cluster) == name:
            return names
        previous = copy.deepcopy(self.plugin_data.get("interactive_annotations", {}).get(key, {}))
        names[cluster] = name
        snapshot = {field: copy.deepcopy(getattr(self, field)) for field in (
            "plugin_data", "completed_steps", "step_results", "revision", "branches",
        )}
        column, uns_key = annotation_column(key), annotation_uns(key)
        old_column = self.adata.obs[column].copy() if column in self.adata.obs else None
        old_uns = copy.deepcopy(self.adata.uns.get(uns_key))
        old_obs_columns = self.adata.obs.columns.copy()
        removed_fields = []
        try:
            self.plugin_data.setdefault("interactive_annotation_history", []).append({
                "at": datetime.now(timezone.utc).isoformat(), "cluster_key": key, "cluster": cluster,
                "name": name, "previous_names": previous, "previous_status": status, "basis": basis,
            })
            self.plugin_data.setdefault("interactive_annotations", {})[key] = names
            self.plugin_data.setdefault("interactive_annotation_bases", {})[key] = basis
            if not str(key).startswith("leiden_sub_"):
                self.plugin_data["interactive_annotation_key"] = key
            apply_annotation_names(self.adata, names, basis)
            source = "s10_annotation"
            invalidated = self.downstream_steps(source)
            group = self._panel_group()
            subset = str(key).startswith("leiden_sub_")
            if group == column or (not subset and self._subset_group(group)):
                invalidated.add("s15_genepanel")
            else:
                invalidated.discard("s15_genepanel")
            if subset:
                # A reviewed subset name can feed any annotation consumer,
                # but does not invalidate the subset's own grouping/coordinates.
                invalidated.discard("s12_subcluster")
            self._invalidate_steps(invalidated)
            from scatelier.engine.shared.derived_state import (
                ANNOTATION_OUTPUTS, ANNOTATION_INVALIDATIONS, apply_annotation_invalidations,
            )
            pending = set(self.plugin_data.get(ANNOTATION_INVALIDATIONS, ()))
            pending.update(invalidated & ANNOTATION_OUTPUTS)
            self.plugin_data[ANNOTATION_INVALIDATIONS] = sorted(pending)
            removed_fields = apply_annotation_invalidations(self.adata, self.plugin_data)
            self.save_project_file()
        except Exception:
            if removed_fields:
                from scatelier.engine.shared.derived_state import restore_derived_state
                restore_derived_state(self.adata, removed_fields)
            for attr, value in snapshot.items():
                setattr(self, attr, value)
            if old_column is None:
                self.adata.obs.drop(columns=[column], inplace=True, errors="ignore")
            else:
                self.adata.obs[column] = old_column
            if old_uns is None:
                self.adata.uns.pop(uns_key, None)
            else:
                self.adata.uns[uns_key] = old_uns
            self.adata.obs = self.adata.obs.loc[:, old_obs_columns]
            raise
        return names

    # ========================================================================
    # Checkpoints
    # ========================================================================

    def checkpoint_path(self, label: str) -> Path:
        if label in self.checkpoint_paths:
            return self._resolve_checkpoint(self.checkpoint_paths[label])
        return Path(self.project_dir) / self.CHECKPOINT_DIR / f"{label}.h5ad"

    def save_checkpoint(self, label: str) -> None:
        """Save current adata to a named checkpoint."""
        if self.adata is None:
            return
        if getattr(self.adata, "isbacked", False):
            self.browse_source = str(self.adata.filename)
            if not getattr(self.adata, "_needs_overlay", False):
                self.browse_overlay = ""
                return
        if not label or label in {".", ".."} or "/" in label or "\\" in label:
            raise ValueError("Checkpoint labels must be simple file names.")
        backed = getattr(self.adata, "isbacked", False)
        if not backed:
            self.browse_source = ""
            self.browse_overlay = ""
        cp = Path(self.project_dir) / self.CHECKPOINT_DIR / f"{label}__{uuid4().hex[:12]}.h5ad"
        cp.parent.mkdir(parents=True, exist_ok=True)
        temp_cp = cp.with_suffix(".h5ad.tmp")
        try:
            if backed:
                overlay = anndata.AnnData(obs=self.adata.obs.copy(), var=self.adata.var.copy(),
                                         obsm=dict(self.adata.obsm), uns=dict(self.adata.uns))
                overlay.uns["_scatelier_source_sha256"] = self.adata.source_digest()
                overlay.write_h5ad(temp_cp, compression="gzip")
            else:
                self.adata.write_h5ad(temp_cp)
            with temp_cp.open("rb") as saved:
                os.fsync(saved.fileno())
            os.replace(temp_cp, cp)
        finally:
            temp_cp.unlink(missing_ok=True)
        self.checkpoint_paths.pop(label, None)
        self.checkpoint_paths[label] = str(Path(self.CHECKPOINT_DIR) / cp.name)
        if backed:
            self.browse_overlay = self.checkpoint_paths[label]

    def commit_result(self, module_id, result, params=None, persist=True, keep_last=1):
        with self.operation() if persist else nullcontext():
            return self._commit_result(module_id, result, params, persist, keep_last)

    def operation(self):
        from scatelier.engine.project_io import project_operation

        return project_operation(self.project_dir, self.revision) if self.project_dir else nullcontext()

    def rerun_input_error(self, module_id):
        if module_id not in self.PRE_FILTER_STEPS or not self.is_complete("s04_filter"):
            return None
        if self.FILTER_INPUT not in self.checkpoint_paths or not self.checkpoint_path(self.FILTER_INPUT).is_file():
            from scatelier.engine.shared.i18n import t
            return t("The unfiltered checkpoint is unavailable. Reopen a branch saved before filtering or reload the original data.")

    def _analysis_input(self, module_id):
        if module_id in self.PRE_FILTER_STEPS and self.is_complete("s04_filter"):
            # Read into a separate object. The current branch stays intact until commit.
            return _read_checkpoint(self.checkpoint_path(self.FILTER_INPUT))
        return self.adata

    def execute_module(self, module, params=None, progress=None, *, persist=True, before_commit=None, log_message=None,
                       preflight_warnings=()):
        """Own the saved revision before computation, output writes and commit."""
        from scatelier.engine.progress import AnalysisCancelled, ProgressTracker
        from scatelier.engine.runs import (
            ATTEMPTS, attempt, begin_run, bind_artifacts, finish_run, isolated_outputs, recover_runs,
        )

        params = params or {}
        with self.operation():
            error = self.rerun_input_error(module.module_id)
            if error:
                from scatelier.engine.base import StepResult
                return StepResult.fail([error])

            tracker = progress if isinstance(progress, ProgressTracker) else None
            saved = persist and self.project_dir

            def run_step(output):
                if tracker:
                    tracker.check_cancelled()
                data = self._analysis_input(module.module_id)
                if not saved and tracker and tracker.cancelled and data is self.adata and data is not None:
                    data = data.copy()
                shape = getattr(data, "shape", None)
                result = module.run(adata=data, params=params, output_dir=output, progress=progress)
                if tracker:
                    tracker.check_cancelled()
                if preflight_warnings:
                    result.warnings = list(dict.fromkeys([*preflight_warnings, *result.warnings]))
                    if result.status == "success":
                        result.status = "warning"
                if shape and module.module_id != "s01_load":
                    result.artifacts.setdefault("input_shape", list(shape))
                if result.adata is not None and hasattr(result.adata, "shape"):
                    result.artifacts.setdefault("output_shape", list(result.adata.shape))
                return result

            if not saved:
                try:
                    result = run_step(self.output_dir)
                    if result.success and before_commit:
                        before_commit()
                    self.commit_result(module.module_id, result, params=params, persist=False)
                    return result
                except AnalysisCancelled:
                    raise
                except Exception as exc:
                    self.invalidate_downstream(module.module_id)
                    self.record_step_failure(module.module_id, str(exc))
                    raise
            if not self.output_dir:
                self.output_dir = str(Path(self.project_dir) / "outputs")
            recover_runs(self)
            needs_base = self.adata is not None and not self.checkpoint_paths and not self.browse_source
            if needs_base or not (Path(self.project_dir) / "project.scatelier").exists() or not self.revision:
                paths, browse, overlay = dict(self.checkpoint_paths), self.browse_source, self.browse_overlay
                try:
                    if needs_base:
                        self.save_checkpoint("before_analysis")
                    self.save_project_file()
                except Exception:
                    created = set(self.checkpoint_paths.values()) - set(paths.values())
                    self.checkpoint_paths, self.browse_source, self.browse_overlay = paths, browse, overlay
                    for path in created:
                        self._remove_checkpoint_file(path)
                    raise
            directory, record = begin_run(self, module.module_id, params)
            record["warnings"] = list(preflight_warnings)
            try:
                started = time.perf_counter()
                with isolated_outputs(self.output_dir, directory, self):
                    result = run_step(str(directory))
                record["warnings"] = list(result.warnings)
                result.metrics.setdefault("execution_seconds", round(time.perf_counter() - started, 6))
                result.metrics.update(analysis_run_id=record["run_id"], run_output_dir=str(directory))
                bind_artifacts(result, directory, module.module_id)
                if result.success:
                    if before_commit:
                        before_commit()
                    if tracker:
                        tracker.check_cancelled()
                    self.plugin_data.setdefault(ATTEMPTS, {})[module.module_id] = attempt(
                        {**record, "status": result.status, "errors": []}, directory)
                    self.commit_result(module.module_id, result, params=params, persist=persist)
                    record["warnings"] = list(result.warnings)
            except AnalysisCancelled:
                # Close the journal first so recovery cannot mistake a stop for a crash.
                try:
                    finish_run(directory, record, "cancelled")
                finally:
                    self._restore_saved_state()
                raise
            except Exception as exc:
                self._restore_failed_run(directory, record, [str(exc)], log_message)
                raise
            if not result.success:
                self._restore_failed_run(directory, record, result.errors, log_message, result)
                return result
            try:
                finish_run(directory, record, self.step_status(module.module_id), revision=self.revision)
            except OSError as exc:
                logging.getLogger(__name__).warning("Saved analysis; run record will be recovered on reopen: %s", exc)
            return result

    def _restore_saved_state(self):
        try:
            restored = type(self)._load_project_file(self.project_dir, self.active_branch)
        except Exception as exc:
            if getattr(self.adata, "isbacked", False):
                self.adata.close()
            self.adata = None
            raise RuntimeError("Saved data could not be restored. Reopen the project before continuing; no new result was committed.") from exc
        previous_data = self.adata
        self.__dict__.update(restored.__dict__)
        if previous_data is not self.adata and getattr(previous_data, "isbacked", False):
            previous_data.close()

    def _restore_failed_run(self, directory, record, errors, log_message=None, diagnostic_result=None):
        from scatelier.engine.runs import ATTEMPTS, attempt, finish_run
        self._restore_saved_state()
        failed = {**record, "status": "failed", "errors": list(errors)}
        self.plugin_data.setdefault(ATTEMPTS, {})[record["module_id"]] = attempt(failed, directory)
        if record["module_id"] not in self.completed_steps:
            if diagnostic_result is not None:
                self.record_step_result(record["module_id"], diagnostic_result, record.get("parameters", {}))
            else:
                self.record_step_failure(record["module_id"], errors)
        try:
            finish_run(directory, record, "failed", errors)
            self.save_project_file()
        except OSError as exc:
            logging.getLogger(__name__).warning("Could not save failed attempt; saved results remain intact: %s", exc)
            if log_message:
                log_message(f"Could not save failure status: {exc}")
        if log_message:
            from scatelier.engine.shared.i18n import t
            log_message(t("Analysis failed. Previous saved results were restored."))

    def _commit_result(self, module_id, result, params=None, persist=True, keep_last=1):
        """Commit metadata before deleting old data; failed saves preserve disk recovery.

        This does not roll back in-place matrix mutations or module output files.
        """
        snapshot = {key: copy.deepcopy(getattr(self, key)) for key in (
            "checkpoint_paths", "completed_steps", "step_results", "params", "plugin_data", "browse_source",
            "browse_overlay", "branches", "revision", "samples",
        )}
        previous_data = self.adata
        removed_fields = []
        old_files = set(snapshot["checkpoint_paths"].values())
        started = time.perf_counter()
        created_file = None
        try:
            invalidated = self.invalidate_downstream(module_id)
            checkpoint = None
            if result.success:
                if result.adata is not None:
                    self.adata = result.adata
                if module_id == "s01_load":
                    self.checkpoint_paths.clear()
                    self.browse_source = self.browse_overlay = ""
                    for key in ("interactive_annotations", "interactive_annotation_key",
                                "interactive_annotation_bases", "interactive_annotation_history"):
                        self.plugin_data.pop(key, None)
                    self.samples = copy.deepcopy(result.artifacts.get("sample_definitions", []))
                if result.status != "skipped":
                    from scatelier.engine.shared.derived_state import ANNOTATION_INVALIDATIONS
                    pending = set() if module_id == "s01_load" else set(self.plugin_data.get(ANNOTATION_INVALIDATIONS, ()))
                    pending.discard(module_id)
                    if pending:
                        self.plugin_data[ANNOTATION_INVALIDATIONS] = sorted(pending)
                    else:
                        self.plugin_data.pop(ANNOTATION_INVALIDATIONS, None)
                if self.adata is not None:
                    from scatelier.engine.shared.derived_state import discard_derived_state
                    removed_fields = discard_derived_state(
                        self.adata, module_id, invalidated, snapshot["completed_steps"],
                    )
                    if removed_fields:
                        result.data_changed = True
                        result.metrics["invalidated_data_fields"] = len(removed_fields)
                if self.adata is not None and getattr(result, "data_changed", True):
                    from scatelier.engine.shared.annotation_state import restore_interactive_annotations
                    annotation_status = restore_interactive_annotations(self.adata, self.plugin_data)
                    if annotation_status in {"outdated", "unverified"}:
                        from scatelier.engine.shared.i18n import t
                        result.warnings.append(t("Saved cluster names no longer match this grouping. They remain in project metadata; review markers before naming the new clusters."))
                self.configure_expression_cache()
                changed = (result.adata is not None or bool(removed_fields)) and getattr(result, "data_changed", True)
                initial = not self.checkpoint_paths and self.adata is not None
                if persist and self.project_dir and self.adata is not None and (changed or initial):
                    if module_id == "s04_filter" and self.checkpoint_paths:
                        if self.FILTER_INPUT not in self.checkpoint_paths:
                            # Pin the existing full matrix, without another large write.
                            self.checkpoint_paths[self.FILTER_INPUT] = self.checkpoint_paths[self.latest_checkpoint_label()]
                    elif module_id in self.PRE_FILTER_STEPS:
                        self.checkpoint_paths.pop(self.FILTER_INPUT, None)
                    self.save_checkpoint(module_id)
                    if module_id in self.checkpoint_paths:
                        checkpoint = module_id
                        created_file = self.checkpoint_paths[module_id]
            # Metadata-only results retain the existing data checkpoint.
            if persist and self.project_dir:
                labels = list(self.checkpoint_paths)[-max(1, int(keep_last)):]
                self.checkpoint_paths = {k: v for k, v in self.checkpoint_paths.items()
                                         if k == self.FILTER_INPUT or k in labels}
            result.metrics.setdefault("data_save_seconds", round(time.perf_counter() - started, 6))
            summary = self.record_step_result(module_id, result, params=params, checkpoint_label=checkpoint)
            if persist and self.project_dir:
                self.save_project_file()
        except Exception:
            # A write can succeed before its final cleanup raises. Never delete
            # a checkpoint already referenced by the authoritative manifest.
            committed = None
            run_id = result.metrics.get("analysis_run_id")
            if persist and run_id:
                try:
                    payload = json.loads((Path(self.project_dir) / "project.scatelier").read_text())
                    if payload.get("step_results", {}).get(module_id, {}).get("metrics", {}).get("analysis_run_id") == run_id:
                        committed = payload
                except (OSError, ValueError):
                    pass
            if committed is not None:
                self.revision, self.branches = committed["revision"], committed["branches"]
                logging.getLogger(__name__).warning("Analysis was committed before save cleanup reported an error.")
            else:
                if removed_fields:
                    from scatelier.engine.shared.derived_state import restore_derived_state
                    restore_derived_state(self.adata, removed_fields)
                for key, value in snapshot.items():
                    setattr(self, key, value)
                self.adata = previous_data
                if result.adata is not previous_data and getattr(result.adata, "isbacked", False):
                    result.adata.close()
                if created_file and created_file not in old_files:
                    self._remove_checkpoint_file(created_file)
                raise
        if result.success and module_id == "s01_load":
            self.sub_adata.clear()
            if self.adata is not previous_data and getattr(previous_data, "isbacked", False):
                previous_data.close()
        if persist and self.project_dir:
            for obsolete in old_files - set(self.checkpoint_paths.values()):
                self._remove_checkpoint_file(obsolete)
        return summary

    def _remove_checkpoint_file(self, value):
        path = self._resolve_checkpoint(value)
        root = (Path(self.project_dir) / self.CHECKPOINT_DIR).resolve()
        if not path.resolve().is_relative_to(root):
            return
        for branch in self.to_dict()["branches"].values():
            source = branch.get("state", {}).get("browse_source")
            if source and Path(source).resolve() == path.resolve():
                return
            if any(self._resolve_checkpoint(item).resolve() == path.resolve()
                   for item in branch.get("state", {}).get("checkpoint_paths", {}).values()):
                return
        try:
            path.unlink(missing_ok=True)
        except OSError as exc:
            logging.getLogger(__name__).warning("Could not remove old checkpoint %s: %s", path, exc)

    def _resolve_checkpoint(self, value: str) -> Path:
        path = Path(value)
        return path if path.is_absolute() else Path(self.project_dir) / path


    def prune_checkpoints(self, keep_last: int = 1) -> None:
        """Keep only the newest checkpoints to avoid runaway disk use."""
        keep_last = max(int(keep_last), 0)
        labels = list(self.checkpoint_paths.keys())
        if keep_last <= 0:
            remove_labels = labels
        else:
            remove_labels = labels[:-keep_last]
        for label in remove_labels:
            if label == self.FILTER_INPUT and keep_last:
                continue
            cp = self.checkpoint_paths.pop(label, None)
            if cp:
                self._remove_checkpoint_file(cp)

    def load_checkpoint(self, label: str) -> Optional[anndata.AnnData]:
        """Load adata from a named checkpoint."""
        cp = self.checkpoint_paths.get(label)
        resolved = self._resolve_checkpoint(cp) if cp else None
        if resolved and resolved.exists():
            self.adata = _read_checkpoint(resolved)
            from scatelier.engine.shared.derived_state import apply_annotation_invalidations
            apply_annotation_invalidations(self.adata, self.plugin_data)
            return self.adata
        return None

    def latest_checkpoint_label(self) -> Optional[str]:
        """Return the label of the most recent checkpoint."""
        if not self.checkpoint_paths:
            return None
        # Return last added (ordering preserved in Python 3.7+)
        return list(self.checkpoint_paths.keys())[-1]

    # ========================================================================
    # Sub-AnnData management
    # ========================================================================

    def add_sub_adata(self, key: str, adata: anndata.AnnData) -> None:
        """Store a subset AnnData (e.g. SC, T cells, Myeloid)."""
        self.sub_adata[key] = adata

    def get_sub_adata(self, key: str) -> Optional[anndata.AnnData]:
        return self.sub_adata.get(key)

    # ========================================================================
    # Project serialization
    # ========================================================================

    def to_dict(self) -> dict[str, Any]:
        """Serialize metadata to a JSON-safe dict (excludes AnnData objects)."""
        data = {
            "project_dir": self.project_dir,
            "project_name": self.project_name,
            "output_dir": self.output_dir,
            "samples": self.samples,
            "completed_steps": sorted(self.completed_steps),
            "step_results": self.step_results,
            "params": self.params,
            "checkpoint_paths": self.checkpoint_paths,
            "sub_adata_keys": list(self.sub_adata.keys()),
            "plugin_data": self.plugin_data,
            "browse_source": str(self.adata.filename) if getattr(self.adata, "isbacked", False) else self.browse_source,
            "browse_overlay": self.browse_overlay,
        }
        branches = copy.deepcopy(self.branches)
        branch = branches.setdefault(self.active_branch, {"name": "Main", "parent": None})
        branch["state"] = copy.deepcopy(data)
        return {**data, "branches": branches, "active_branch": self.active_branch, "revision": self.revision}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "AnalysisContext":
        """Restore context from a JSON-safe dict (AnnData loaded separately)."""
        ctx = cls(
            project_dir=data.get("project_dir", ""),
            project_name=data.get("project_name", ""),
            output_dir=data.get("output_dir", ""),
            samples=data.get("samples", []),
            params=data.get("params", {}),
            checkpoint_paths=data.get("checkpoint_paths", {}),
            plugin_data=data.get("plugin_data", {}),
            browse_source=data.get("browse_source", ""),
            browse_overlay=data.get("browse_overlay", ""),
            active_branch=data.get("active_branch", "main"),
            branches=data.get("branches", {}),
            revision=data.get("revision", ""),
        )
        ctx.completed_steps = set(data.get("completed_steps", []))
        ctx.step_results = data.get("step_results", {})
        from scatelier.engine.shared.annotation_state import migrate_annotation_parameters
        migrate_annotation_parameters(ctx.params)
        return ctx

    def save_project_file(self) -> None:
        """Write project.scatelier JSON to the project directory."""
        from scatelier.engine.project_io import write_manifest
        payload = write_manifest(self.project_dir, self.to_dict(), self.revision)
        self.revision = payload["revision"]
        self.branches = payload["branches"]

    @classmethod
    def load_project_file(cls, project_dir: str, branch_id: Optional[str] = None) -> "AnalysisContext":
        from scatelier.engine.project_io import project_lock

        path = Path(project_dir) / "project.scatelier"
        if not path.exists():
            raise FileNotFoundError(f"Project file not found: {path}")
        with project_lock(project_dir):
            return cls._load_project_file(project_dir, branch_id)

    @classmethod
    def _load_project_file(cls, project_dir: str, branch_id: Optional[str] = None) -> "AnalysisContext":
        """Load context from a project.scatelier file."""
        path = Path(project_dir) / "project.scatelier"
        if not path.exists():
            raise FileNotFoundError(f"Project file not found: {path}")
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        if branch_id is not None:
            branch = data.get("branches", {}).get(branch_id)
            if branch is None:
                if branch_id != "main" or data.get("branches"):
                    raise ValueError("Analysis branch not found.")
            else:
                data = {**branch["state"], "branches": data["branches"], "active_branch": branch_id,
                        "revision": data.get("revision", "")}
        ctx = cls.from_dict(data)
        # A project folder is portable. Rebase old absolute paths when the
        # folder has been moved or opened on another machine.
        selected_dir = Path(project_dir).resolve()
        old_outputs = Path(ctx.output_dir or Path(ctx.project_dir) / "outputs")
        try:
            output_relative = old_outputs.relative_to(Path(ctx.project_dir))
        except ValueError:
            output_relative = Path("outputs")
        new_outputs = selected_dir / output_relative

        def rebase_paths(value, source, destination):
            if isinstance(value, dict):
                return {key: rebase_paths(item, source, destination) for key, item in value.items()}
            if isinstance(value, list):
                return [rebase_paths(item, source, destination) for item in value]
            if isinstance(value, str):
                candidate = Path(value)
                if candidate.is_absolute() and candidate.is_relative_to(source):
                    return str(destination / candidate.relative_to(source))
            return value

        for summary in ctx.step_results.values():
            for key in ("artifacts", "metrics"):
                if key in summary:
                    summary[key] = rebase_paths(summary[key], old_outputs, new_outputs)
        old_project = Path(ctx.project_dir)
        ctx.params = rebase_paths(ctx.params, old_project, selected_dir)
        ctx.samples = rebase_paths(ctx.samples, old_project, selected_dir)
        ctx.plugin_data = rebase_paths(ctx.plugin_data, old_project, selected_dir)
        if ctx.browse_source and Path(ctx.browse_source).is_absolute() and Path(ctx.browse_source).is_relative_to(old_project):
            ctx.browse_source = str(selected_dir / Path(ctx.browse_source).relative_to(old_project))
        ctx.project_dir = str(selected_dir)
        ctx.output_dir = str(new_outputs)
        rebased_paths = {}
        for label, stored in ctx.checkpoint_paths.items():
            stored_path = Path(stored)
            local = selected_dir / cls.CHECKPOINT_DIR / stored_path.name
            if local.exists():
                rebased_paths[label] = str(Path(cls.CHECKPOINT_DIR) / local.name)
            else:
                rebased_paths[label] = stored
        ctx.checkpoint_paths = rebased_paths
        if ctx.browse_source:
            from scatelier.engine.storage import open_backed
            ctx.adata = open_backed(ctx.browse_source)
            ctx.configure_expression_cache()
            metadata_path = ctx.params.get("s01_load", {}).get("cell_metadata", "")
            try:
                if ctx.browse_overlay:
                    overlay = anndata.read_h5ad(ctx._resolve_checkpoint(ctx.browse_overlay))
                    digest = overlay.uns.pop("_scatelier_source_sha256", "")
                    if not digest or digest != ctx.adata.source_digest():
                        from scatelier.engine.shared.i18n import t
                        raise ValueError(t("Cannot verify saved reference results against this matrix. Reimport the original file into a new project and rerun clustering."))
                    if not overlay.obs_names.equals(ctx.adata.obs_names) or not overlay.var_names.equals(ctx.adata.var_names):
                        raise ValueError("Saved analysis metadata does not match the source matrix.")
                    ctx.adata.obs, ctx.adata.var = overlay.obs, overlay.var
                    ctx.adata.obsm, ctx.adata.uns = dict(overlay.obsm), dict(overlay.uns)
                    ctx.adata._needs_overlay = True
                if len(ctx.samples) == 1:
                    from scatelier.engine.shared.samples import apply_sample_defaults
                    apply_sample_defaults(ctx.adata, ctx.samples[0], ctx.params.get("s01_load", {}).get("raw_data_path"))
                if metadata_path:
                    from scatelier.engine.shared.samples import apply_cell_metadata
                    apply_cell_metadata(ctx.adata, metadata_path)
                from scatelier.engine.shared.derived_state import apply_annotation_invalidations
                apply_annotation_invalidations(ctx.adata, ctx.plugin_data)
                from scatelier.engine.shared.annotation_state import restore_interactive_annotations
                restore_interactive_annotations(ctx.adata, ctx.plugin_data)
            except Exception:
                ctx.adata.close()
                raise
            from scatelier.engine.runs import recover_runs
            recover_runs(ctx)
            return ctx
        # Restore AnnData from latest checkpoint
        label = ctx.latest_checkpoint_label()
        if label:
            if ctx.load_checkpoint(label) is None:
                from scatelier.engine.shared.i18n import t
                raise FileNotFoundError(t("Saved dataset is missing for checkpoint '{label}'.").format(label=label))
        if ctx.adata is not None:
            from scatelier.engine.shared.annotation_state import restore_interactive_annotations
            restore_interactive_annotations(ctx.adata, ctx.plugin_data)
        from scatelier.engine.runs import recover_runs
        recover_runs(ctx)
        return ctx

    def create_branch(self, name: str) -> str:
        if not self.project_dir:
            raise ValueError("Create or open a project before creating analysis branches.")
        with self.operation():
            return self._create_branch(name)

    def _create_branch(self, name: str) -> str:
        """Fork saved data references and copy small outputs, not the expression matrix."""
        import shutil
        from datetime import datetime, timezone
        name = self._validate_branch_name(name)
        if self.adata is not None and not self.checkpoint_paths:
            self.save_checkpoint("branch_base")
        original = self.to_dict()
        identifier = uuid4().hex[:12]
        destination = Path(self.project_dir) / "branches" / identifier / "outputs"
        source = Path(self.output_dir or Path(self.project_dir) / "outputs")
        # Reserve a new directory before entering rollback: never clean up an
        # earlier branch or follow a link outside this project.
        if destination.parent.parent.is_symlink() or source.is_symlink():
            raise ValueError("Branch and output directories must not be symbolic links.")
        if identifier in original["branches"]:
            raise FileExistsError("Branch identifier already in use.")
        destination.parent.mkdir(parents=True, exist_ok=False)
        try:
            if source.exists():
                if any(path.is_symlink() for path in source.rglob("*")):
                    raise ValueError("Branch outputs contain symbolic links; copy regular files before branching.")
                shutil.copytree(source, destination)
            else:
                destination.mkdir(parents=True)
            self.branches = dict(original["branches"])
            self.branches[identifier] = {"name": name, "parent": self.active_branch,
                                         "created": datetime.now(timezone.utc).isoformat()}
            self.active_branch = identifier

            def remap(value):
                if isinstance(value, dict):
                    return {key: remap(item) for key, item in value.items()}
                if isinstance(value, list):
                    return [remap(item) for item in value]
                if isinstance(value, str) and Path(value).is_absolute() and Path(value).is_relative_to(source):
                    return str(destination / Path(value).relative_to(source))
                return value
            self.step_results = remap(self.step_results)
            self.params = remap(self.params)
            self.plugin_data = remap(self.plugin_data)
            self.output_dir = str(destination)
            self.save_project_file()
        except Exception:
            self.active_branch = original["active_branch"]
            self.branches = original["branches"]
            self.step_results = original["step_results"]
            self.params = original["params"]
            self.plugin_data = original["plugin_data"]
            self.output_dir = original["output_dir"]
            shutil.rmtree(destination.parent, ignore_errors=True)
            raise
        return identifier

    def _validate_branch_name(self, name):
        name = name.strip()
        if not name or len(name) > 80 or any(ord(char) < 32 for char in name):
            raise ValueError("Branch names must contain 1-80 printable characters.")
        if any(branch.get("name", "").casefold() == name.casefold() for branch in self.to_dict()["branches"].values()):
            raise ValueError("An analysis branch already has that name.")
        return name

    def rename_branch(self, name):
        name = self._validate_branch_name(name)
        old = self.branches
        self.branches = self.to_dict()["branches"]
        self.branches[self.active_branch]["name"] = name
        try:
            self.save_project_file()
        except Exception:
            self.branches = old
            raise
