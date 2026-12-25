"""Current branch comparison inputs; never discover analysis results by directory glob."""

from dataclasses import dataclass, field
import json
import os
from pathlib import Path
from uuid import uuid4

from scatelier.engine.export_archive import export_state, redact, sha256
from scatelier.engine.project_io import project_lock
from scatelier.engine.runs import source_output_root
from scatelier.engine.shared.i18n import t


STATE_FILE = "13-analysis-kind.json"


def _atomic_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}-{uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8") as handle:
            json.dump(redact(data), handle, ensure_ascii=False, indent=2, allow_nan=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def begin_comparison(output_dir, kind="gene_expression"):
    root = Path(output_dir).resolve()
    identifier = uuid4().hex[:12]
    with project_lock(root):
        _atomic_json(root / STATE_FILE, {"format_version": 1, "run_id": identifier,
            "analysis_kind": kind, "status": "running"})
    return identifier


def _replace_current(root, identifier, payload):
    with project_lock(root):
        current = json.loads((root / STATE_FILE).read_text(encoding="utf-8"))
        if current.get("run_id") != identifier:
            raise RuntimeError("Another comparison started in this branch. Reopen the project before continuing.")
        _atomic_json(root / STATE_FILE, payload)


def fail_comparison(output_dir, identifier, errors):
    root = Path(output_dir).resolve()
    with project_lock(root):
        path = root / STATE_FILE
        current = json.loads(path.read_text(encoding="utf-8"))
        if current.get("run_id") == identifier:
            _atomic_json(path, {**current, "status": "failed", "errors": list(errors)})


def _result_path(root, reference):
    path = Path(reference)
    if not path.is_absolute():
        path = root / path if len(path.parts) > 1 else root / "13-deg" / path
    if (not path.is_relative_to(root) or any(item.is_symlink() for item in [path, *path.parents] if item.is_relative_to(root))
            or not path.resolve().is_relative_to(root / "13-deg") or not path.is_file()):
        raise ValueError(f"Missing or unsafe comparison result: {reference}")
    return path.resolve()


def publish_comparison(output_dir, files, params=None, summaries=None, identifier=None, warnings=None):
    """Register an explicit successful gene-result list, also usable by standalone callers."""
    root = Path(output_dir).resolve()
    identifier = identifier or begin_comparison(root)
    records = []
    for reference in files:
        path = _result_path(root, reference)
        if not path.name.startswith("deg_") or path.suffix != ".csv":
            continue
        records.append({"path": path.relative_to(root).as_posix(), "sha256": sha256(path), "bytes": path.stat().st_size})
    if not records:
        raise ValueError("No successful gene-expression tables were produced.")
    payload = {"format_version": 1, "run_id": identifier, "status": "success", "analysis_kind": "gene_expression",
               "files": records, "parameters": params or {}, "comparisons": summaries or [],
               "warnings": list(warnings or []),
               "effect_direction": "Set1 minus Set2; positive scores favor Set1"}
    manifest = root / "13-deg" / f"run-{identifier}" / "comparison_manifest.json"
    _atomic_json(manifest, payload)
    _replace_current(root, identifier, {**payload, "manifest": manifest.relative_to(root).as_posix()})
    return {"comparison_manifest_json": str(manifest), "comparison_manifest_sha256": sha256(manifest), "comparison_run_id": identifier}


def publish_composition(output_dir, identifier):
    root = Path(output_dir).resolve()
    _replace_current(root, identifier, {"format_version": 1, "run_id": identifier,
        "analysis_kind": "cell_proportions", "status": "success"})


@dataclass
class ComparisonInputs:
    files: list[Path]
    provenance: dict
    warnings: list[str] = field(default_factory=list)
    watched: dict[Path, str] = field(default_factory=dict)

    def verify_unchanged(self):
        for path, digest in self.watched.items():
            if not path.is_file() or sha256(path) != digest:
                raise ValueError("Comparison inputs or project state changed during enrichment. Reopen the project and run again.")


def current_comparisons(output_dir):
    root = source_output_root(output_dir)
    has_project = any((parent / "project.scatelier").is_file() for parent in [root, *root.parents])
    project_state = None
    if has_project:
        project_state = export_state(root)
        summary = project_state[1].get("step_results", {}).get("s13_deg", {})
        recorded_root = summary.get("metrics", {}).get("run_output_dir")
        if recorded_root:
            candidate = Path(recorded_root).resolve()
            if not candidate.is_relative_to(root) or candidate.is_symlink():
                raise ValueError("The registered comparison run is outside this branch.")
            root = candidate
    pointer = root / STATE_FILE
    active = json.loads(pointer.read_text(encoding="utf-8")) if pointer.exists() else {}
    if not isinstance(active, dict):
        raise ValueError("The comparison state is invalid. Rerun DEG to restore explicit provenance.")
    if active.get("analysis_kind") == "cell_proportions":
        raise ValueError("GSEA requires ranked gene-expression results, not a cell-proportion comparison.")
    if active.get("format_version") and active.get("status") != "success":
        raise ValueError("The latest comparison is incomplete or failed. Run differential expression successfully before GSEA.")
    watched = {pointer: sha256(pointer)} if pointer.exists() else {}
    warnings, provenance = [], {}
    if has_project:
        project, state, _ = project_state
        summary = state.get("step_results", {}).get("s13_deg", {})
        if ("s13_deg" not in state.get("completed_steps", []) or not summary.get("success", True)
                or summary.get("status", "success") not in {"success", "warning"}):
            raise ValueError("The saved branch has no current completed differential-expression result. Run DEG first.")
        if state.get("params", {}).get("s13_deg", {}).get("test_method") == "cell_proportions":
            raise ValueError("GSEA requires gene-expression results, not a cell-proportion comparison.")
        warnings.extend(t("Upstream comparison: {message}").format(message=t(warning)) for warning in summary.get("warnings", []))
        watched[project / "project.scatelier"] = sha256(project / "project.scatelier")
        artifacts = summary.get("artifacts", {})
        reference = artifacts.get("comparison_manifest_json")
        if reference:
            manifest = _result_path(root, reference)
            digest = sha256(manifest)
            if digest != artifacts.get("comparison_manifest_sha256"):
                raise ValueError("The registered comparison manifest changed. Rerun DEG to establish valid provenance.")
            watched[manifest] = digest
            provenance = json.loads(manifest.read_text(encoding="utf-8"))
            if active.get("run_id") and active["run_id"] != provenance.get("run_id"):
                raise ValueError("The latest comparison was not committed to this project. Reopen the project and rerun DEG.")
        else:
            references = artifacts.get("tables", [])
            if isinstance(references, str):
                references = [references]
            files = [_result_path(root, reference) for reference in references
                     if Path(reference).name.startswith("deg_") and Path(reference).suffix == ".csv"]
            if not files:
                raise ValueError("This older project has no registered DEG tables. Rerun DEG; old folders are not scanned.")
            provenance = {"analysis_kind": "gene_expression", "status": "success", "legacy_registered_input": True,
                "parameters": state.get("params", {}).get("s13_deg", {}),
                "warnings": summary.get("warnings", []),
                "files": [{"path": path.relative_to(root).as_posix(), "sha256": sha256(path)} for path in files]}
            if active.get("format_version"):
                raise ValueError("The latest comparison is not registered in this saved project. Rerun DEG before enrichment.")
            warnings.append(t("Legacy registered DEG tables: hashes were established now, not verified against their original run. Rerun DEG for fully bound provenance."))
    else:
        provenance = active
    if provenance.get("analysis_kind") != "gene_expression" or provenance.get("status") != "success" or not provenance.get("files"):
        raise ValueError("No explicit successful DEG input list is available. Run DEG first; arbitrary CSV files are not scanned.")
    warnings.extend(t("Upstream comparison: {message}").format(message=t(warning)) for warning in provenance.get("warnings", []))
    files = []
    for record in provenance["files"]:
        path = _result_path(root, record["path"])
        if not path.name.startswith("deg_") or path.suffix != ".csv" or sha256(path) != record.get("sha256"):
            raise ValueError(f"Registered DEG table changed or is invalid: {path.name}. Rerun DEG.")
        files.append(path)
        watched[path] = record["sha256"]
    return ComparisonInputs(files, provenance, list(dict.fromkeys(warnings)), watched)
