"""Isolated output attempts; the saved project manifest is the commit authority."""

from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
from uuid import uuid4

from scatelier.engine.shared.output_files import MODULE_OUTPUT_DIRS


ATTEMPTS = "analysis_attempts"
_output_roots = ContextVar("scatelier_output_roots", default=None)


def source_output_root(output_dir):
    pair = _output_roots.get()
    return pair[0] if pair and Path(output_dir).resolve() == pair[1] else Path(output_dir).resolve()


@contextmanager
def isolated_outputs(source, destination, context=None):
    token = _output_roots.set((Path(source).resolve(), Path(destination).resolve(), context))
    try:
        yield
    finally:
        _output_roots.reset(token)


def recovered_attempts(output_dir, branch_id):
    """Use only the running export's recovered journal, never another branch."""
    pair = _output_roots.get()
    if pair and Path(output_dir).resolve() == pair[1] and pair[2] is not None:
        context = pair[2]
        if context.active_branch == branch_id:
            return context.plugin_data.get(ATTEMPTS, {})
    return None


def atomic_record(path, value):
    from scatelier.engine.export_archive import redact

    path = Path(path)
    temporary = path.with_name(".record-" + uuid4().hex + ".tmp")
    try:
        with temporary.open("w", encoding="utf-8") as handle:
            json.dump(redact(value), handle, indent=2, ensure_ascii=False, allow_nan=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def begin_run(context, module_id, params):
    from scatelier.engine.export_archive import redact

    identifier = uuid4().hex
    root = Path(context.output_dir).resolve() / "runs"
    if root.is_symlink():
        raise ValueError("The analysis runs directory must not be a symbolic link.")
    directory = root / identifier
    directory.mkdir(parents=True, exist_ok=False)
    record = {"format_version": 1, "run_id": identifier, "module_id": module_id,
              "branch_id": context.active_branch, "status": "running",
              "started_at": datetime.now(timezone.utc).isoformat(), "base_revision": context.revision,
              "parameters": redact(params), "checkpoint_paths": dict(context.checkpoint_paths)}
    atomic_record(directory / "run.json", record)
    return directory, record


def finish_run(directory, record, status, errors=(), revision=""):
    record = {**record, "status": status, "errors": list(errors),
              "finished_at": datetime.now(timezone.utc).isoformat(), "committed_revision": revision}
    atomic_record(Path(directory) / "run.json", record)
    return record


def attempt(record, directory):
    return {key: record.get(key) for key in ("run_id", "module_id", "status", "started_at", "errors")} | {
        "output_dir": str(directory), "record_path": str(Path(directory) / "run.json")}


def bind_artifacts(result, directory, module_id):
    """Resolve only explicit path fields, never search other attempts for a match."""
    folder = Path(directory) / MODULE_OUTPUT_DIRS.get(module_id, "")

    def resolve(value):
        if not isinstance(value, (str, os.PathLike)):
            return value
        path = Path(value)
        if path.is_absolute():
            return str(path)
        candidates = (folder / path, Path(directory) / path)
        return str(next((candidate for candidate in candidates if candidate.is_file()), candidates[0]))

    for key, value in list(result.artifacts.items()):
        if key in {"figures", "tables"}:
            result.artifacts[key] = [resolve(item) for item in ([value] if isinstance(value, str) else value or [])]
        elif key.endswith(("_csv", "_json", "_file", "_path")) and isinstance(value, str) and value:
            result.artifacts[key] = resolve(value)


def recover_runs(context):
    """Called while holding the project lock; incomplete attempts never supply data."""
    root = Path(context.output_dir) / "runs"
    if not root.is_dir() or root.is_symlink():
        return
    records = []
    for directory in root.iterdir():
        if directory.is_symlink() or len(directory.name) != 32:
            continue
        path = directory / "run.json"
        if path.is_symlink() or not path.is_file():
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            if (record.get("format_version") != 1 or record.get("run_id") != directory.name
                    or record.get("branch_id") != context.active_branch or record.get("status") == "cancelled"):
                continue
            if (not isinstance(record.get("module_id"), str) or not record["module_id"]
                    or record.get("status") not in ("running", "success", "skipped", "warning", "failed", "interrupted")
                    or not isinstance(record.get("started_at"), str)
                    or not isinstance(record.get("errors", []), list)
                    or not all(isinstance(error, str) for error in record.get("errors", []))):
                raise ValueError("Malformed analysis attempt")
            datetime.fromisoformat(record["started_at"])
            records.append((record, directory))
        except (ValueError, OSError, AttributeError) as exc:
            logging.getLogger(__name__).warning("Could not read analysis attempt %s: %s", path, exc)
    for record, directory in sorted(records, key=lambda item: item[0].get("started_at", "")):
        module_id = record["module_id"]
        summary = context.step_results.get(module_id, {})
        if record["status"] == "running":
            committed = summary.get("metrics", {}).get("analysis_run_id") == record["run_id"]
            status = summary.get("status", "success") if committed else "interrupted"
            if committed:
                record["warnings"] = summary.get("warnings", [])
            errors = [] if committed else ["The previous analysis was interrupted. Saved results were retained."]
            try:
                record = finish_run(directory, record, status, errors, context.revision if committed else "")
            except OSError:
                record = {**record, "status": status, "errors": errors}
        previous = context.plugin_data.setdefault(ATTEMPTS, {}).get(module_id, {})
        accepted = previous.get("started_at", "") <= record.get("started_at", "")
        if accepted:
            context.plugin_data[ATTEMPTS][module_id] = attempt(record, directory)
        if accepted and record["status"] in {"failed", "interrupted"} and module_id not in context.step_results:
            context.record_step_failure(module_id, record.get("errors") or ["Analysis interrupted"])
