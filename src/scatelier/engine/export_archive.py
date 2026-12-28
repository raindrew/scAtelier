"""Build a branch-specific results bundle without copying expression matrices."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil

import numpy as np
import pandas as pd

from scatelier.engine.shared.output_files import MODULE_OUTPUT_DIRS
from scatelier.engine.runs import ATTEMPTS, recovered_attempts, source_output_root


RESULT_SUFFIXES = (".csv", ".tsv", ".csv.gz", ".tsv.gz", ".pdf", ".png", ".jpg", ".jpeg",
                   ".svg", ".txt", ".json", ".md", ".html", ".xlsx", ".gmt", ".bib")
SECRET_KEYS = {"apikey", "token", "password", "secret", "accesstoken", "refreshtoken", "authorization"}


def redact(value):
    if isinstance(value, dict):
        return {key: "[redacted]" if str(key).lower().replace("_", "").replace("-", "") in SECRET_KEYS
                else redact(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [redact(item) for item in value]
    return value


_LOCAL_PATH = re.compile(r"(?i)file:/|(?<![\w:/])(?:/(?!/)[^\s]|[a-z]:[\\/]|~[^/\s]*[/\\]|\\\\[^\\])")


def portable_snapshot(value, project):
    """Keep local recovery paths intact; transform only the copy for sharing."""
    if isinstance(value, dict):
        result = {}
        for key, item in value.items():
            name = portable_snapshot(key, project)
            # Multiple paths used as keys must not silently overwrite one another.
            if name in result:
                stem, index = name, 2
                while name in result or name in value:
                    name = f"{stem} ({index})"
                    index += 1
            result[name] = portable_snapshot(item, project)
        return result
    if isinstance(value, (list, tuple)):
        return [portable_snapshot(item, project) for item in value]
    if isinstance(value, str) and (value.startswith("/") or _LOCAL_PATH.search(value)):
        if project is not None and value.startswith(str(project)) and "\n" not in value:
            path = Path(value)
            if path.is_relative_to(project) and ".." not in path.parts:
                relative = path.relative_to(project).as_posix()
                if not _LOCAL_PATH.search(relative):
                    return relative
        # Free text may contain multiple paths or spaces. Do not guess the boundary.
        return "[local path omitted]"
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(redact(value), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")


def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def export_state(output_dir, project_dir=""):
    """Find the project above an output directory and select that branch's state."""
    output = source_output_root(output_dir)
    candidates = [Path(project_dir).expanduser().resolve()] if project_dir else [output, *output.parents]
    root = next((path for path in candidates if (path / "project.scatelier").is_file()), None)
    if root is None:
        raise ValueError("No saved project was found. Create or open a project before exporting.")
    path = root / "project.scatelier"
    original = path.read_bytes()
    manifest = json.loads(original)
    branches = manifest.get("branches", {})
    states = [(manifest.get("active_branch", "main"), manifest)]
    states.extend((identifier, entry.get("state", {})) for identifier, entry in branches.items())
    for identifier, state in states:
        old_project = Path(state.get("project_dir") or root)
        old_output = Path(state.get("output_dir") or old_project / "outputs")
        try:
            relative = old_output.relative_to(old_project)
        except ValueError:
            relative = Path("outputs")
        if (root / relative).resolve() != output:
            continue

        def rebase(value):
            if isinstance(value, dict):
                return {key: rebase(item) for key, item in value.items()}
            if isinstance(value, list):
                return [rebase(item) for item in value]
            if isinstance(value, str) and Path(value).is_absolute() and Path(value).is_relative_to(old_output):
                return str(output / Path(value).relative_to(old_output))
            return value

        selected = rebase(state)
        attempts = recovered_attempts(output_dir, identifier)
        if attempts is not None:
            selected.setdefault("plugin_data", {})[ATTEMPTS] = attempts
        selected.update(active_branch=identifier, branch_name=branches.get(identifier, {}).get("name", "Main"),
                        revision=manifest.get("revision", ""))
        return root, selected, original
    raise ValueError("The export output folder does not belong to a saved analysis branch of this project.")


def _artifact_references(summary):
    artifacts = {**summary.get("metrics", {}), **summary.get("artifacts", {})}
    for key, value in artifacts.items():
        if key in {"figures", "tables"}:
            for item in ([value] if isinstance(value, str) else value or []):
                if isinstance(item, str):
                    yield key, item
        elif key in {"summary", "gene_counts", "cell_analysis", "reference_model"} and isinstance(value, str) and (
                Path(value).name in {"scalable_analysis.json", "gene_counts.csv", "cell_analysis.csv.gz", "reference_model.npz"}):
            # Include legacy reference run keys. The model itself stays outside
            # the ZIP and is explicitly reported by the file-type allowlist.
            yield key, value
        elif isinstance(value, str) and (key.endswith(("_csv", "_json", "_md", "_file", "_path"))
                                        or key in {"matching_evidence", "ambient_summary"}):
            if value.lower().endswith(RESULT_SUFFIXES):
                yield key, value


def _safe_file(path, root):
    """Never follow a link to another branch, large source matrix or external file."""
    if not path.is_absolute():
        path = root / path
    if not path.is_relative_to(root):
        return False
    return (not any(part.is_symlink() for part in [path, *path.parents] if part.is_relative_to(root))
            and path.resolve().is_relative_to(root) and path.is_file())


def _copy_result(source, target, project):
    """Preserve original bytes unless an exported copy needs path removal."""
    if source.name == "qc_cell_metrics.csv":
        # Older projects wrote the raw input path once per cell. Stream large tables.
        with source.open(encoding="utf-8-sig", newline="") as handle:
            rows = csv.reader(handle)
            header = next(rows, [])
            if "ambient_raw_path" in header:
                column = header.index("ambient_raw_path")
                with target.open("w", encoding="utf-8", newline="") as out:
                    writer = csv.writer(out)
                    writer.writerow(header[:column] + header[column + 1:])
                    for row in rows:
                        writer.writerow(row[:column] + row[column + 1:])
                return "removed ambient_raw_path"
    if source.suffix.lower() == ".json":
        try:
            data = json.loads(source.read_bytes())
        except (UnicodeError, json.JSONDecodeError):
            pass  # Opaque attachments are copied verbatim, not treated as snapshots.
        else:
            sanitized = portable_snapshot(redact(data), project)
            if data != sanitized:
                write_json(target, sanitized)
                return "sanitized JSON"
    shutil.copyfile(source, target)
    return None


def copy_results(state, output, destination, project):
    output, destination = Path(output).resolve(), Path(destination)
    copied, issues, seen = [], [], set()
    completed = set(state.get("completed_steps", []))
    for module_id, summary in sorted(state.get("step_results", {}).items()):
        if module_id == "s19_export" or module_id not in completed or not summary.get("success", True):
            continue
        if summary.get("status", "success") not in {"success", "warning"}:
            continue
        artifacts = {**summary.get("metrics", {}), **summary.get("artifacts", {})}
        run_root = Path(artifacts.get("run_output_dir") or output)
        folder = run_root / MODULE_OUTPUT_DIRS.get(module_id, "")
        for key, reference in _artifact_references(summary):
            relative = Path(reference)
            candidates = [relative] if relative.is_absolute() else [folder / relative, run_root / relative]
            for field in ("output_dir", "qc_dir", "batch_dir"):
                if artifacts.get(field):
                    base = Path(artifacts[field])
                    candidates.insert(0, (base if base.is_absolute() else output / base) / relative)
            source = next((path for path in candidates if _safe_file(path, output)), None)
            if source is None or source.relative_to(output).parts[0] == "19-export":
                issues.append({"module_id": module_id, "reference": reference, "reason": "missing_or_unsafe"})
                continue
            if not source.name.lower().endswith(RESULT_SUFFIXES):
                issues.append({"module_id": module_id, "reference": reference, "reason": "matrix_or_unsupported_type"})
                continue
            source = source.resolve()
            if source in seen:
                continue
            seen.add(source)
            relative_target = source.relative_to(run_root) if source.is_relative_to(run_root) else source.relative_to(output)
            target = destination / "results" / relative_target
            if target.exists():
                target = destination / "results" / module_id / relative_target
            target.parent.mkdir(parents=True, exist_ok=True)
            before = source.stat()
            change = _copy_result(source, target, project)
            provenance = {"source_transform": change, "source_sha256": sha256(source)} if change else {}
            after = source.stat()
            # Local sync providers may refresh a timestamp while materializing
            # identical bytes. Only accept an unchanged, stable verbatim copy.
            identity = (before.st_dev, before.st_ino, before.st_size)
            if identity != (after.st_dev, after.st_ino, after.st_size):
                raise OSError(f"Result changed while exporting: {source.name}. Run export again after saving.")
            if before.st_mtime_ns != after.st_mtime_ns:
                matches = not change and sha256(target) == sha256(source)
                last = source.stat()
                if not matches or (last.st_dev, last.st_ino, last.st_size, last.st_mtime_ns) != (*identity, after.st_mtime_ns):
                    raise OSError(f"Result changed while exporting: {source.name}. Run export again after saving.")
            copied.append({"path": target.relative_to(destination).as_posix(), "module_id": module_id,
                           "artifact_key": key, "source": source.relative_to(output).as_posix(), **provenance})
    return copied, issues


def write_metadata(adata, destination):
    """Export labels and low-dimensional coordinates; never access X, raw or layers."""
    if adata is None:
        return
    folder = Path(destination) / "metadata"
    folder.mkdir()
    adata.obs.drop(columns=["ambient_raw_path"], errors="ignore").to_csv(folder / "cells.csv", index_label="cell_id")
    adata.var.to_csv(folder / "features.csv", index_label="feature_id")
    for key in sorted(adata.obsm):
        if not key.lower().startswith(("x_umap", "x_tsne")) or not key.replace("_", "").isalnum():
            continue
        values = np.asarray(adata.obsm[key])
        if values.ndim == 2 and 2 <= values.shape[1] <= 3:
            pd.DataFrame(values, index=adata.obs_names,
                         columns=[f"{key}_{i + 1}" for i in range(values.shape[1])]).to_csv(folder / f"{key}.csv", index_label="cell_id")


def collect_scripts(project_root, destination, output_dir):
    """Collect only user scripts, not arbitrary configuration, caches or other branches."""
    import zipfile
    excluded = {"outputs", "branches", "checkpoints", "cache", "__pycache__", "node_modules", "validation_runs"}
    count = 0
    with zipfile.ZipFile(destination, "w", zipfile.ZIP_DEFLATED) as archive:
        for root, directories, files in os.walk(project_root, followlinks=False):
            directories[:] = sorted(name for name in directories if name not in excluded and not name.startswith(".")
                                    and not (Path(root) / name).is_symlink()
                                    and (Path(root) / name).resolve() != Path(output_dir).resolve())
            for name in sorted(files):
                path = Path(root) / name
                if name.endswith((".py", ".R", ".r")) and not path.is_symlink() and not name.startswith("."):
                    archive.write(path, path.relative_to(project_root).as_posix())
                    count += 1
    return count
