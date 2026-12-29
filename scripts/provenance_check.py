"""Record an honest source baseline and fail closed before public redistribution."""

import argparse
import base64
import csv
from email.parser import Parser
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import stat
import subprocess
import tomllib
import zipfile

from packaging.utils import canonicalize_name


def source_files(root):
    root = Path(root)
    for name in ("src", "r_scripts", "packaging", "scripts", "docs", "tests", ".github"):
        for path in sorted((root / name).rglob("*")):
            if path == root / "scripts/run_pnst_validation.py":
                continue  # Private validation driver, excluded from Git and source distributions.
            if any(part.startswith(".") or part == "__pycache__" for part in path.relative_to(root / name).parts):
                continue
            if path.is_symlink():
                raise ValueError("Source symlinks require explicit review: " + path.relative_to(root).as_posix())
            if path.is_file():
                if path.name not in {"SOURCE_BASELINE.json", "PROVENANCE_CHECK.json", "DISTRIBUTION_REVIEW.json"}:
                    yield path
    for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", "CITATION.cff", "README.md",
                 "CONTRIBUTING.md", "CHANGELOG.md", "SECURITY.md", "pyproject.toml",
                 ".gitignore", ".gitattributes", "scatelier.command"):
        if (root / name).is_symlink():
            raise ValueError("Source symlinks require explicit review: " + name)
        if (root / name).is_file():
            yield root / name


def baseline(root):
    return {"format_version": 1, "scope": "Content baseline, not retrospective proof of authorship or permission.",
        "files": {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in source_files(root)}}


def wheel_issues(root, artifact):
    root, artifact = Path(root), Path(artifact)
    if not artifact.is_file() or artifact.suffix != ".whl":
        return ["artifact_format_not_supported:provide_a_wheel_for_this_check"]
    issues = []
    project = tomllib.loads((root / "pyproject.toml").read_text())["project"]
    distribution = canonicalize_name(project["name"]).replace("-", "_")
    metadata_root = f"{distribution}-{project['version']}.dist-info/"
    try:
        with zipfile.ZipFile(artifact) as archive:
            members = archive.infolist()
            names = [item.filename for item in members if not item.is_dir()]
            if len(names) != len(set(names)):
                issues.append("duplicate_wheel_members")
            for item in members:
                path = PurePosixPath(item.filename)
                if path.is_absolute() or ".." in path.parts or "\\" in item.filename or path.as_posix() != item.filename.rstrip("/"):
                    issues.append("unsafe_wheel_member:" + item.filename)
                if stat.S_ISLNK(item.external_attr >> 16):
                    issues.append("wheel_symlink:" + item.filename)
                if item.file_size > 64 * 1024**2:
                    issues.append("oversized_wheel_member:" + item.filename)
            if any(value.startswith(("unsafe_", "oversized_")) for value in issues):
                return sorted(set(issues))
            names = set(names)
            expected = {path.relative_to(root / "src").as_posix(): path for path in (root / "src").rglob("*")
                        if path.is_file() and "__pycache__" not in path.parts and path.suffix != ".pyc"
                        and not any(part.startswith(".") for part in path.relative_to(root / "src").parts)}
            expected.update({"scatelier/r_scripts/" + path.relative_to(root / "r_scripts").as_posix(): path
                             for path in (root / "r_scripts").rglob("*") if path.is_file()
                             and not any(part.startswith(".") or part == "__pycache__" for part in path.relative_to(root / "r_scripts").parts)})
            expected.update({"scatelier/" + name: root / "docs" / name for name in (
                "SOURCE_PROVENANCE.json", "SOURCE_BASELINE.json", "THIRD_PARTY_INVENTORY.json")})
            expected["scatelier/THIRD_PARTY_NOTICES.md"] = root / "THIRD_PARTY_NOTICES.md"
            for name, path in expected.items():
                if name not in names or archive.read(name) != path.read_bytes():
                    issues.append("stale_or_missing_wheel_member:" + name)
            standard_metadata = {metadata_root + name for name in ("METADATA", "WHEEL", "RECORD", "entry_points.txt")}
            for name in names:
                if name not in expected and name not in standard_metadata and not name.startswith(metadata_root + "licenses/"):
                    issues.append("unexpected_wheel_member:" + name)
            license_name = metadata_root + "licenses/LICENSE"
            if license_name not in names or archive.read(license_name) != (root / "LICENSE").read_bytes():
                issues.append("wheel_project_license_mismatch")
            for name in ("METADATA", "WHEEL", "RECORD"):
                if metadata_root + name not in names:
                    issues.append("missing_wheel_metadata:" + name)
            if metadata_root + "METADATA" in names:
                metadata = Parser().parsestr(archive.read(metadata_root + "METADATA").decode("utf-8"))
                if canonicalize_name(metadata.get("Name", "")) != canonicalize_name(project["name"]) or metadata.get("Version") != project["version"]:
                    issues.append("wheel_project_metadata_mismatch")
            record_name = metadata_root + "RECORD"
            if record_name in names:
                records = list(csv.reader(io.StringIO(archive.read(record_name).decode("utf-8"))))
                listed = set()
                for row in records:
                    if len(row) != 3 or row[0] in listed:
                        issues.append("invalid_wheel_record")
                        continue
                    name, digest, size = row
                    listed.add(name)
                    if name not in names:
                        issues.append("record_references_missing_member:" + name)
                        continue
                    if name == record_name:
                        if digest or size:
                            issues.append("invalid_wheel_record_self_entry")
                        continue
                    method, separator, expected_digest = digest.partition("=")
                    if not separator or method not in {"sha256", "sha384", "sha512"}:
                        issues.append("invalid_wheel_record_hash:" + name)
                        continue
                    data = archive.read(name)
                    observed = base64.urlsafe_b64encode(hashlib.new(method, data).digest()).rstrip(b"=").decode("ascii")
                    if observed != expected_digest or str(len(data)) != size:
                        issues.append("wheel_record_mismatch:" + name)
                issues.extend("unrecorded_wheel_member:" + name for name in names - listed)
    except (OSError, ValueError, zipfile.BadZipFile, RuntimeError) as exc:
        issues.append("wheel_inspection_failed:" + type(exc).__name__)
    return sorted(set(issues))


def source_revision(root):
    # A source archive can be extracted inside a different checkout.
    if not (root / ".git").exists():
        return None
    try:
        git = subprocess.run(["git", "rev-parse", "--show-toplevel", "--verify", "HEAD"],
                             cwd=root, capture_output=True, text=True, timeout=10)
        lines = git.stdout.splitlines()
        if git.returncode == 0 and len(lines) == 2 and Path(lines[0]).resolve() == root:
            return lines[1]
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def check(root, artifact=None):
    root = Path(root).resolve()
    blockers = []
    provenance = json.loads((root / "docs/SOURCE_PROVENANCE.json").read_text())
    for record in provenance["records"]:
        if record["status"] not in {"documented_reference", "owner_confirmed", "licensed_source_verified"}:
            blockers.append("source_origin_unresolved:" + record["id"])
        for name in record["paths"]:
            if not (root / name).is_file():
                blockers.append("missing_provenance_target:" + name)
    inventory = json.loads((root / "docs/THIRD_PARTY_INVENTORY.json").read_text())
    if inventory.get("format_version") != 2:
        blockers.append("dependency_closure_inventory_required")
    for item in inventory.get("dependencies", []):
        blockers.extend("dependency_evidence:" + item["name"] + ":" + issue for issue in item.get("issues", []))
    revision = source_revision(root)
    baseline_path = root / "docs/SOURCE_BASELINE.json"
    baseline_hash = None
    if baseline_path.is_file():
        stored = json.loads(baseline_path.read_text())
        if stored.get("files") != baseline(root)["files"]:
            blockers.append("source_content_baseline_outdated")
        else:
            baseline_hash = hashlib.sha256(baseline_path.read_bytes()).hexdigest()
    else:
        blockers.append("source_content_baseline_required")
    if artifact:
        blockers.extend(wheel_issues(root, artifact))
    # A list of licenses cannot verify source offers, relinking or bundled native code.
    review_path = root / "docs/DISTRIBUTION_REVIEW.json"
    if not review_path.exists():
        blockers.append("binary_distribution_review_required")
    else:
        review = json.loads(review_path.read_text())
        if not artifact or not Path(artifact).is_file() or review.get("artifact_sha256") != hashlib.sha256(Path(artifact).read_bytes()).hexdigest() or review.get("status") != "approved" or not baseline_hash or review.get("source_baseline_sha256") != baseline_hash:
            blockers.append("distribution_review_not_bound_to_this_artifact")
    return {"format_version": 1, "release_allowed": not blockers, "blockers": blockers,
            "git_revision": revision, "source_baseline_sha256": baseline_hash,
            "history_scope": "Current content baseline; no missing authorship history has been reconstructed.",
            "scope": "Release evidence gate, not legal clearance or proof of originality."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--artifact", type=Path)
    parser.add_argument("--snapshot", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--release", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.snapshot:
        args.snapshot.write_text(json.dumps(baseline(root), indent=2) + "\n", encoding="utf-8")
    report = check(root, args.artifact)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    if args.release and not report["release_allowed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
