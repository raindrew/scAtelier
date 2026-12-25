"""Preserve installed dependency/license evidence, not legal or binary clearance."""

import argparse
import csv
import hashlib
import io
from importlib import metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import tomllib

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name


def license_paths(distribution):
    result = []
    for item in distribution.files or []:
        path = Path(str(item))
        if path.is_absolute() or ".." in path.parts:
            continue
        if not any(word in str(path).casefold() for word in ("license", "licence", "copying", "notice", "copyright")):
            continue
        source = Path(distribution.locate_file(item))
        if not source.is_file() or source.stat().st_size > 5 * 1024**2:
            continue
        raw = source.read_bytes()
        try:
            raw.decode("utf-8")
        except UnicodeDecodeError:
            continue
        result.append({"path": path.as_posix(), "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)})
    return result


def collect(project, extras=("full",), lookup=metadata.distribution):
    declarations = tomllib.loads(Path(project).read_text())["project"]
    requirements = list(declarations["dependencies"])
    for group in extras:
        requirements.extend(declarations.get("optional-dependencies", {})[group])
    queue = [(Requirement(value), "scatelier", "") for value in requirements]
    records, expanded = {}, set()
    while queue:
        requirement, parent, parent_extra = queue.pop(0)
        if requirement.marker and not requirement.marker.evaluate({"extra": parent_extra}):
            continue
        name = canonicalize_name(requirement.name)
        if name not in records:
            try:
                distribution = lookup(requirement.name)
            except metadata.PackageNotFoundError:
                records[name] = {"name": name, "status": "not_installed", "required_by": [],
                    "license": "unknown", "license_files": [], "issues": ["required_distribution_missing"]}
            else:
                info = distribution.metadata
                classifiers = [v for v in info.get_all("Classifier", []) if v.startswith("License ::")]
                expression = info.get("License-Expression")
                field = info.get("License", "").strip()
                value = expression or (field if len(field) < 180 else "see_license_text")
                if not value:
                    value = "; ".join(v.split(" :: ")[-1] for v in classifiers) or "unknown"
                files = license_paths(distribution)
                records[name] = {"name": name, "status": "installed", "version": distribution.version,
                    "license_expression": expression, "license": value, "license_classifiers": classifiers,
                    "license_files": files, "project_urls": info.get_all("Project-URL", []),
                    "required_by": [], "issues": []}
                if value == "unknown":
                    records[name]["issues"].append("license_metadata_missing")
                if not files:
                    records[name]["issues"].append("license_text_not_in_installed_record")
        record = records[name]
        if parent not in record["required_by"]:
            record["required_by"].append(parent)
        if record["status"] != "installed":
            continue
        if requirement.specifier and not requirement.specifier.contains(record["version"], prereleases=True):
            issue = f"installed_version_does_not_satisfy:{parent}:{requirement.specifier}"
            if issue not in record["issues"]:
                record["issues"].append(issue)
        distribution = lookup(requirement.name)
        for extra in {"", *requirement.extras}:
            if (name, extra) in expanded:
                continue
            expanded.add((name, extra))
            queue.extend((Requirement(value), name, extra) for value in distribution.requires or [])
    for item in records.values():
        item["required_by"].sort()
        item["issues"].sort()
    return {"format_version": 2, "scope": "Installed Python runtime dependency closure for selected extras; not a built-binary SBOM or legal clearance.",
            "extras": list(extras), "dependencies": sorted(records.values(), key=lambda item: item["name"])}


def collect_r(rscript="Rscript"):
    code = """
db <- installed.packages(fields=c('Copyright','Author','URL'))
deps <- tools::package_dependencies(rownames(db), db=db, which=c('Depends','Imports','LinkingTo'))
result <- as.data.frame(db[,c('Package','Version','License','LibPath','Copyright','Author','URL')], stringsAsFactors=FALSE)
result$Dependencies <- vapply(deps[rownames(db)], function(x) paste(x, collapse=','), character(1))
write.csv(result, stdout(), row.names=FALSE, na='')
"""
    environment = os.environ.copy()
    paths = [environment.get("SCATELIER_R_LIBS"), str(Path.home() / ".scatelier/R/library"), environment.get("R_LIBS")]
    environment["R_LIBS"] = os.pathsep.join(path for path in paths if path)
    try:
        result = subprocess.run([rscript, "--vanilla", "-e", code], env=environment,
                                capture_output=True, text=True, timeout=60, check=True)
        installed = {item["Package"]: item for item in csv.DictReader(io.StringIO(result.stdout))}
    except (OSError, subprocess.SubprocessError, KeyError) as exc:
        return {"scope": "External user-installed R runtime; not bundled.", "status": "unavailable", "reason": str(exc), "dependencies": []}
    queue, selected = ["SoupX", "CellChat", "Matrix", "jsonlite"], {}
    while queue:
        name = queue.pop(0)
        if name in selected or name == "R":
            continue
        item = installed.get(name)
        if item is None:
            selected[name] = {"name": name, "status": "not_installed", "bundled": False}
            continue
        selected[name] = {"name": name, "status": "installed", "version": item["Version"], "license": item["License"],
            "author": item["Author"], "copyright": item["Copyright"], "url": item["URL"],
            "dependencies": [v for v in item["Dependencies"].split(",") if v], "bundled": False}
        queue.extend(selected[name]["dependencies"])
    return {"scope": "External user-installed R dependency closure; not bundled or relicensed.",
            "status": "inventoried", "dependencies": sorted(selected.values(), key=lambda item: item["name"])}


def apply_supplements(report, root):
    root = Path(root)
    source_file = root / "sources.json"
    sources = json.loads(source_file.read_text())["supplements"] if source_file.exists() else []
    review_file = root / "metadata_reviews.json"
    reviews = json.loads(review_file.read_text())["reviews"] if review_file.exists() else []
    for item in report["dependencies"]:
        for source in sources:
            if item["name"] not in source.get("packages", [source["name"]]) or item.get("version") != source["version"]:
                continue
            for record in source["files"]:
                path = root / record["path"]
                if not path.resolve().is_relative_to(root.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
                    raise ValueError("Supplemental license evidence failed validation")
                item["license_files"].append({**record, "storage": "upstream_supplement"})
            item["license"] = source["license"]
            item["issues"] = [value for value in item["issues"] if value not in {"license_text_not_in_installed_record", "license_metadata_missing"}]
            item["evidence_scope"] = "Version-pinned upstream text, not a native binary or distribution audit."
        for review in reviews:
            if item["name"] == review["name"] and item.get("version") == review["version"] and any(
                record["path"] == review["path"] and record["sha256"] == review["sha256"] for record in item["license_files"]
            ):
                item["license"] = review["license"]
                item["license_review"] = review["basis"]
                item["issues"] = [value for value in item["issues"] if value != "license_metadata_missing"]


def write_bundle(report, destination, lookup=metadata.distribution, supplements=None):
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError("Use a new license-bundle directory; existing evidence is never overwritten.")
    destination.mkdir(parents=True)
    for item in report["dependencies"]:
        if item["status"] != "installed":
            continue
        distribution = lookup(item["name"])
        for record in item["license_files"]:
            relative = Path(record["path"])
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("Unsafe license evidence path")
            source = Path(supplements) / relative if record.get("storage") == "upstream_supplement" else Path(distribution.locate_file(record["path"]))
            if hashlib.sha256(source.read_bytes()).hexdigest() != record["sha256"]:
                raise RuntimeError(f"License text changed during collection: {item['name']}")
            target = destination / item["name"] / record["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    (destination / "inventory.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


def verify_build_bundle(project, destination, *, lookup=metadata.distribution):
    """Bind collected notices to this build environment, not just an old JSON file."""
    project, destination = Path(project).resolve(), Path(destination).resolve()
    inventory = json.loads((destination / "inventory.json").read_text())
    declared = json.loads((project.parent / "docs/THIRD_PARTY_INVENTORY.json").read_text())
    if inventory != declared or inventory.get("format_version") != 2:
        raise ValueError("License bundle does not match the current dependency inventory.")
    fresh = collect(project, tuple(inventory["extras"]), lookup=lookup)
    apply_supplements(fresh, project.parent / "packaging/license_supplements")
    if fresh["dependencies"] != inventory["dependencies"]:
        raise ValueError("Installed packages or license texts changed since collection. Collect a new inventory and bundle.")
    for dependency in inventory["dependencies"]:
        name = dependency["name"]
        if canonicalize_name(name) != name or "/" in name or "\\" in name:
            raise ValueError("Unsafe dependency name")
        if dependency["status"] != "installed" or dependency["issues"] or not dependency["license_files"]:
            raise ValueError("Resolve dependency license/version evidence before bundling: " + name)
        for evidence in dependency["license_files"]:
            relative = Path(evidence["path"])
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("Unsafe license evidence path")
            path = destination / name / relative
            if not path.resolve().is_relative_to(destination) or path.is_symlink() or not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != evidence["sha256"]:
                raise ValueError("Missing or altered third-party license text: " + name)
    return inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1] / "pyproject.toml")
    parser.add_argument("--extras", default="full")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bundle-dir", type=Path)
    parser.add_argument("--include-r", action="store_true")
    parser.add_argument("--supplements", type=Path)
    parser.add_argument("--strict", action="store_true", help="Fail if installed metadata/text evidence is incomplete.")
    args = parser.parse_args()
    report = collect(args.project, tuple(filter(None, args.extras.split(","))))
    supplements = args.supplements or args.project.resolve().parent / "packaging/license_supplements"
    apply_supplements(report, supplements)
    if args.include_r:
        report["r_runtime"] = collect_r()
    if args.bundle_dir:
        write_bundle(report, args.bundle_dir, supplements=supplements)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    issues = [(item["name"], issue) for item in report["dependencies"] for issue in item["issues"]]
    print(f"Python dependency closure: {len(report['dependencies'])}; evidence issues: {len(issues)}")
    if args.strict and issues:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
