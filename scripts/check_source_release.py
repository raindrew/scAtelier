"""Check an exact source candidate. This never grants binary clearance or pushes Git."""

import argparse
from email.parser import BytesParser
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import tomllib

from check_index import BASELINE, REPORT, SENSITIVE, inspect_history, inspect_index
from provenance_check import check


def inspect_sdist(root, archive):
    """Match every archived byte to the reviewed tree, plus Hatch's PKG-INFO."""
    project = tomllib.loads((root / "pyproject.toml").read_text())["project"]
    base = f"{project['name']}-{project['version']}"
    expected = json.loads((root / BASELINE).read_text())["files"]
    for name in (BASELINE, REPORT):
        expected[name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
    seen, issues = set(), []
    with tarfile.open(archive, "r:gz") as bundle:
        for member in bundle:
            prefix, _, name = member.name.partition("/")
            if (prefix != base or not member.isreg() or member.size > 5 * 1024**2
                    or name in seen or (name not in expected and name != "PKG-INFO")):
                issues.append("Unexpected, duplicate or unsafe source member")
                continue
            seen.add(name)
            data = bundle.extractfile(member).read()
            if name == "PKG-INFO":
                info = BytesParser().parsebytes(data)
                if (info["Name"] != project["name"] or info["Version"] != project["version"]
                        or SENSITIVE.search(data) or info.get_payload(decode=True).strip() != (root / "README.md").read_bytes().strip()):
                    issues.append("Unexpected source package metadata")
            elif hashlib.sha256(data).hexdigest() != expected[name]:
                issues.append(f"Source archive differs: {name}")
            if name == "scatelier.command" and not (member.mode & 0o111):
                issues.append("Source archive lost launcher executable mode")
    issues.extend(f"Missing source member: {name}" for name in sorted((set(expected) | {"PKG-INFO"}) - seen))
    return issues


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sdist", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True, help="Inspect locally, never publish automatically.")
    parser.add_argument("--first-push", action="store_true", help="Also review reachable history and email privacy.")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    issues = inspect_index(root)
    if subprocess.check_output(["git", "status", "--porcelain", "--untracked-files=normal"], cwd=root):
        issues.append("Review uncommitted or untracked files before release.")
    if args.first_push:
        issues.extend(inspect_history(root))
    report = check(root, args.wheel)
    # A binary approval is intentionally neither implied nor required for source.
    issues.extend(issue for issue in report["blockers"] if issue != "binary_distribution_review_required")
    issues.extend(inspect_sdist(root, args.sdist))
    if issues:
        raise SystemExit("\n".join(issues))
    print(json.dumps({"commit": report["git_revision"], "source_checks_passed": True,
                      "source_sha256": hashlib.sha256(args.sdist.read_bytes()).hexdigest(),
                      "scope": "Source only. No binary release or legal clearance."}, indent=2))


if __name__ == "__main__":
    main()
