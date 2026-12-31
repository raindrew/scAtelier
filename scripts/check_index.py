"""Review the Git index, not the working tree, before sharing scAtelier source."""

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess


BASELINE = "docs/SOURCE_BASELINE.json"
REPORT = "docs/PROVENANCE_CHECK.json"
LOCAL = {"HANDOFF.md", "scripts/run_pnst_validation.py", "project.scatelier",
         ".scatelier.lock", ".DS_Store", "credentials.json", "secrets.json"}
PRIVATE_DIRS = {"validation_runs", "checkpoints", "outputs", "branches", "cache",
                "build", "dist", ".venv", "__pycache__", "datasets", ".scatelier", "venv"}
PRIVATE_SUFFIXES = (".h5", ".h5ad", ".h5mu", ".loom", ".rds", ".rdata", ".mtx",
                    ".gz", ".zip", ".whl", ".pkl", ".pt", ".npz", ".pem", ".p12", ".key",
                    ".fastq", ".bam", ".cram", ".safetensors", ".dmg", ".pkg", ".pfx",
                    ".keychain-db", ".mobileprovision", ".log", ".npy", ".pyc", ".tar", ".tgz",
                    ".tar.bz2", ".tar.xz", ".parquet", ".sra", ".bai", ".crai", ".fq", ".sqlite",
                    ".sqlite3", ".ckpt", ".joblib", ".pth", ".hdf5", ".rhistory", ".renviron")
SENSITIVE = re.compile(
    rb"/(?:Users|home|Volumes)/[^/\s]+/|-----BEGIN [A-Z ]*PRIVATE KEY-----|"
    rb"(?:github_pat_|gh[pousr]_|sk-)[A-Za-z0-9_-]{24,}|"
    rb"(?:AKIA|ASIA)[A-Z0-9]{16}|xox[baprs]-[a-zA-Z0-9-]{18,}|"
    rb"https?://[^\s/:@]+:[^\s/@]+@"
)


def private_path(name):
    path = PurePosixPath(name)
    return (name in LOCAL or path.name in LOCAL or not PRIVATE_DIRS.isdisjoint(path.parts)
            or (path.name.startswith(".env") and path.name != ".env.example")
            or any(p.lower().endswith((".app", ".zarr")) for p in path.parts)
            or name.lower().endswith(PRIVATE_SUFFIXES))


def inspect_history(root):
    """Check only history reachable from HEAD, not unrelated local or remote branches."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root)

    if git("rev-parse", "--is-shallow-repository").strip() != b"false":
        return ["Full history required for the pre-publication check."]
    issues, blobs, paths = [], set(), set()
    commits = git("rev-list", "HEAD").splitlines()
    for commit in commits:
        key = commit[:10].decode()
        data = git("cat-file", "commit", commit)
        if SENSITIVE.search(data):
            issues.append(f"Review commit message or headers in {key}")
        # The initial public branch should not expose personal email addresses.
        author, committer = git("show", "-s", "--format=%ae%n%ce", commit).lower().splitlines()
        # GitHub uses a shared service address when committing a merged PR.
        private_domain = b"@users.noreply.github.com"
        if not author.endswith(private_domain) or not (
                committer.endswith(private_domain) or committer == b"noreply@github.com"):
            issues.append(f"Confirm author/committer email privacy in {key}")
        for row in git("ls-tree", "-rlz", commit).split(b"\0"):
            if not row:
                continue
            fields, raw = row.split(b"\t", 1)
            mode, kind, oid, size = fields.split()
            if raw not in paths:
                paths.add(raw)
                if private_path(raw.decode("utf-8", "replace")) or SENSITIVE.search(raw):
                    issues.append(f"Local or sensitive path in {key}")
            if kind != b"blob" or mode not in {b"100644", b"100755"}:
                issues.append(f"Non-regular entry in {key}")
                continue
            if oid in blobs:
                continue
            blobs.add(oid)
            if int(size) > 5 * 1024**2 or SENSITIVE.search(git("cat-file", "blob", oid)):
                issues.append(f"Review oversized or sensitive blob {oid[:10].decode()} in {key}")
    if not issues:
        print(f"Checked {len(commits)} reachable commits and {len(blobs)} distinct blobs.")
    return sorted(set(issues))


def inspect_index(root):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root)

    issues = []
    expected = report = None
    hashes = {}
    total = 0
    for entry in git("ls-files", "--stage", "-z").split(b"\0"):
        if not entry:
            continue
        meta, raw = entry.split(b"\t", 1)
        mode, oid, stage = meta.split()
        name = raw.decode("utf-8")
        if stage != b"0" or mode not in (b"100644", b"100755"):
            issues.append(f"Unresolved or non-regular entry: {name}")
            continue
        if private_path(name):
            issues.append(f"Local-only file: {name}")
            continue
        if name == "scatelier.command" and mode != b"100755":
            issues.append("The macOS launcher must be executable.")
        blob = oid.decode("ascii")
        if int(git("cat-file", "-s", blob)) > 5 * 1024**2:
            issues.append(f"Review oversized source: {name}")
            continue
        data = git("cat-file", "blob", blob)
        if SENSITIVE.search(data):
            issues.append(f"Review possible credential or personal path: {name}")
        total += len(data)
        hashes[name] = hashlib.sha256(data).hexdigest()
        if name == BASELINE:
            expected = json.loads(data)["files"]
        if name == REPORT:
            report = json.loads(data)

    if not isinstance(expected, dict) or not isinstance(report, dict):
        return issues + ["Stage both the source baseline and provenance report."]
    if report.get("source_baseline_sha256") != hashes.pop(BASELINE):
        issues.append("Provenance report does not match the staged baseline.")
    hashes.pop(REPORT)
    for name in sorted(hashes.keys() | expected.keys()):
        if hashes.get(name) != expected.get(name):
            issues.append(f"Staged file and baseline disagree: {name}")
    if not issues:
        print(f"Checked {len(hashes) + 2} staged files ({total:,} bytes).")
    return issues


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", action="store_true", help="Also check all commits reachable from HEAD before the first push.")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    findings = inspect_index(root)
    if args.history:
        findings.extend(inspect_history(root))
    if findings:
        raise SystemExit("\n".join(findings))
