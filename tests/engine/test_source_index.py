"""The public source check must follow the index, including partial staging."""

import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess


SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
inspect_index = runpy.run_path(str(SCRIPTS / "check_index.py"))["inspect_index"]
baseline = runpy.run_path(str(SCRIPTS / "provenance_check.py"))["baseline"]


def test_nested_source_archive_does_not_inherit_parent_revision(tmp_path):
    revision = runpy.run_path(str(SCRIPTS / "provenance_check.py"))["source_revision"]
    root = tmp_path.resolve() / "parent checkout"
    archive = root / "source"
    archive.mkdir(parents=True)
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    assert revision(root) is None
    subprocess.run(["git", "-c", "user.name=Fixture", "-c", "user.email=tester@example.org",
                    "-c", "commit.gpgSign=false", "commit", "-q", "--allow-empty", "-m", "Parent"],
                   cwd=root, check=True)
    assert revision(root) == subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    assert revision(archive) is None


def test_private_files_and_drift_in_index(tmp_path):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True)

    git("init", "-q")
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts/run_pnst_validation.py").write_text("# local")
    (tmp_path / "HANDOFF.md").write_text("local")
    docs = tmp_path / "docs"
    docs.mkdir()
    readme = tmp_path / "README.md"
    readme.write_text("initial")
    manifest = baseline(tmp_path)
    assert list(manifest["files"]) == ["README.md"]
    record = docs / "SOURCE_BASELINE.json"
    record.write_text(json.dumps(manifest))
    (docs / "PROVENANCE_CHECK.json").write_text(json.dumps({
        "source_baseline_sha256": hashlib.sha256(record.read_bytes()).hexdigest()
    }))
    git("add", "docs", "README.md")
    readme.write_text("changed")
    assert not inspect_index(tmp_path)
    git("add", "README.md")
    assert any("disagree: README.md" in s for s in inspect_index(tmp_path))
    (tmp_path / ".env").write_text("dummy")
    git("add", "-f", ".env", "HANDOFF.md")
    findings = inspect_index(tmp_path)
    assert "Local-only file: .env" in findings
    assert "Local-only file: HANDOFF.md" in findings


def test_sensitive_content_is_flagged_without_echoing_values(tmp_path):
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    (tmp_path / "example.md").write_text("/" + "Users/researcher/project")
    (tmp_path / "token.md").write_text("ghp_" + "z" * 36)
    subprocess.run(["git", "add", "example.md", "token.md"], cwd=tmp_path, check=True)
    findings = inspect_index(tmp_path)
    assert any("personal path: example.md" in item for item in findings)
    assert any("personal path: token.md" in item for item in findings)
    assert all("researcher" not in item and "ghp_" not in item for item in findings)


def test_github_service_email_is_exact_and_committer_only(tmp_path):
    inspect = runpy.run_path(str(SCRIPTS / "check_index.py"))["inspect_history"]
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    user = "tester@users.noreply.github.com"
    service = "noreply@github.com"
    for author, committer, expected in [(user, service, 0), (service, user, 1), (user, service + ".example", 2)]:
        env = dict(os.environ, GIT_AUTHOR_EMAIL=author, GIT_COMMITTER_EMAIL=committer)
        subprocess.run(["git", "-c", "user.name=Fixture", "-c", "commit.gpgSign=false",
                        "commit", "-q", "--allow-empty", "-m", "Fixture"], cwd=tmp_path, env=env, check=True)
        findings = inspect(tmp_path)
        assert len(findings) == expected
        assert all("email privacy" in issue for issue in findings)


def test_removed_secret_and_private_email_are_still_checked(tmp_path):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init", "-q")
    git("config", "user.name", "Fixture")
    git("config", "user.email", "tester@example.org")
    git("config", "commit.gpgSign", "false")
    (tmp_path / ".env.local").write_text("ghp_" + "x" * 35)
    git("add", ".env.local")
    git("commit", "-m", "Fixture one")
    (tmp_path / ".env.local").unlink()
    git("config", "user.email", "tester@users.noreply.github.com")
    git("commit", "-am", "Fixture two")
    findings = runpy.run_path(str(SCRIPTS / "check_index.py"))["inspect_history"](tmp_path)
    assert any("sensitive blob" in item for item in findings)
    assert any("sensitive path" in item for item in findings)
    assert any("email privacy" in item for item in findings)
    assert all("ghp_" not in item and "example.org" not in item for item in findings)
