"""Inspect complete wheel payloads, not only known source filenames."""

import base64
import csv
import hashlib
import io
from pathlib import Path
import runpy
import stat
import warnings
import zipfile

import pytest


ROOT = Path(__file__).resolve().parents[2]
inspect_wheel = runpy.run_path(str(ROOT / "scripts/provenance_check.py"))["wheel_issues"]


@pytest.fixture
def wheel_source(tmp_path):
    root = tmp_path / "project"
    sources = {
        "pyproject.toml": '[project]\nname="scatelier"\nversion="0.1.0"\n',
        "src/scatelier/__init__.py": '__version__="0.1.0"\n',
        "src/scatelier/resources/citations.json": "{}",
        "LICENSE": "scAtelier project license\n", "THIRD_PARTY_NOTICES.md": "Original third-party notices\n",
        "docs/SOURCE_PROVENANCE.json": "{}", "docs/SOURCE_BASELINE.json": "{}",
        "docs/THIRD_PARTY_INVENTORY.json": "{}",
        "r_scripts/README.md": "Optional R adapter documentation\n",
    }
    for name, text in sources.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    payload = {name.removeprefix("src/"): text.encode() for name, text in sources.items() if name.startswith("src/")}
    for name in ("SOURCE_PROVENANCE.json", "SOURCE_BASELINE.json", "THIRD_PARTY_INVENTORY.json"):
        payload["scatelier/" + name] = sources["docs/" + name].encode()
    payload["scatelier/THIRD_PARTY_NOTICES.md"] = sources["THIRD_PARTY_NOTICES.md"].encode()
    payload["scatelier/r_scripts/README.md"] = sources["r_scripts/README.md"].encode()
    payload["scatelier-0.1.0.dist-info/licenses/LICENSE"] = sources["LICENSE"].encode()
    payload["scatelier-0.1.0.dist-info/METADATA"] = b"Metadata-Version: 2.3\nName: scatelier\nVersion: 0.1.0\n"
    payload["scatelier-0.1.0.dist-info/WHEEL"] = b"Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n"
    return root, payload


def write_wheel(path, payload, *, wrong_record=None):
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer)
    for name, data in payload.items():
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
        writer.writerow([name, "sha256=" + ("wrong" if name == wrong_record else digest), str(len(data))])
    writer.writerow(["scatelier-0.1.0.dist-info/RECORD", "", ""])
    with zipfile.ZipFile(path, "w") as archive:
        for name, data in payload.items():
            archive.writestr(name, data)
        archive.writestr("scatelier-0.1.0.dist-info/RECORD", buffer.getvalue())
    return path


def test_complete_wheel_and_record_match(wheel_source, tmp_path):
    root, payload = wheel_source
    assert inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload)) == []


def test_finder_metadata_is_not_required_in_a_wheel(wheel_source, tmp_path):
    root, payload = wheel_source
    (root / "src/.DS_Store").write_bytes(b"Finder metadata")
    assert inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload)) == []
    payload[".DS_Store"] = b"Finder metadata"
    assert "unexpected_wheel_member:.DS_Store" in inspect_wheel(root, write_wheel(tmp_path / "extra.whl", payload))


def test_extra_code_outside_main_packages_is_not_ignored(wheel_source, tmp_path):
    root, payload = wheel_source
    payload["old_scripts/reference.py"] = b"unexpected code"
    assert "unexpected_wheel_member:old_scripts/reference.py" in inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload))


def test_changed_license_inventory_is_detected(wheel_source, tmp_path):
    root, payload = wheel_source
    payload["scatelier/THIRD_PARTY_INVENTORY.json"] = b'{"stale":true}'
    assert "stale_or_missing_wheel_member:scatelier/THIRD_PARTY_INVENTORY.json" in inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload))


@pytest.mark.parametrize("extra", ["../outside.py", "/absolute.py", "a\\b.py", "a//b.py"])
def test_invalid_archive_paths_are_reported_without_extraction(wheel_source, tmp_path, extra):
    root, payload = wheel_source
    payload[extra] = b"bad path"
    assert any(item.startswith("unsafe_wheel_member:") for item in inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload)))


def test_duplicate_names_are_rejected(wheel_source, tmp_path):
    root, payload = wheel_source
    path = write_wheel(tmp_path / "test.whl", payload)
    with zipfile.ZipFile(path, "a") as archive, warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        archive.writestr("scatelier/__init__.py", payload["scatelier/__init__.py"])
    assert "duplicate_wheel_members" in inspect_wheel(root, path)


def test_symlink_members_are_rejected(wheel_source, tmp_path):
    root, payload = wheel_source
    path = write_wheel(tmp_path / "test.whl", payload)
    with zipfile.ZipFile(path, "a") as archive:
        member = zipfile.ZipInfo("scatelier/link")
        member.create_system = 3
        member.external_attr = (stat.S_IFLNK | 0o777) << 16
        archive.writestr(member, "__init__.py")
    assert "wheel_symlink:scatelier/link" in inspect_wheel(root, path)


def test_metadata_identity_and_record_hashes_are_checked(wheel_source, tmp_path):
    root, payload = wheel_source
    payload["scatelier-0.1.0.dist-info/METADATA"] = b"Name: unexpected\nVersion: 9\n"
    result = inspect_wheel(root, write_wheel(tmp_path / "test.whl", payload, wrong_record="scatelier/__init__.py"))
    assert "wheel_project_metadata_mismatch" in result
    assert "wheel_record_mismatch:scatelier/__init__.py" in result


def test_bad_archives_and_unsupported_artifacts_fail_closed(wheel_source, tmp_path):
    root, _ = wheel_source
    artifact = tmp_path / "broken.whl"
    artifact.write_text("not a zip")
    assert inspect_wheel(root, artifact) == ["wheel_inspection_failed:BadZipFile"]
    assert inspect_wheel(root, tmp_path)[0].startswith("artifact_format_not_supported")


def test_source_symlinks_are_not_silently_omitted_from_baselines(tmp_path):
    source = tmp_path / "src"
    source.mkdir()
    external = tmp_path / "external.py"
    external.write_text("external")
    (source / "link.py").symlink_to(external)
    baseline = runpy.run_path(str(ROOT / "scripts/provenance_check.py"))["baseline"]
    with pytest.raises(ValueError, match="symlinks require explicit review"):
        baseline(tmp_path)
