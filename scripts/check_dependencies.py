"""Audit all macOS runtime pins. Strict by default, with one bounded beta decision."""

import argparse
from datetime import date, datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import tomllib
from urllib.request import urlopen

from packaging.version import Version


PINS = Path(__file__).resolve().parents[1] / "packaging/macos/requirements.txt"
ADVISORY = "GHSA-rr9w-vmjp-9cg9"
CVE = "CVE-2026-137940"
REVIEW_BY = date(2027, 1, 31)


def beta_checks(advisory, releases, version, today):
    errors = []
    if version != "0.1.0" or today >= REVIEW_BY:
        errors.append("The source beta decision needs a new review.")
    if (advisory["ghsa_id"] != ADVISORY or advisory["cve_id"] != CVE
            or advisory["severity"] not in {"low", "medium"} or advisory["withdrawn_at"] is not None):
        errors.append("Pillow advisory changed; reassess before proceeding.")
    affected = [v for v in advisory["vulnerabilities"] if v["package"]["ecosystem"] == "pip"
                and v["package"]["name"].lower() == "pillow"]
    if (len(affected) != 1 or affected[0]["first_patched_version"] is not None
            or affected[0]["vulnerable_version_range"] != "<= 13.0.0"):
        errors.append("Pillow affected versions or patch status changed.")
    if not any(not f["yanked"] for f in releases.get("13.0.0", [])):
        errors.append("Missing PyPI release evidence.")
    for name, files in releases.items():
        if (files and not Version(name).is_prerelease and Version(name) > Version("13.0.0")
                and any(not file["yanked"] for file in files)):
            errors.append("A newer Pillow release is available. Review and update the pin.")
            break
    return errors


def assess(report, pins, *, source_beta=False):
    packages = report["dependencies"]
    scanned = set()
    errors = []
    for item in packages:
        name = item["name"]
        if item.get("skip_reason"):
            errors.append(f"Skipped dependency: {name}")
            continue
        pin = f"{name}=={item['version']}"
        scanned.add(pin)
        if pin == "pillow==13.0.0" and not item["vulns"]:
            errors.append("Known Pillow advisory missing from audit. Review the source before proceeding.")
        for finding in item["vulns"]:
            ids = {finding["id"], *finding["aliases"]}
            if (source_beta and pin == "pillow==13.0.0" and ids == {ADVISORY, CVE}
                    and finding["fix_versions"] == []):
                print(f"::warning::{ADVISORY} affects {pin}. Source beta review only; see SECURITY.md.")
            else:
                errors.append(f"{pin}: {finding['id']} (fixes: {finding['fix_versions']})")
    if not scanned or len(scanned) != len(packages) or scanned != pins:
        errors.append("Audit coverage differs from the pinned dependency set.")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-beta", action="store_true", help="Apply the documented 0.1.0 source-only decision.")
    args = parser.parse_args()
    pins = {line.strip() for line in PINS.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")}
    audit = subprocess.run(
        [sys.executable, "-m", "pip_audit", "--no-deps", "--disable-pip", "--progress-spinner",
         "off", "-r", str(PINS), "-f", "json"], stdout=subprocess.PIPE, check=False,
    )
    report = json.loads(audit.stdout)
    errors = assess(report, pins, source_beta=args.source_beta)
    count = sum(len(item.get("vulns", [])) for item in report["dependencies"])
    if audit.returncode != int(count > 0):
        errors.append("Auditor status does not agree with the report.")
    if not errors and count:
        if count != 1:
            errors.append("Unexpected number of advisory records.")
        with urlopen(f"https://api.github.com/advisories/{ADVISORY}", timeout=20) as response:
            advisory = json.load(response)
        with urlopen("https://pypi.org/pypi/pillow/json", timeout=20) as response:
            releases = json.load(response)["releases"]
        root = PINS.parents[2]
        version = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
        errors.extend(beta_checks(advisory, releases, version, datetime.now(timezone.utc).date()))
        if any("ImageMath" in path.read_text(encoding="utf-8") for path in (root / "src").rglob("*.py")):
            errors.append("Application image processing changed; review Pillow use.")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Reviewed {len(pins)} pins; {count} known finding(s).")


if __name__ == "__main__":
    main()
