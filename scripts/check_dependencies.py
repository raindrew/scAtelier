"""Audit every macOS runtime pin without exemptions."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

from packaging.version import Version

PINS = Path(__file__).resolve().parents[1] / "packaging/macos/requirements.txt"


def assess(report, pins):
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
        if name.lower() == "pillow" and Version(item["version"]) < Version("13.1.0"):
            errors.append("Pillow 13.1.0 or newer is required for CVE-2026-137940.")
        for finding in item["vulns"]:
            errors.append(f"{pin}: {finding['id']} (fixes: {finding['fix_versions']})")
    if not scanned or len(scanned) != len(packages) or scanned != pins:
        errors.append("Audit coverage differs from the pinned dependency set.")
    return errors


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    pins = {line.strip() for line in PINS.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")}
    audit = subprocess.run(
        [sys.executable, "-m", "pip_audit", "--no-deps", "--disable-pip", "--progress-spinner",
         "off", "-r", str(PINS), "-f", "json"], stdout=subprocess.PIPE, check=False,
    )
    report = json.loads(audit.stdout)
    errors = assess(report, pins)
    if audit.returncode:
        errors.append(f"Dependency auditor exited with status {audit.returncode}.")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Reviewed {len(pins)} pins; no known findings.")


if __name__ == "__main__":
    main()
