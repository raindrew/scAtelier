"""Audit all macOS runtime pins. Public release checks have no exceptions."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen


PINS = Path(__file__).resolve().parents[1] / "packaging/macos/requirements.txt"
ADVISORY = "GHSA-rr9w-vmjp-9cg9"


def assess(report, pins, *, private_review=False):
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
        for finding in item["vulns"]:
            ids = {finding["id"], *finding["aliases"]}
            if (private_review and pin == "pillow==13.0.0" and ADVISORY in ids
                    and finding["fix_versions"] == []):
                print(f"::warning::{ADVISORY} affects {pin}. Private evaluation only; see SECURITY.md.")
            else:
                errors.append(f"{pin}: {finding['id']} (fixes: {finding['fix_versions']})")
    if not scanned or len(scanned) != len(packages) or scanned != pins:
        errors.append("Audit coverage differs from the pinned dependency set.")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--private-review", action="store_true")
    args = parser.parse_args()
    pins = {line.strip() for line in PINS.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")}
    audit = subprocess.run(
        [sys.executable, "-m", "pip_audit", "--no-deps", "--disable-pip", "--progress-spinner",
         "off", "-r", str(PINS), "-f", "json"], stdout=subprocess.PIPE, check=False,
    )
    report = json.loads(audit.stdout)
    errors = assess(report, pins, private_review=args.private_review)
    count = sum(len(item.get("vulns", [])) for item in report["dependencies"])
    if audit.returncode != int(count > 0):
        errors.append("Auditor status does not agree with the report.")
    if not errors and count:
        # PyPI's advisory feed may lag the maintainer's published fixed version.
        with urlopen("https://pypi.org/pypi/pillow/json", timeout=20) as response:
            releases = json.load(response)["releases"]
        if releases.get("13.1.0"):
            errors.append("Pillow 13.1.0 is available. Update the pin and review the advisory.")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Reviewed {len(pins)} pins; {count} known finding(s).")


if __name__ == "__main__":
    main()
