"""Audit all macOS runtime pins. Strict by default, with one bounded beta decision."""

import argparse
from datetime import date, datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import tomllib
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from packaging.version import Version


PINS = Path(__file__).resolve().parents[1] / "packaging/macos/requirements.txt"
ADVISORY = "GHSA-rr9w-vmjp-9cg9"
CVE = "CVE-2026-137940"
REVIEW_BY = date(2027, 1, 31)
SOURCE_BETAS = {"0.1.0": "v0.1.0-beta", "0.2.0b1": "v0.2.0-beta"}
MAX_RETRY_WAIT = 90


def retry_delay(error):
    """Honor GitHub's minimum wait, without retrying unrelated permission errors."""
    if error.code not in (403, 429):
        return None
    exhausted = error.headers.get("X-RateLimit-Remaining") == "0"
    retry_after = error.headers.get("Retry-After")
    if not exhausted and retry_after is None and error.code == 403:
        if b"rate limit" not in error.read(2048).lower():
            return None
    try:
        delay = int(retry_after) if retry_after is not None else None
        if delay is not None and delay < 0:
            return None
        if exhausted and (delay is None or "X-RateLimit-Reset" in error.headers):
            reset = int(error.headers["X-RateLimit-Reset"])
            delay = max(delay or 0, reset - int(time.time()) + 1)
    except (KeyError, TypeError, ValueError):
        return None
    # Secondary limits without a Retry-After header require at least a minute.
    return 60 if delay is None else max(1, delay)


def fetch_advisory(token):
    request = Request(f"https://api.github.com/advisories/{ADVISORY}",
                      headers={"Accept": "application/vnd.github+json"})
    if token:
        request.add_unredirected_header("Authorization", f"Bearer {token}")
    for attempt in range(2):
        try:
            with urlopen(request, timeout=20) as response:
                if response.geturl() != request.full_url:
                    raise SystemExit("Unexpected GitHub advisory redirect; audit incomplete.")
                return json.load(response)
        except HTTPError as error:
            with error:
                delay = retry_delay(error)
            if delay is None:
                raise SystemExit(f"GitHub advisory request failed (HTTP {error.code}); audit incomplete.") from None
            if attempt or delay > MAX_RETRY_WAIT:
                raise SystemExit(f"GitHub advisory rate limit (HTTP {error.code}); "
                                 f"audit incomplete. Retry after {delay}s.") from None
            print(f"GitHub advisory rate limit; retrying once in {delay}s.", flush=True)
            time.sleep(delay)


def beta_checks(advisory, releases, version, today, *, ref=""):
    errors = []
    if version not in SOURCE_BETAS or today >= REVIEW_BY:
        errors.append("The source beta decision needs a new review.")
    if ref.startswith("refs/tags/") and ref.removeprefix("refs/tags/") != SOURCE_BETAS.get(version):
        errors.append("Tag does not match the reviewed source beta.")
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
    parser.add_argument("--source-beta", action="store_true", help="Apply the documented source-only beta decision.")
    args = parser.parse_args()
    # Keep the step-scoped credential out of pip-audit and its child processes.
    token = os.environ.pop("SCATELIER_ADVISORY_TOKEN", None)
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
        advisory = fetch_advisory(token)
        with urlopen("https://pypi.org/pypi/pillow/json", timeout=20) as response:
            releases = json.load(response)["releases"]
        root = PINS.parents[2]
        version = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
        errors.extend(beta_checks(advisory, releases, version, datetime.now(timezone.utc).date(),
                                  ref=os.environ.get("GITHUB_REF", "")))
        if any("ImageMath" in path.read_text(encoding="utf-8") for path in (root / "src").rglob("*.py")):
            errors.append("Application image processing changed; review Pillow use.")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Reviewed {len(pins)} pins; {count} known finding(s).")


if __name__ == "__main__":
    main()
