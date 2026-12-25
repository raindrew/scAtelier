"""Install a frozen app copy with fresh user directories and no developer PATH.

This is isolation on the current Mac, not a different Mac, VM or clean OS install.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


def inventory(root):
    records = {}
    for path in sorted(root.rglob("*")):
        if path.is_symlink():
            if not path.resolve().is_relative_to(root.resolve()):
                raise ValueError("External application symlink: " + str(path))
            records[path.relative_to(root).as_posix()] = {"symlink": str(path.readlink())}
        elif path.is_file():
            with path.open("rb") as handle:
                records[path.relative_to(root).as_posix()] = hashlib.file_digest(handle, "sha256").hexdigest()
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--app", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--with-gui", action="store_true")
    parser.add_argument("--require-gatekeeper", action="store_true",
                        help="Exit with status 2 if macOS rejects the copy or cannot finish its assessment.")
    args = parser.parse_args()
    source, output = args.app.resolve(), args.output.resolve()
    if output.is_relative_to(source):
        raise ValueError("Use an independent output directory.")
    before = inventory(source)
    output.mkdir(parents=True, exist_ok=False)
    installed = output / "Applications" / "scAtelier.app"
    installed.parent.mkdir()
    shutil.copytree(source, installed, symlinks=True)
    home, work = output / "user-home", output / "empty-workdir"
    home.mkdir()
    work.mkdir()
    env = {"HOME": str(home), "PATH": "/usr/bin:/bin:/usr/sbin:/sbin", "LANG": "en_US.UTF-8",
           "TMPDIR": str(output / "tmp"), "MPLCONFIGDIR": str(home / "plot-cache"),
           "NUMBA_CACHE_DIR": str(home / "jit-cache"), "XDG_CACHE_HOME": str(home / "cache"),
           "XDG_CONFIG_HOME": str(home / "config"), "XDG_DATA_HOME": str(home / "data"),
           "NUMBA_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "OMP_NUM_THREADS": "2"}
    Path(env["TMPDIR"]).mkdir()
    evidence = {"complete": False, "scope": __doc__, "fresh_os_or_other_mac_tested": False,
                "developer_python_path_used": False, "with_gui": args.with_gui,
                "require_gatekeeper": args.require_gatekeeper, "functional_checks_passed": False,
                "local_checks_passed": False}

    def save():
        (output / "validation.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")

    save()
    try:
        command = [str(installed / "Contents/MacOS/scAtelier"), "--self-check", "--output", str(output / "diagnostics")]
        if args.with_gui:
            command.append("--with-gui")
        result = subprocess.run(command, cwd=work, env=env, capture_output=True, text=True, timeout=180)
        (output / "stdout.txt").write_text(result.stdout, encoding="utf-8")
        (output / "stderr.txt").write_text(result.stderr, encoding="utf-8")
        report = json.loads((output / "diagnostics/self_check.json").read_text())
        if result.returncode or not all(report.get(k) is True for k in ("frozen", "complete", "success")):
            raise RuntimeError("The frozen application failed its self-check. See diagnostics/self_check.json")
        if inventory(installed) != before or inventory(source) != before:
            raise RuntimeError("An application bundle changed during the check")
        evidence["functional_checks_passed"] = True
        try:
            assessment = subprocess.run(["/usr/sbin/spctl", "--assess", "--type", "execute", "--verbose=2", str(installed)],
                                        capture_output=True, text=True, timeout=30)
            gatekeeper = {"status": "completed", "exit_code": assessment.returncode, "output": assessment.stderr.strip()}
        except subprocess.TimeoutExpired:
            gatekeeper = {"status": "not_completed", "exit_code": None, "error": "Assessment timed out after 30 seconds"}
        except OSError as exc:
            gatekeeper = {"status": "not_completed", "exit_code": None, "error": str(exc)}
        gatekeeper["accepted"] = gatekeeper["status"] == "completed" and gatekeeper["exit_code"] == 0
        gatekeeper["scope"] = "Read-only assessment; no bypass, signing, notarization or publishing"
        evidence.update(self_check=report, bundle_unchanged=True, source_app_unchanged=True,
                        jit_cache_used=bool(list((home / "jit-cache").rglob("*.nbc"))),
                        gatekeeper=gatekeeper, complete=True, local_checks_passed=gatekeeper["accepted"])
    except Exception as exc:
        evidence["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        save()
    print(json.dumps({key: value for key, value in evidence.items() if key != "self_check"}), flush=True)
    if args.require_gatekeeper and not evidence["local_checks_passed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
