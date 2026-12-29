"""Check one PBMC report against the requested QC policy, never the closest match."""

import argparse
import hashlib
import json
from pathlib import Path


BASELINES = json.loads((Path(__file__).resolve().parents[1] / "docs/PBMC_BASELINES.json").read_text())
PROFILES = ("default", "legacy")
CORE_STEPS = ("s02_qc", "s03_doublets", "s04_filter", "s05_normalize", "s06_cell_cycle",
              "s07_batch", "s08_clustering", "s09_markers", "s10_annotation")


def compare(case, report, profile="default"):
    dataset = BASELINES[case]
    baseline = dataset[profile]
    required = ("complete", "portable_export", "project_reopened", "step_statuses_restored",
                "checkpoint_unchanged_on_reopen", "import_form_restored", "ready_after_skipped_batch")
    errors = [key for key in required if report.get(key) is not True]
    if not report.get("input_sha256_before") or report.get("input_sha256_before") != report.get("input_sha256_after"):
        errors.append("input integrity")
    for key in ("loaded_shape", "rna_sha256"):
        if report.get(key) != dataset[key]:
            errors.append(key)
    if report.get("gene") != "MS4A1":
        errors.append("gene")
    env = report.get("environment", {})
    if (not all(env.get(key) for key in ("python", "os", "architecture", "scatelier"))
            or not env.get("packages", {}).get("scanpy") or "commit" not in env):
        errors.append("environment")
    params = report.get("parameters", {})
    if (report.get("qc_method") != baseline["qc_method"]
            or params.get("s02_qc", {}).get("qc_method") != baseline["qc_method"]):
        errors.append("qc_method")
    encoded = json.dumps(params, sort_keys=True, separators=(",", ":"), allow_nan=False)
    if hashlib.sha256(encoded.encode()).hexdigest() != baseline["parameters_sha256"]:
        errors.append("parameters")
    steps = report.get("steps", [])
    extra = ("s11_modules", "s15_genepanel") if case == "nextgem" else ()
    if tuple(step.get("module") for step in steps) != (*CORE_STEPS, *extra, "s19_export"):
        errors.append("workflow steps")
    for step in steps:
        allowed = ("skipped",) if step.get("module") == "s07_batch" else ("success", "warning")
        if step.get("status") not in allowed:
            errors.append(f"status: {step.get('module')}")
    exports = [s.get("cells") for s in steps if s.get("module") == "s19_export" and s.get("status") == "success"]
    if exports != [baseline["retained"]]:
        errors.append("retained")
    for key in ("cluster_count", "expressing_cells"):
        if report.get(key) != baseline[key]:
            errors.append(key)
    for key in ("cell_order_sha256", "partition_sha256"):
        if report.get("clustering", {}).get(key) != baseline[key]:
            errors.append(key)
    for group, section, size in (("filtering", "filtering", dataset["loaded_shape"][0]),
                                 ("labels", "cross_platform", baseline["retained"])):
        observed = report.get(section, {})
        if observed.get("n_cells") != size:
            errors.append(f"{section}.n_cells")
        for key, expected in baseline[group].items():
            if observed.get("sha256", {}).get(key) != expected:
                errors.append(f"{section}.{key}")
    if case == "nextgem":
        if report.get("reference_check", {}).get("direct_predictions_match") is not True:
            errors.append("direct_predictions_match")
        if report.get("model_sha256") != dataset["model_sha256"]:
            errors.append("model_sha256")
    return errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=BASELINES)
    parser.add_argument("report", type=Path)
    parser.add_argument("--profile", choices=PROFILES, default="default")
    args = parser.parse_args()
    report = json.loads(args.report.read_text(encoding="utf-8"))
    env = report.get("environment", {})
    expected = BASELINES[args.case][args.profile]["qc_method"]
    print(f"{args.case}/{args.profile}: QC expected={expected}, actual={report.get('qc_method')}; "
          f"{env.get('os')} {env.get('architecture')}, Python {env.get('python')}, "
          f"Scanpy {env.get('packages', {}).get('scanpy')}, commit {env.get('commit')}")
    differences = compare(args.case, report, args.profile)
    if differences:
        raise SystemExit("Review differences: " + ", ".join(differences))
    print("Recorded workflow endpoints match. This is not an accuracy test.")
