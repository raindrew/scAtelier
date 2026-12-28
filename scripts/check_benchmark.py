"""Compare a local Qt workflow report with the recorded public PBMC endpoints."""

import argparse
import json
from pathlib import Path


# b0d47f8, macOS arm64. No paths, barcodes or sampled expression values.
BASELINES = {
    "pbmc3k": {
        "loaded_shape": [2700, 32738],
        "rna_sha256": "6d2e79609b3d639d3dc25ac4ad263970a4313025c70d27f8fdd896bc050e688b",
        "retained": 2528, "cluster_count": 6, "expressing_cells": 397,
        "cell_order_sha256": "c7a7d4ec6484bb8269f4f0110a76e073387bbc607eb220d9d577fe72f8c546d1",
        "partition_sha256": "5c9419962a8120c908d6bb12d7920b944228f38d0f9f33a63d850f8780a651b4",
    },
    "nextgem": {
        "loaded_shape": [5527, 33538],
        "rna_sha256": "13d239f9997428faa65c598ce41e4959daa35bac45562f1ff2f5007f80302b0e",
        "retained": 4238, "cluster_count": 10, "expressing_cells": 397,
        "cell_order_sha256": "0b17dbe84b68b4c28b2bfc8168d41698be31c04db58b3320f71a79027b26f9ba",
        "partition_sha256": "32f483f348f6f0ea079b20b059e2b99b25d7c3121db0e7379089d7b54deb5d1e",
        "cell_type": "d22a3ef944f8f8a3631c92788f4ad04b057078ee99037bc7ceabc4ec633bf10f",
        "celltypist_subtype": "cabcf164457f2930b8bcc2441486bd6d9424e9f3af70f0c2149cce647debca97",
        "MS4A1_positive": "645c4521f61032822881b9eec0e43f120342a8da2d3dc320eab2f76309285afd",
    },
}


def compare(case, report):
    required = ("complete", "portable_export", "project_reopened", "step_statuses_restored",
                "checkpoint_unchanged_on_reopen", "import_form_restored")
    errors = [key for key in required if report.get(key) is not True]
    if not report.get("input_sha256_before") or report.get("input_sha256_before") != report.get("input_sha256_after"):
        errors.append("input integrity")
    if report.get("gene") != "MS4A1":
        errors.append("gene")
    observed = {key: report.get(key) for key in ("loaded_shape", "rna_sha256", "cluster_count", "expressing_cells")}
    for key in ("cell_order_sha256", "partition_sha256"):
        observed[key] = report.get("clustering", {}).get(key)
    exports = [step.get("cells") for step in report.get("steps", [])
               if step.get("module") == "s19_export" and step.get("status") == "success"]
    observed["retained"] = exports[0] if len(exports) == 1 else None
    if case == "nextgem":
        if report.get("reference_check", {}).get("direct_predictions_match") is not True:
            errors.append("direct_predictions_match")
        for key in ("cell_type", "celltypist_subtype", "MS4A1_positive"):
            observed[key] = report.get("cross_platform", {}).get("sha256", {}).get(key)
    return errors + [key for key, expected in BASELINES[case].items() if observed.get(key) != expected]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=BASELINES)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    differences = compare(args.case, json.loads(args.report.read_text(encoding="utf-8")))
    if differences:
        raise SystemExit("Review differences: " + ", ".join(differences))
    print(f"{args.case}: recorded workflow endpoints match. This is not an accuracy test.")
