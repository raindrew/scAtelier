"""Offline paired S10 regression checks. See docs/MYELOID.md for the manifest."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from validate_rare_immune import _metrics


CLASSES = ("DC2", "Monocytes", "Macrophages")


def _read(path, fields):
    data = pd.read_csv(path, dtype=str, keep_default_na=False)
    if not {"cell_id", *fields}.issubset(data.columns) or data.empty:
        raise ValueError("Missing columns or empty benchmark.")
    for key in ("cell_id", *fields):
        if data[key].str.strip().eq("").any():
            raise ValueError("Empty cell ID, reference or prediction.")
    if not data.cell_id.is_unique:
        raise ValueError("Repeated cell IDs.")
    return data.set_index("cell_id")


def compare(reference, baseline, candidate):
    ref = _read(reference, ["target"])
    old = _read(baseline, ["cell_type", "celltypist_subtype", "celltypist_label"])
    new = _read(candidate, ["cell_type", "myeloid_label", "celltypist_label"])
    if not ref.target.isin([*CLASSES, "OtherDC", "Other", "unlabeled"]).all():
        raise ValueError("Unexpected reference class.")
    for data in (old, new):
        if len(data.index.symmetric_difference(ref.index)):
            raise ValueError("Unmatched cell IDs; do not drop filtered or unknown calls.")
    old, new = old.loc[ref.index], new.loc[ref.index]
    if not old.celltypist_label.equals(new.celltypist_label):
        raise ValueError("The underlying broad classifier calls differ.")
    if not new.myeloid_label.replace("DC2", "DC").equals(new.cell_type):
        raise ValueError("Inconsistent tissue and broad labels.")
    known = ref.target.ne("unlabeled")
    if not known.any():
        raise ValueError("No evaluable reference cells.")
    old_dc2 = old.celltypist_subtype.eq("DC2")
    if "rare_rule" in old:
        old_dc2 |= old.rare_rule.eq("cDC2")
    before = old.cell_type.mask(old.cell_type.eq("DC") & old_dc2, "DC2")
    if "myeloid_applied" in new:
        changed = before.ne(new.myeloid_label).map({True: "True", False: "False"})
        if not changed.equals(new.myeloid_applied):
            raise ValueError("Changed calls do not match tissue review evidence.")
    calls = {"before": before[known], "after": new.myeloid_label[known]}
    truth = ref.target[known]
    groups = None
    if "donor" in ref:
        if ref.donor.str.strip().eq("").any():
            raise ValueError("Missing donor.")
        groups = ref.loc[known].groupby("donor").groups
    # Include unscored calls in reproducibility checks. The reference digest
    # fixes cell order, so the report need not contain IDs or donor names.
    digest = hashlib.sha256(json.dumps(new.myeloid_label.tolist()).encode()).hexdigest()
    result = {"cells": len(ref), "known": len(truth), "calls_sha256": digest, "tasks": {}}
    for task in (*CLASSES, "DC"):
        positive = truth.isin(["DC2", "OtherDC"]) if task == "DC" else truth.eq(task)
        if not positive.any():
            continue
        row = {}
        for name, values in calls.items():
            predicted = values.isin(["DC", "DC2", "pDC"]) if task == "DC" else values.eq(task)
            row[name] = _metrics(positive, predicted)
            if groups is not None:
                per_group = [_metrics(positive.loc[ix], predicted.loc[ix])["f1"]
                             for ix in groups.values() if positive.loc[ix].any()]
                row[name].update(macro_f1=sum(per_group) / len(per_group), groups=len(per_group),
                                 group_f1=per_group)
        result["tasks"][task] = row
    if not result["tasks"]:
        raise ValueError("No positive myeloid references.")
    return result


def _digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _rerun(source, tissue, reference, baseline):
    import anndata as ad
    from scatelier.engine.modules.s10_annotation import S10Annotation
    from scatelier.engine.shared.reference_labels import missing_models

    params = {"method": "rare_immune", "immune_tissue": tissue}
    if missing_models(params):
        raise ValueError("Install both trusted CellTypist immune models before offline validation.")
    data = ad.read_h5ad(source)
    # Never pass donor, reference labels, existing embeddings or clusters to S10.
    data.obs = pd.DataFrame({"leiden": "0"}, index=data.obs_names)
    data.obsm.clear()
    data.uns.clear()
    with TemporaryDirectory() as folder:
        step = S10Annotation().run(data, params, folder)
        if not step.success:
            raise ValueError("Annotation failed; no scores recorded.")
        return compare(reference, baseline, Path(folder) / "10-annotation/celltypist_evidence.csv")


def run(manifest, expected=None, *, rerun=False, exact=False):
    path = Path(manifest)
    cases = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(cases, dict) or not cases:
        raise ValueError("No cohorts.")
    reports = {}
    for name, case in cases.items():
        ref, base = (path.parent / case[key] for key in ("reference", "baseline"))
        tissue = case["tissue"]
        if tissue not in ("lung", "gut", "blood"):
            raise ValueError("Invalid tissue.")
        source = path.parent / case["matrix"]
        checks = {"tissue": tissue, "matrix_sha256": _digest(source),
                  "baseline_sha256": _digest(base), "reference_sha256": _digest(ref)}
        if expected is not None and any(expected.get(name, {}).get(k) != v for k, v in checks.items()):
            raise ValueError("Benchmark inputs changed.")
        if rerun:
            row = _rerun(source, tissue, ref, base)
        else:
            row = compare(ref, base, path.parent / case["candidate"])
        row.update(checks)
        reports[name] = row

    failures = []
    if expected is not None:
        if set(reports) != set(expected):
            raise ValueError("Cohort list changed.")
        for name, report in reports.items():
            saved = expected[name]
            if exact and saved["calls_sha256"] != report["calls_sha256"]:
                failures.append(f"{name}/cell_labels")
            for key in ("cells", "known"):
                if saved[key] != report[key]:
                    raise ValueError("Benchmark inputs changed.")
            if set(report["tasks"]) != set(saved["tasks"]):
                raise ValueError("Reference tasks changed.")
            for task, scores in report["tasks"].items():
                prior = saved["tasks"][task]["after"]
                current = scores["after"]
                for i, (before, after) in enumerate(zip(prior.get("group_f1", []),
                                                       current.get("group_f1", []), strict=True)):
                    if after + 1e-12 < before:
                        failures.append(f"{name}/{task}/group_{i + 1}/f1")
                for metric in ("f1", "macro_f1", "recall", "precision"):
                    if metric not in current:
                        continue
                    target = prior[metric]
                    if target is not None and (current[metric] is None or current[metric] + 1e-12 < target):
                        failures.append(f"{name}/{task}/{metric}")
    return reports, failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--rerun", action="store_true", help="Run S10 locally instead of loading candidate CSVs.")
    parser.add_argument("--exact", action="store_true", help="Also require identical cell calls, even for unlabeled cells.")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", type=Path)
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    if args.exact and not args.check:
        parser.error("--exact requires --check")
    expected = json.loads(args.check.read_text(encoding="utf-8")) if args.check else None
    if args.check and not isinstance(expected, dict):
        parser.error("Invalid baseline.")
    reports, failures = run(args.manifest, expected, rerun=args.rerun, exact=args.exact)
    if args.record:
        with args.record.open("x", encoding="utf-8") as handle:
            json.dump(reports, handle, indent=2, allow_nan=False)
    print(json.dumps({"cohorts": len(reports), "regressions": failures}))
    raise SystemExit(bool(failures))
