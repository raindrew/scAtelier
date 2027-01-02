"""Compare frozen S10 runs with GSE149938 sort records; output aggregates only."""

import argparse
import json

from check_dc2_audit import aligned, digest, read
from check_protein_review import paired

NEUTROPHILS = ("matureN", "metaN", "myeN", "proN")
MONOCYTES = ("claM", "interM", "nonM")
OTHER = ("T", "NK", "B", "Ery", "Mo")


def audit(before, after, reference):
    labels = read(reference, ["group", "sort"])
    old, new = [aligned(read(path, ["cell_type"]), labels.index).cell_type for path in (before, after)]
    group, stage = labels.group, labels["sort"]
    if (not group.isin([*OTHER, "Neu", "unlabeled"]).all()
            or not group.eq("Neu").equals(stage.isin(NEUTROPHILS))
            or (stage.isin(MONOCYTES) & group.ne("Mo")).any()
            or not group.eq("unlabeled").equals(stage.eq("unlabeled"))):
        raise ValueError("Inconsistent or unknown sort records.")
    positive = stage.eq("matureN")
    negative = group.isin(OTHER)
    if not positive.any() or not negative.any():
        raise ValueError("Both mature neutrophils and independent negative sorts are required.")
    gran = [c.isin(["Granulocytes", "Neutrophils"]) for c in (old, new)]
    # Precursors are neither mature positives nor negatives. Never drop
    # abstentions from recall or infer labels for unmatched barcodes.
    report = paired(positive, negative, *gran)
    report["reference_sha256"] = digest(labels[["group", "sort"]])
    report["unmatched"] = int(group.eq("unlabeled").sum())
    report["strata"] = {}
    for key in (*NEUTROPHILS, *MONOCYTES):
        mask = stage.eq(key)
        report["strata"][key] = dict(
            cells=int(mask.sum()), granulocytes=[int((v & mask).sum()) for v in gran],
            monocytes=[int((c.eq("Monocytes") & mask).sum()) for c in (old, new)],
            unknown=[int((c.eq("Unknown") & mask).sum()) for c in (old, new)])
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "reference"):
        parser.add_argument(name)
    args = parser.parse_args()
    print(json.dumps(audit(args.before, args.after, args.reference), indent=2, allow_nan=False))
