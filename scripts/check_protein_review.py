"""Audit one capture against protein-only gates or independent hash tags."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_dc2_audit import aligned, digest, read
from validate_rare_immune import _metrics

PANEL = ("CD1c", "HLA-DR", "CD11c", "CD19", "CD20", "CD3", "CD56", "CD303",
         "CD14", "CD64", "CD88", "CD163", "CD141")


def protein_masks(adt, singlet, scale=1.):
    """Study-specific contrasts for GSE284727, not general clinical gates."""
    if (not adt.index.equals(singlet.index) or not adt.index.is_unique or not adt.columns.is_unique
            or not set(PANEL).issubset(adt) or len(adt.columns) < 100 or not .9 <= scale <= 1.1):
        raise ValueError("Expected an aligned, broad ADT-only panel and valid gate scale.")
    raw = adt.to_numpy(dtype=float)
    if not np.isfinite(raw).all() or (raw < 0).any() or not np.equal(raw, np.floor(raw)).all():
        raise ValueError("Expected finite, nonnegative ADT counts.")
    if (adt[list(PANEL)].nunique() <= 1).any():
        raise ValueError("Missing or uninformative gating antibody.")
    log = np.log2(adt.astype(float) + 1.)
    centered = log.sub(log.median())
    z = centered.sub(centered.median(axis=1), axis=0)
    lineage = z[["CD19", "CD20", "CD3", "CD56", "CD303"]].max(axis=1)
    mono = z[["CD14", "CD64", "CD88", "CD163"]].max(axis=1)
    positive = (singlet & (adt.CD1c >= 15) & (z.CD1c >= 3 * scale)
                & (z["HLA-DR"] >= 2.5 * scale) & (z.CD11c >= 2.5 * scale)
                & (lineage < 2) & (mono < 2) & (z.CD141 < 2))
    negative = (singlet & (z.CD1c < 1.5) & ((mono >= 2.5) | (lineage >= 2.5) | (z.CD141 >= 3)))
    return positive, negative


def boolean(series, *, nullable=False):
    if not series.isin(["True", "False"] + ([""] if nullable else [])).all():
        raise ValueError("Invalid call flag.")
    return series.eq("True")


def paired(positive, negative, before, after):
    mask = positive | negative
    if not mask.any() or (positive & negative).any():
        raise ValueError("Missing or overlapping reference groups.")
    return {"positive": int(positive.sum()), "negative": int(negative.sum()),
            "unscored": int((~mask).sum()), "unscored_calls": int((~mask & after).sum()),
            "before": _metrics(positive[mask], before[mask]), "after": _metrics(positive[mask], after[mask]),
            "gains": int((~before & after & positive).sum()), "losses": int((before & ~after & positive).sum()),
            "extra_conflicts": int((~before & after & negative).sum())}


def audit(before, after, reference, adt=None, *, refit=False):
    """Reference must include every cell, including negatives and unassigned tags."""
    field = "myeloid_label" if adt is not None else "predicted_doublet"
    new = read(after, [field])
    old = aligned(read(before, [field]), new.index)
    tags = aligned(read(reference, ["hash"]), new.index)["hash"]
    if not tags.isin(["Singlet", "Doublet", "Negative", "Unassigned"]).all():
        raise ValueError("Unrecognized hash label.")
    single = tags.eq("Singlet")
    report = {"cells": len(new), "hash_counts": tags.value_counts().to_dict(),
              "before_sha256": digest(old[[field]]), "after_sha256": digest(new[[field]])}
    if adt is not None:
        if refit:
            raise ValueError("Use --refit only for doublet tables.")
        proteins = aligned(read(adt, PANEL), new.index).astype(float)
        before_dc, after_dc = old[field].eq("DC2"), new[field].eq("DC2")
        bridge = boolean(new.bridge_applied)
        precursor = (boolean(new.precursor_applied) if "precursor_applied" in new
                     else bridge & False)
        if precursor.any():
            values = new.loc[precursor, ["state_support", "state_margin", "state_stability"]].astype(float)
            if (not np.isfinite(values).all().all() or (precursor & bridge).any()
                    or not new.loc[precursor, "rare_rule"].eq("state:DC2").all()
                    or not new.loc[precursor, field].eq("DC2").all()
                    or not boolean(new.loc[precursor, "state_applied"]).all()
                    or not (values.state_stability.eq(1) & values.state_margin.ge(2)
                            & values.state_support.between(.90, 1)).all()):
                raise ValueError("Invalid precursor review.")
        unchanged = ~(bridge | precursor)
        if (not bridge.equals(new.rare_rule.eq("cross:DC2")) or (bridge & ~after_dc).any()
                or not new.loc[bridge, "cell_type"].eq("DC").all()
                or not new.loc[bridge, "pre_bridge_label"].isin(["Unknown", "DC", "MNP", "DC precursor", "Mono-mac"]).all()
                or not new.loc[unchanged, field].equals(old.loc[unchanged, field])):
            raise ValueError("Unexplained annotation changes.")
        report["bridge_calls"] = int(bridge.sum())
        report["precursor_calls"] = int(precursor.sum())
        report["net_additions"] = int((after_dc & ~before_dc).sum())
        for scale in (.9, 1., 1.1):
            pos, neg = protein_masks(proteins, single, scale)
            report[f"gate_{scale}"] = paired(pos, neg, before_dc, after_dc)
    else:
        prior, current = boolean(old[field]), boolean(new[field])
        extra = boolean(new.doublet_mix_call, nullable=True)
        if not new.scrublet_call.equals(old.scrublet_call):
            raise ValueError("Primary calls differ.")
        if refit:
            for frame, calls in ((old, prior), (new, current)):
                primary = boolean(frame.scrublet_call, nullable=True)
                joint = boolean(frame.doublet_recovered, nullable=True)
                mix = boolean(frame.doublet_mix_call, nullable=True)
                candidates = boolean(frame.doublet_candidate, nullable=True)
                if ((primary & joint).any() or not calls.equals(primary | joint)
                        or (mix & ~joint).any() or (calls & candidates).any()):
                    raise ValueError("Contradictory doublet evidence.")
            priority = boolean(new.doublet_priority, nullable=True)
            if (priority & ~boolean(new.doublet_candidate, nullable=True)).any():
                raise ValueError("Priority is not a subset of review candidates.")
            report["priority"] = paired(tags.eq("Doublet"), single, current, current | priority)
            report["default_exclusions_before_qc"] = paired(
                tags.eq("Doublet"), single, prior & ~boolean(old.doublet_mix_call, nullable=True), current & ~extra)
        elif (not current.equals(prior | extra) or not extra.equals(current & ~prior)
              or (extra & ~boolean(old.doublet_candidate, nullable=True)).any()
              or (extra & ~boolean(new.doublet_recovered, nullable=True)).any()):
            raise ValueError("Unexplained doublet changes.")
        report["calls"] = paired(tags.eq("Doublet"), single, prior, current)
        report["mixture_calls"] = int(extra.sum())
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("reference", type=Path, help="CSV: cell_id,hash")
    parser.add_argument("--adt", type=Path, help="GSE284727 counts, cell_id then antibody columns, without HTO")
    parser.add_argument("--refit", action="store_true", help="Compare v2 to v3 pair fits, requiring identical primary calls.")
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False, indent=2))
