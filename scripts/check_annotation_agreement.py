"""Compare harmonized, blinded cell calls by exact ID. No positional joins."""

import argparse
from pathlib import Path

import pandas as pd

from scatelier.engine.shared.label_agreement import score_labels
from scatelier.engine.shared.samples import cell_table_header


def compare(reference, decisions, calls):
    """Reference: label and optional group; decisions: all IDs; calls: retained IDs."""
    for frame, key in ((reference, "label"), (decisions, "retained"), (calls, "cell_type")):
        if ((frame.empty and key != "cell_type") or key not in frame or not frame.columns.is_unique
                or not frame.index.is_unique or frame.index.hasnans):
            raise ValueError(f"Require unique cell IDs and a nonempty {key} column.")
        if (frame.index.astype(str).str.strip() == "").any() or frame[key].isna().any() or (
                frame[key].astype(str).str.strip() == "").any():
            raise ValueError(f"Blank cell ID or {key}.")
    flags = decisions.retained.astype(str).str.lower()
    if not flags.isin(["true", "false"]).all():
        raise ValueError("Expected explicit True/False retention decisions.")
    if len(reference.index.symmetric_difference(decisions.index)) or len(
            calls.index.symmetric_difference(flags.index[flags == "true"])):
        raise ValueError("Cell IDs must match all inputs and exactly the retained cells.")
    if "group" in reference and (reference.group.isna().any() or reference.group.astype(str).str.strip().eq("").any()):
        raise ValueError("Group labels must be complete.")
    joined = reference[["label"] + (["group"] if "group" in reference else [])].copy()
    joined["label"] = joined.label.astype("string").str.strip()
    joined["prediction"] = calls.cell_type.astype("string").str.strip()
    joined["retained"] = flags == "true"
    # Exclusions must be declared before evaluation, never inferred from predictions.
    joined = joined.join(score_labels(joined.label, joined.prediction))
    summaries, classes = [], []
    groups = [("overall", "", joined)]
    if "group" in joined:
        groups.extend(("group", key, part) for key, part in joined.groupby("group", observed=True))
    for scope, key, population in groups:
        original = population[population.eligible]
        kept = original[original.retained]
        f1s = []
        for label, count in original.label.value_counts().items():
            truth, predicted = kept.label.eq(label), kept.prediction.eq(label)
            tp = int((truth & predicted).sum())
            n, p = int(truth.sum()), int(predicted.sum())
            f1 = 2 * tp / (n + p) if n + p else None
            if n:
                f1s.append(f1)
            classes.append(dict(scope=scope, group=key, label=label, input_cells=count,
                                retained=n, predicted=p, correct=tp, retention=n/count,
                                precision=tp/p if p else None, recall=tp/n if n else None, f1=f1))
        total = len(population)
        summaries.append(dict(scope=scope, group=key, total_cells=total,
                              unscored=total-len(original), reference_coverage=len(original)/total,
                              input_cells=len(original), retained=len(kept),
                              assigned=int(kept.assigned.sum()), correct=int(kept.matched.sum()),
                              agreement=kept.matched.mean() if len(kept) else None,
                              coverage=kept.assigned.mean() if len(kept) else None,
                              macro_f1=sum(f1s)/len(f1s) if f1s else None,
                              end_to_end=kept.matched.sum()/len(original) if len(original) else None))
    columns = "scope group label input_cells retained predicted correct retention precision recall f1".split()
    return pd.DataFrame(summaries), pd.DataFrame(classes, columns=columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "decisions", "calls", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()

    def read(path):
        cell_table_header(path)
        df = pd.read_csv(path, keep_default_na=False, dtype=str)
        return df.set_index(df.columns[0])

    summary, classes = compare(read(args.reference), read(args.decisions), read(args.calls))
    args.output.mkdir(parents=True, exist_ok=False)
    summary.to_csv(args.output / "agreement.csv", index=False)
    classes.to_csv(args.output / "classes.csv", index=False)


if __name__ == "__main__":
    main()
