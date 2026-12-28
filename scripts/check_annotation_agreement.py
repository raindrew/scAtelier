"""Compare harmonized, blinded cell calls by exact ID. No positional joins."""

import argparse
from pathlib import Path

import pandas as pd


def compare(reference, decisions, calls):
    """Reference: label and optional group; decisions: all IDs; calls: retained IDs."""
    for frame, key in ((reference, "label"), (decisions, "retained"), (calls, "cell_type")):
        if frame.empty or key not in frame or not frame.index.is_unique or frame.index.hasnans:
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
    joined = reference.copy()
    joined["prediction"] = calls.cell_type
    joined["retained"] = flags == "true"
    # Exclusions must be declared before evaluation, never inferred from predictions.
    joined = joined[~joined.label.isin(["Excluded", "Unknown"])].copy()
    if joined.empty:
        raise ValueError("No evaluable reference labels.")
    summaries, classes = [], []
    groups = [("overall", "", joined)]
    if "group" in joined:
        groups.extend(("group", key, part) for key, part in joined.groupby("group", observed=True))
    for scope, key, original in groups:
        kept = original[original.retained]
        correct = kept.prediction.eq(kept.label)
        assigned = kept.prediction.ne("Unknown")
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
        summaries.append(dict(scope=scope, group=key, input_cells=len(original), retained=len(kept),
                              assigned=int(assigned.sum()), correct=int(correct.sum()),
                              agreement=correct.mean(), coverage=assigned.mean(),
                              macro_f1=sum(f1s)/len(f1s) if f1s else None,
                              end_to_end=correct.sum()/len(original)))
    return pd.DataFrame(summaries), pd.DataFrame(classes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "decisions", "calls", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()

    def read(path):
        df = pd.read_csv(path, keep_default_na=False, dtype=str)
        return df.set_index(df.columns[0])

    summary, classes = compare(read(args.reference), read(args.decisions), read(args.calls))
    args.output.mkdir(parents=True, exist_ok=False)
    summary.to_csv(args.output / "agreement.csv", index=False)
    classes.to_csv(args.output / "classes.csv", index=False)


if __name__ == "__main__":
    main()
