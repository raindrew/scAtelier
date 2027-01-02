"""Build an aggregate SCimilarity reference from harmonized development embeddings."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from scatelier.engine.shared import scimilarity as encoder


def build(rows, vectors):
    keys = ["study", "donor", "subtype", "label"]
    if (rows.empty or rows[keys].isna().any().any()
            or any(rows[k].astype(str).str.strip().eq("").any() for k in keys)
            or vectors.shape != (len(rows), encoder.DIM) or not np.isfinite(vectors).all()
            or not np.allclose(np.linalg.norm(vectors, axis=1), 1, atol=1e-4)):
        raise ValueError("Expected aligned labels and unit embeddings.")
    rows = rows.reset_index(drop=True)
    groups = rows.groupby(["study", "donor"], sort=True).ngroup()
    records = []
    for _, frame in rows.groupby(keys, sort=True, observed=True):
        if len(frame) < 20:
            continue
        center = vectors[frame.index].astype(float).mean(axis=0)
        norm = np.linalg.norm(center)
        if norm < 1e-6:
            raise ValueError("Undefined center.")
        records.append([int(groups.iloc[frame.index[0]]), frame.label.iloc[0],
                        len(frame), (center / norm).round(6).tolist()])
    if len({r[0] for r in records}) < 2 or len({r[1] for r in records}) < 2:
        raise ValueError("Need multiple reference donors and classes.")
    return {"encoder": encoder.ENCODER, "centers": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, help="study, donor, subtype, label and e0 through e127")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    panel = pd.read_csv(args.panel, dtype={"donor": str})
    result = build(panel, panel[[f"e{i}" for i in range(encoder.DIM)]].to_numpy(float))
    with args.output.open("x", encoding="ascii") as out:
        out.write(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
