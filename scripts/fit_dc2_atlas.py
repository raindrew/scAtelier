"""Build donor-balanced rank profiles from the pinned Joseph et al. leukocyte atlas."""

import argparse
import hashlib
import json
from pathlib import Path

from anndata.io import read_elem
import h5py
import numpy as np
from scipy.stats import rankdata

from scatelier.engine.shared import dc2_audit, myeloid
from scatelier.engine.shared.reference_labels import _symbols

SOURCE_SHA256 = "afa4670876b7421e9ce1d2fd74e74bcdacc63e1371fae0e8ce0eb86c10173b8e"
POPULATIONS = {
    "DC2": "Myeloid Dendritic Type 2", "DC1": "Myeloid Dendritic Type 1",
    "pDC": "Plasmacytoid Dendritic", "Classical": "Classical Monocyte",
    "Nonclassical": "Nonclassical Monocyte", "EREG+": "EREG+ Dendritic",
    "IGSF21+": "IGSF21+ Dendritic", "TREM2+": "TREM2+ Dendritic",
    "Mast": "Basophil/Mast 2", "B": "B",
}


def fit(path):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SOURCE_SHA256:
            raise ValueError("Unexpected leukocyte reference. Check the dataset version.")
    with h5py.File(path) as handle:
        obs = read_elem(handle["obs"])
        symbols = _symbols(read_elem(handle["raw/var"]))
        counts = read_elem(handle["raw/X"]).tocsr()
    genes = sorted((set(myeloid.GENES) | set(dc2_audit.GENES)) - {"MRC1"})
    cols = symbols.get_indexer(genes)
    depth = np.asarray(counts.sum(axis=1, dtype=float)).ravel()
    if ((cols < 0).any() or (depth <= 0).any() or not np.isfinite(depth).all()
            or obs.donor_id.isna().any() or not obs.index.is_unique):
        raise ValueError("Invalid reference panel or donor metadata.")
    x = np.log1p(counts[:, cols].toarray().astype(float) * (10000 / depth)[:, None])
    profiles, sizes = {}, {}
    for label, population in POPULATIONS.items():
        selected = obs.Population.eq(population)
        ranks = []
        for donor in sorted(obs.donor_id.unique()):
            mask = (selected & obs.donor_id.eq(donor)).to_numpy()
            if mask.sum() >= 5:
                ranks.append(rankdata(x[mask].mean(axis=0).round(8)))
        if len(ranks) < 3:
            raise ValueError(f"Insufficient donors for {label}")
        profiles[label] = rankdata(np.median(ranks, axis=0)).tolist()
        sizes[label] = len(ranks)
    return {"version": "atlas-v1", "genes": genes, "profiles": profiles, "donor_counts": sizes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(fit(args.source), sort_keys=True) + "\n", encoding="utf-8")
