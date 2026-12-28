"""Rebuild tissue coefficients from local, preselected reference cohorts.

See docs/MYELOID.md. Reads only local matrices and independent reference
labels. Does not fetch data, read previous predictions or update the app.
"""

import argparse
from io import StringIO
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import issparse
from sklearn.linear_model import LogisticRegression

from scatelier.engine.shared import myeloid
from scatelier.engine.shared.reference_labels import _symbols


# Exact labels only. "Mph" is also a substring of "Lymphoid DC".
ATLAS_LABELS = {
    "DC2": ("DC2", "cDC2"),
    "Monocytes": ("Classical monocytes", "Non-classical monocytes", "Monocytes"),
    "Macrophages": (
        "Macrophages", "LYVE1+ Macrophage", "MMP9+ Inflammatory macrophage",
        "Alveolar macrophages", "Interstitial Mph perivascular", "Alveolar Mph proliferating",
        "Alveolar Mph CCL3+", "Alveolar Mph MT-positive", "Monocyte-derived Mph",
    ),
}


def atlas_targets(fine):
    if fine.isna().any() or fine.str.strip().eq("").any():
        raise ValueError("Missing atlas label.")
    lookup = {label: group for group, labels in ATLAS_LABELS.items() for label in labels}
    return fine.map(lookup).fillna("Other")


def protein_targets(counts):
    """Study-specific proxy gates for Hao 3' libraries, not generic flow gates."""
    if not np.isfinite(counts).all().all() or (counts < 0).any().any() or counts.shape[1] != 228:
        raise ValueError("Expected all 228 antibody counts.")
    totals = counts.sum(axis=1)
    if (totals <= 0).any():
        raise ValueError("Empty antibody panel.")
    d = counts.div(totals, axis=0) * 1e4
    lineage = (d.CD19 < 65) & (d["CD3-1"] < 80)
    dc = (lineage & (d.CD1c >= 30) & (d.CD64 < 60) & (d.CD11c >= 38)
          & (d["HLA-DR"] >= 45) & (d.CD14 < 50) & (d.CD303 < 18))
    mono = lineage & (d.CD64 >= 65) & (d.CD14 >= 50) & (d.CD1c < 25) & (d.CD11c > 35)
    other = ((d.CD19 >= 200) | (d["CD3-1"] >= 125)) & (d.CD64 < 40) & (d.CD11c < 50)
    return pd.Series(np.select([dc, mono, other], ["DC2", "Monocytes", "Other"],
                               default="unlabeled"), index=d.index)


def design(folder, case, tissue):
    data = ad.read_h5ad(folder / case["matrix"])
    ref = pd.read_csv(folder / case["reference"], dtype={"cell_id": str}, keep_default_na=False)
    ref = ref.set_index("cell_id", verify_integrity=True)
    if not data.obs_names.is_unique or len(data.obs_names.symmetric_difference(ref.index)):
        raise ValueError("Unmatched training cells.")
    ref = ref.loc[data.obs_names]
    y = protein_targets(ref) if tissue == "blood" else atlas_targets(ref["fine"])
    indices = _symbols(data.var).get_indexer(myeloid.GENES)
    if (indices < 0).any():
        raise ValueError("Training requires the complete marker panel.")
    x = data.layers["lognorm"] if tissue == "gut" else data.X
    block = x[:, indices]
    matrix = (block.toarray() if issparse(block) else block).astype(float)
    if tissue != "gut":
        total = np.asarray(x.sum(axis=1, dtype=np.float64)).ravel()
        matrix = np.log1p(matrix * (1e4 / np.maximum(total, 1))[:, None])
    # The v1 fit read a pandas CSV cache. Reproduce its float parsing in
    # memory; fitting directly on unrounded doubles shifts the last digits.
    markers = pd.DataFrame(matrix, columns=myeloid.GENES)
    markers = pd.read_csv(StringIO(markers.to_csv(index=False)))
    markers.index = data.obs_names
    features = myeloid.features(markers)
    return features.join(y.rename("target")).loc[y.ne("unlabeled")]


def fit(data, tissue):
    labels = data["target"]
    expected = {"DC2", "Monocytes", "Other"}
    if tissue != "blood":
        expected.add("Macrophages")
    if set(labels) != expected:
        raise ValueError("Incomplete reference classes.")
    x = data.drop(columns="target")
    scale = x.std(ddof=0).replace(0, 1).to_numpy()
    model = LogisticRegression(C=.12, class_weight="balanced", max_iter=3000, tol=1e-7)
    model.fit(x / scale, labels)
    if model.n_iter_.max() >= model.max_iter:
        raise ValueError("Fit did not converge.")
    weights = np.column_stack([model.intercept_, model.coef_ / scale])
    return {"classes": model.classes_.tolist(), "weights": weights.round(5).tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = json.loads(args.manifest.read_text(encoding="utf-8"))
    result = {}
    for tissue in myeloid.TISSUES[1:]:
        frames = [design(args.manifest.parent, case, tissue) for case in cases[tissue]]
        result[tissue] = fit(pd.concat(frames, verify_integrity=True), tissue)
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(result, f, allow_nan=False)
