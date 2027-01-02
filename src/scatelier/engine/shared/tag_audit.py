"""Compare RNA calls and actual filtering with optional, held-out sample tags."""

import pandas as pd


def tag_audit(data, qc_keep, retained, label):
    obs = data.obs
    if "HTO_classification.global" not in obs:
        return pd.DataFrame(), {}
    tags = obs["HTO_classification.global"].astype("string").str.strip().str.lower()
    tags = tags.where(tags.isin(["doublet", "singlet", "negative"]), "unassigned")
    batch = data.uns.get("scatelier_doublets", {}).get("batch_key")
    if not batch or batch not in obs:
        batch = data.uns.get("scatelier_qc", {}).get("batch_key", "sample")
    library = (obs[batch].astype("string").fillna("") if batch in obs
               else pd.Series("all_cells", index=obs.index))
    calls = obs[label] if label else pd.Series(pd.NA, index=obs.index)
    tested = calls.isin([True, False])
    if "doublet_status" in obs:
        tested &= obs.doublet_status.eq("tested").fillna(False)
    positive = tested & calls.eq(True).fillna(False)
    priority = obs.get("doublet_priority", pd.Series(False, index=obs.index)).eq(True).fillna(False)
    # Boundary retests can re-admit a previously untested QC exclusion.
    # Attribute a removal to one stage only; keep detection denominators separate.
    counts = pd.DataFrame(dict(
        cells=1, tested=tested, untested=~tested, predicted=positive,
        not_called=tested & ~positive, retained=retained, retained_predicted=retained & positive,
        retained_not_called=retained & tested & ~positive, retained_untested=retained & ~tested,
        retained_priority=retained & tested & ~positive & priority,
        excluded_qc=~qc_keep & ~retained, excluded_doublets=qc_keep & ~retained,
    ), index=obs.index).astype("int64")
    table = counts.groupby([library, tags], observed=True).sum()
    table.index.names = ["sample", "tag"]
    totals = table.groupby(level="tag").sum().to_dict("index")
    return table.reset_index(), totals
