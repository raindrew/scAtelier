"""Post-call diagnostics only. Reference labels never enter cell predictions."""

import numpy as np
import pandas as pd

from .annotation_reliability import ENDPOINTS
from .label_agreement import score_labels
from .samples import REFERENCE_COLUMNS, missing_labels

VERSION = "sample-review-v1"
MIN_CELLS = 20
MIN_DONORS = 4
SCORES = ("pooled_support", "label_support", "celltypist_confidence")
DONORS = {"donor", "donor_id", "patient", "patient_id", "individual", "subject", "subject_id"}


def _groups(obs, aliases, *, partial=False):
    columns = [c for c in obs if str(c).casefold() in aliases]
    if not columns:
        return None
    values = obs[columns[0]].astype("string").str.strip()
    if any(not values.equals(obs[c].astype("string").str.strip()) for c in columns[1:]):
        return None
    missing = missing_labels(values)
    if missing.all() or (missing.any() and not partial):
        return None
    return values.mask(missing)


def _leave_out(values):
    """Exclude even rounding effects from the held donor when breaking ties."""
    prefix = np.zeros_like(values)
    suffix = np.zeros_like(values)
    prefix[1:] = values[:-1].cumsum(axis=0)
    suffix[:-1] = values[:0:-1].cumsum(axis=0)[::-1]
    return (prefix + suffix) / (len(values) - 1)


def held_out(frame):
    """Cross-fit a conservative score rule, evaluated only on labeled endpoints."""
    group = frame.groupby("donor", sort=True, observed=True)
    counts = group.size()
    keep = counts[counts >= MIN_CELLS].index
    if len(keep) < MIN_DONORS:
        return None
    x = frame[frame.donor.isin(keep)]
    ids = keep.get_indexer(x.donor)
    y = x.match.to_numpy(float)
    scores = x[list(SCORES)].to_numpy(float)
    if not np.isfinite(scores).all() or (scores < 0).any() or (scores > 1).any():
        raise ValueError("Invalid matched scores.")
    n = len(keep)
    sizes = np.bincount(ids)

    def mean(values):
        return np.bincount(ids, weights=values, minlength=n) / sizes

    # Pre-aggregate the loss, votes and signed bias, never pool individual cells.
    residual = y[:, None] - scores
    losses = np.column_stack([mean(r ** 2) for r in residual.T])
    bias = np.column_stack([mean(r) for r in residual.T])
    train = _leave_out(losses)
    wins = _leave_out((losses < losses[:, :1]).astype(float))
    active = (train[:, :1] - train >= .005) & (wins >= 2 / 3)
    active[:, 0] = True
    choice = np.where(active, train, np.inf).argmin(axis=1)
    consistent = np.maximum(_leave_out((bias > .05).astype(float)),
                            _leave_out((bias < -.05).astype(float)))
    offset = np.where(consistent >= 2 / 3, np.clip(_leave_out(bias) / 2, -.15, .15), 0.)
    # A fold cannot justify adjustment if its training references cover one endpoint only.
    ready = np.ones(n, dtype=bool)
    for label in ENDPOINTS:
        hits = np.bincount(ids[x.reference.eq(label).to_numpy(bool)], minlength=n)
        ready &= hits.sum() - hits >= MIN_CELLS
    if not ready.any():
        return None
    choice[~ready] = 0
    delta = np.where(ready, offset[np.arange(n), choice], 0.)
    proposed = np.clip(scores[np.arange(len(ids)), choice[ids]] + delta[ids], 0., 1.)
    baseline = losses[:, 0]
    loss = mean((proposed - y) ** 2)
    summary = dict(donors=n, cells=len(x), trained=int(ready.sum()),
                   switched=int((choice != 0).sum()), adjusted=int(np.count_nonzero(delta)),
                   improved=int((loss < baseline - 1e-10).sum()),
                   worse=int((loss > baseline + 1e-10).sum()),
                   original=float(baseline.mean()), candidate=float(loss.mean()))
    return summary, pd.Series(proposed, index=x.index)


def _display_names(keys):
    # Local table only. Never interpolate arbitrary group names in assistant text.
    return ["'" + v if v.startswith(("=", "+", "-", "@")) else v for v in keys]


def audit(obs, *, compare):
    """One row per explicit sample; missing sample metadata never implies distinct donors."""
    sample = _groups(obs, {"sample", "sample_id"}, partial=True)
    donors = _groups(obs, DONORS)
    stats = dict(version=VERSION, samples=0, mixed=0, compared=0, gaps=0, outside=0, monocytes=0, macrophages=0,
                 ungrouped=len(obs) if sample is None else int(sample.isna().sum()))
    table = pd.DataFrame(index=obs.index)
    table["structural"] = obs.structural_signal.astype(int)
    table["assessed"] = obs.label_support.notna().astype(int)
    table["withheld"] = obs.label_check.eq("scope").astype(int)
    if compare:
        key, = (k for k in REFERENCE_COLUMNS if k in obs)
        reference = obs[key].astype("string").str.strip()
        labels = score_labels(reference, obs.cell_type)
        use = labels.eligible & obs.pooled_support.notna()
        eligible = use & reference.isin(ENDPOINTS)
        for label in ENDPOINTS:
            key = label.lower()
            table[key] = (eligible & reference.eq(label)).astype(int)
            stats[key] = int(table[key].sum())
        # Keep out-of-vocabulary references in the exact comparison, never
        # treat them as evidence for choosing a within-family calibrator.
        table["outside"] = (use & ~eligible).astype(int)
        stats["outside"] = int(table.outside.sum())
        table["comparable"] = use.astype(int)
        table["support"] = obs.pooled_support.where(use, 0.)
        table["agreement"] = (labels.matched & use).astype(int)
        if donors is not None:
            data = obs.loc[eligible, list(SCORES)].copy()
            data["reference"] = reference[eligible]
            data["match"] = labels.matched[eligible]
            data["donor"] = donors[eligible]
            result = held_out(data)
            if result is not None:
                stats["holdout"], proposed = result
                table["tested"] = table.index.isin(proposed.index).astype(int)
                y = labels.matched.loc[proposed.index].astype(float)
                table["original_error"] = ((data.loc[y.index, "pooled_support"] - y) ** 2).reindex(
                    table.index, fill_value=0.)
                table["candidate_error"] = ((proposed - y) ** 2).reindex(table.index, fill_value=0.)
    if sample is None:
        return stats, None
    records = table.groupby(sample, observed=True, sort=True).sum()
    records["cells"] = sample.value_counts().reindex(records.index)
    mixed = (records.structural >= MIN_CELLS) & (records.structural >= .10 * records.cells)
    stats.update(samples=len(records), mixed=int(mixed.sum()))
    records["structural_pct"] = (100 * records.structural / records.cells).round(2)
    if compare:
        size = records.comparable
        usable = size >= MIN_CELLS
        gap = (records.support - records.agreement).abs() >= .10 * size
        stats.update(compared=int(usable.sum()), gaps=int((usable & gap).sum()))
        for k in ("support", "agreement"):
            records[k] = (100 * records[k] / size.where(size > 0)).round(2)
        records["gap"] = usable & gap
        if "tested" in records:
            for k in ("original_error", "candidate_error"):
                records[k] = (records[k] / records.tested.where(records.tested > 0)).round(5)
    records["mixed"] = mixed
    records.index = pd.Index(_display_names(records.index), name="sample")
    return stats, records
