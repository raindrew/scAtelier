import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.progress import AnalysisCancelled, ProgressTracker
from scatelier.engine.shared import refilter_guard as guard


def calls(n=500):
    return pd.DataFrame("T Cells", index=pd.Index(map(str, range(n))),
                        columns=[str(k) for k, _ in guard.PROBES])


def test_compare_pairs_ids_preserves_unknown_and_switch_limits():
    before = calls()
    before.iloc[0, 0] = "Unknown"
    assert not guard.compare(before, before.iloc[::-1])["blocked_by"]
    moved = before.copy()
    moved.iloc[0, :2] = ["T Cells", "Unknown"]
    assert guard.compare(before, moved)["blocked_by"] == ["probe_unknown"]
    moved = before.copy()
    moved.iloc[1:7] = "NK Cells"
    assert guard.compare(before, moved)["blocked_by"] == ["label_switches"]
    moved = before.copy()
    moved.iloc[1, 0] = "NK Cells"
    assert "total_conflicts" in guard.compare(before, moved)["blocked_by"]
    moved = before.copy()
    moved.loc["new"] = "Unknown"
    assert "total_ever_unknown" in guard.compare(before, moved)["blocked_by"]
    assert "no_evidence" in guard.compare(before, before.mask(before.ne("Unknown"), "Unknown"))["blocked_by"]


def test_removed_conflict_cannot_hide_new_conflict_in_shared_cells():
    before = calls(501)
    before.iloc[0, 0] = "NK Cells"
    before.iloc[1, 0] = "Unknown"
    proposed = before.iloc[1:].copy()
    proposed.iloc[0, 0] = "NK Cells"
    report = guard.compare(before, proposed)
    assert report["total_before"]["conflicts"] == report["total_proposed"]["conflicts"] == 1
    assert report["blocked_by"] == ["conflicts"]


def test_bad_previews_cannot_approve():
    before = calls()
    for bad in (before.iloc[1:], before.iloc[:, 1:], pd.concat([before, before]),
                before.replace("T Cells", ""), before.mask(before.eq("T Cells"))):
        with pytest.raises(ValueError):
            guard.compare(before, bad)


def dataset():
    data = ad.AnnData(sparse.csr_matrix((1003, 220)))
    data.obs["capture"] = pd.Categorical(["a"]*502 + ["b"]*501, categories=["a", "b", "unused"])
    data.uns["scatelier_qc"] = dict(batch_key="capture")
    mask = np.ones(data.n_obs, dtype=bool)
    mask[0] = False
    return data, mask, np.roll(mask, 1)


def test_one_library_must_not_mask_another(monkeypatch):
    data, keep, proposed = dataset()

    def preview(a, counts, mask, progress):
        result = calls(a.n_obs).loc[mask]
        result.loc["502" if mask[0] else "2", "9"] = "Unknown"
        return result

    monkeypatch.setattr(guard, "preview", preview)
    report, cells = guard.assess(data, keep, proposed)
    assert not report["pooled"]["blocked_by"]
    assert report["status"] == "blocked"
    assert report["captures"][1]["first_row"] == 502
    assert "variable" in report["captures"][1]["blocked_by"]
    assert cells.loc["502", "proposed_variable"] and not cells.loc["502", "proposed_conflict"]
    proposed[-2:] = False
    report, cells = guard.assess(data, keep, proposed)
    assert report["status"] == "unavailable" and cells is None


def test_cancelled_preview_cannot_commit(monkeypatch):
    data, keep, proposed = dataset()

    def cancel(a, counts, mask, progress):
        progress.check_cancelled()

    monkeypatch.setattr(guard, "preview", cancel)
    with pytest.raises(AnalysisCancelled):
        guard.assess(data, keep, proposed, ProgressTracker("s04_filter", cancelled=lambda: True))


def test_real_preview_does_not_use_annotations_or_mutate_input():
    rng = np.random.default_rng(7)
    x = rng.poisson(.6, (510, 250))
    x[:255, :30] += 4
    x[255:, 30:60] += 4
    data = ad.AnnData(sparse.csr_matrix(x), var=pd.DataFrame(
        index=["CD3D", "CD3E", "TRAC", "CD3G", "TRBC1"] + [f"g{i}" for i in range(245)]))
    data.obs["cell_type"] = data.obs["leiden"] = "private"
    data.uns["scatelier_qc"] = dict(min_cells_per_gene=1)
    mask = np.arange(len(x)) >= 10
    frame = guard.preview(data, data.X, mask)
    assert frame.index.equals(data.obs_names[mask]) and frame.shape[1] == len(guard.PROBES)
    assert not frame.eq("private").any().any()
    assert not data.obsp and not data.obsm and data.obs.leiden.eq("private").all()
    assert np.array_equal(data.X.toarray(), x)
