"""Adversarial partitions, unresolved labels and protected cell evidence."""

from pathlib import Path
import runpy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scatelier.engine.methods import render_methods
from scatelier.engine.modules.s08_clustering import _graph_digests
from scatelier.engine.research_evidence import step_line
from scatelier.engine.shared.annotation_state import cluster_basis
from scatelier.engine.shared.markers import multi_tissue_markers as markers
from scatelier.engine.shared.partition_review import TRIALS, VERSION, partition_review, resolve

T, NK, B, P, U = "T Cells", "NK Cells", "B Cells", "Plasma Cells", "Unknown"


def test_compare_by_cell_includes_mixed_conflicts_and_rejects_partial_sets(tmp_path):
    compare = runpy.run_path(str(Path(__file__).parents[2]/"scripts/check_partition_stability.py"))["compare"]
    paths = [tmp_path/f"seed{i}.csv" for i in range(3)]
    for path, rows in zip(paths, ["a,NK,T\nb,T,T", "b,T,T\na,Unknown,T", "a,T,T\nb,T,T"]):
        path.write_text("cell_id,before,after\n" + rows)
    r = compare(paths)
    assert r["before"] == dict(variable_cells=1, conflicting_cells=1, ever_unknown=1, unknown_calls=1)
    assert not any(r["after"].values())
    with pytest.raises(ValueError):
        compare(paths, neighborhood=True)
    for i, path in enumerate(paths):
        path.write_text("cell_id,before,before_local,after\na,T," + ("NK" if i else "T") + ",NK\nb,T,T,T\n")
    result = compare(paths, neighborhood=True)
    assert result["before_local"]["variable_cells"] == 1 and not any(result["after"].values())
    with pytest.raises(ValueError):
        compare(paths, graph=True)
    for path in paths:
        path.write_text("cell_id,before,before_graph,after\na,T,Unknown,NK\nb,T,T,T\n")
    result = compare(paths, graph=True)
    assert result["before_graph"]["unknown_calls"] == 3 and result["after"]["ever_unknown"] == 0
    with pytest.raises(ValueError):
        compare(paths, graph=True, neighborhood=True)
    for i, path in enumerate(paths):
        path.write_text("cell_id,before_cell,after\na,T," + ("NK" if i else "T") + "\nb,T,Unknown\n")
    cell = compare(paths, cell=True)
    assert cell["newly_variable"] == cell["newly_conflicting"] == 1
    assert cell["assigned_to_unknown"] == 3
    with pytest.raises(ValueError):
        compare(paths, graph=True, cell=True)
    for rows in ["a,T,T", "a,T,T\na,NK,T", "b,T,T\na,,T"]:
        paths[-1].write_text("cell_id,before,after\n" + rows)
        with pytest.raises(ValueError):
            compare(paths)


def test_second_filter_reports_entire_sets_and_shared_denominators(tmp_path):
    compare = runpy.run_path(str(Path(__file__).parents[2]/"scripts/check_partition_stability.py"))["compare"]
    paths = [tmp_path/f"seed{i}.csv" for i in range(4)]
    for path, rows in zip(paths, ["a,T,T\nb,T,T", "b,T,NK\na,T,T", "c,T,T\na,T,T", "a,T,Unknown\nc,T,T"]):
        path.write_text("cell_id,before,after\n" + rows)
    report = compare(paths[:2], filtered=paths[2:])
    assert report["added"] == report["removed"] == report["shared_original"]["cells"] == 1
    assert report["original"]["after"]["conflicting_cells"] == 1
    assert report["shared_original"]["after"]["conflicting_cells"] == 0
    assert report["shared_filtered"]["after"]["ever_unknown"] == 1
    with pytest.raises(ValueError):
        compare(paths[:2], filtered=paths[:2])
    with pytest.raises(ValueError):
        compare(paths[:2], filtered=paths[2:3])


def case(genes, votes, pair=(T, NK), label=U, decision="cluster_only", missing=()):
    panel = list(dict.fromkeys(g for group in markers.values() for g in group if g not in missing))
    x = np.array([[float(g in genes.split()) for g in panel]])
    a = ad.AnnData(sparse.csr_matrix(x), var=pd.DataFrame(index=panel))
    audit = pd.DataFrame(dict(cluster="0", final=label, decision=decision), index=a.obs_names)
    details = pd.DataFrame([dict(cluster=0, best_label=pair[0], second_label=pair[1],
                                 best_score=1., second_score=.94, margin=.06)])
    return a, markers, audit, details, pd.DataFrame([votes], index=a.obs_names)


@pytest.mark.parametrize(("genes", "votes", "expected"), [
    ("CD3D TRAC", [T]*4 + [U], T),
    ("CD3D TRAC", [T]*4 + [NK], U),
    ("CD3D TRAC", [T]*3 + [U]*2, U),
    ("CD3D TRAC TRBC1", [T]*3 + [U]*2, T),
    ("CD3D TRAC KLRD1 KLRF1", [T]*5, U),
    ("NKG7 GNLY", [NK]*5, U),
    ("KLRF1 NCR1 CD3E", [NK]*5, U),
    ("KLRF1 NCR1", [NK]*5, NK),
])
def test_repeated_support_requires_local_evidence(genes, votes, expected):
    inputs = case(genes, votes)
    assert resolve(*inputs).after.iloc[0] == expected
    assert inputs[2].final.iloc[0] == U


def test_no_cross_family_or_limited_panel_overrides():
    for kw in (dict(pair=("Epithelial Cells", T)), dict(missing=markers[NK]),
               dict(label=NK, decision="supported"), dict(label=NK, decision="conflict"),
               dict(label="Dendritic Cells")):
        test = case("CD3D TRAC", [T]*5, **kw)
        row = resolve(*test).iloc[0]
        assert row.before == row.after
    assert resolve(*case("CD3D TRAC", [T]*4+[NK], label=NK)).after.iloc[0] == T


def test_anchor_veto_and_cluster_tie_are_distinct():
    def trial(extra):
        return resolve(*case("FCN1 CD14 " + extra, ["Monocytes"]*5,
                             ("Macrophages", "Monocytes"), decision="conflict")).after.iloc[0]
    assert trial("") == U
    assert trial("VCAN") == "Monocytes"
    assert trial("VCAN C1QA") == U
    assert trial("C1QA C1QB") == U
    assert trial("VCAN CD1C") == U
    for genes, source, target in (("FCN1 VCAN", "Macrophages", "Monocytes"),
                                  ("C1QA C1QB", "Monocytes", "Macrophages")):
        row = resolve(*case(genes, [target]*5, (source, target), label=source)).iloc[0]
        assert row.after == source and row.decision == "review"


def test_b_plasma_disagreement_is_not_a_new_label():
    for initial in (U, B):
        row = resolve(*case("MS4A1 CD79A CD22 CD3D TRAC", [B, P, B, P, U],
                            (B, P), label=initial)).iloc[0]
        assert row.after == initial and row.decision == "conflict"
        row = resolve(*case("MS4A1 CD79A CD22", [B, P, B, P, U], (B, P), label=initial)).iloc[0]
        assert row.after == initial and row.decision == "review"


def test_reject_misaligned_votes_and_invalid_expression():
    args = case("TRAC CD3D", [T]*5)
    args[-1].index = ["different"]
    with pytest.raises(ValueError):
        resolve(*args)
    args[-1].index = args[0].obs_names
    args[0].X.data[0] = -1
    with pytest.raises(ValueError):
        resolve(*args)


def test_only_intact_partition_can_be_reused(monkeypatch):
    import scanpy as sc

    a, _, audit, details, _ = case("CD3D TRAC", [T]*5)
    data = ad.AnnData(sparse.vstack([a.X]*500, format="csr"), var=a.var.copy())
    data.obs["leiden"] = "0"
    g = sparse.eye(data.n_obs, format="csr")
    data.obsp["connectivities"] = g
    audit = audit.iloc[[0]*500].set_axis(data.obs_names)
    assert partition_review(data, markers, audit, details) is None
    data.uns["leiden"] = {"scatelier_basis": dict(cells=cluster_basis(data, "leiden")["sha256"],
                           graph=_graph_digests(g)["weighted_graph_sha256"], resolution=.5)}
    seen = []

    def fake(work, **kw):
        assert work is not data
        seen.append((kw["random_state"], kw["resolution"]))
        work.obs["leiden"] = np.where(np.arange(work.n_obs) < 250, "1", "2")

    monkeypatch.setattr(sc.tl, "leiden", fake)
    result = partition_review(data, markers, audit, details)
    assert seen == [(seed, .5 * factor) for seed, factor in TRIALS]
    assert result.index.equals(data.obs_names) and data.obs.leiden.eq("0").all()

    def fail(*args):
        raise MemoryError("No room for neighbors")

    monkeypatch.setattr("scatelier.engine.shared.neighborhood_review.evidence", fail)
    recovered = partition_review(data, markers, audit, details)
    assert recovered.attrs["neighborhood_failed"]
    pd.testing.assert_frame_equal(recovered, result)
    data.obsp["connectivities"].data[0] = .5
    assert partition_review(data, markers, audit, details) is None
    data.obsp["connectivities"].data[0] = 1
    data.obs["leiden"] = "1"
    assert partition_review(data, markers, audit, details) is None
    assert len(seen) == 10


def test_evidence_and_methods_count_conflicts_separately():
    info = dict(method="score_cluster", composition={U: 1, T: 2}, unassigned_cells=1,
                partition_version=VERSION, partition_changes=1, partition_conflicts=1, partition_disputed=1)
    step = "s10_annotation"
    snap = {"step_results": {step: {"status": "success", "artifacts": info}}, "completed_steps": [step]}
    assert step_line(step, info)
    assert "13/37/71/101/137" in render_methods(snap, {}, lang="en")
    assert "标记冲突" in render_methods(snap, {}, lang="zh")
    info.update(neighborhood_version="neighborhood-v1", neighborhood_changes=1)
    assert step_line(step, info)
    assert "4/12" in render_methods(snap, {}, lang="en")
    assert "邻域复核" in render_methods(snap, {}, lang="zh")
    with pytest.raises(ValueError):
        step_line(step, {**info, "neighborhood_changes": 2})
    for bad in (dict(partition_changes=3), dict(partition_conflicts=2)):
        with pytest.raises(ValueError):
            step_line(step, {**info, **bad})
