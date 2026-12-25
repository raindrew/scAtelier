"""No dead copied renderers or mislabeled annotation fallbacks."""

import importlib.util
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import pytest

from scatelier.engine.modules.s10_annotation import S10Annotation, build_composition_plot
from scatelier.engine.shared import utils


def test_project_license_names_only_scatelier_and_preserves_mit_terms():
    license_text = (Path(__file__).resolve().parents[2] / "LICENSE").read_text(encoding="utf-8")
    copyright_lines = [line for line in license_text.splitlines() if line.startswith("Copyright")]
    assert copyright_lines == ["Copyright (c) 2026 scAtelier"]
    assert license_text.startswith("MIT License\n")
    assert "Permission is hereby granted, free of charge" in license_text
    assert 'THE SOFTWARE IS PROVIDED "AS IS"' in license_text


def test_unused_rendering_and_input_heuristics_are_removed():
    assert importlib.util.find_spec("scatelier.engine.shared.viz") is None
    for name in ("assess_counts_like", "normalize_embedding", "apply_embedding_normalization"):
        assert not hasattr(utils, name)


@pytest.mark.parametrize("method", ["cellassign", "singleR", "unknown"])
def test_unsupported_annotation_cannot_masquerade_as_a_different_algorithm(mini_adata, tmp_path, method):
    before = mini_adata.obs.copy()
    result = S10Annotation().run(mini_adata, {"method": method}, str(tmp_path))
    assert not result.success and "Unsupported" in result.errors[0]
    pd.testing.assert_frame_equal(mini_adata.obs, before)
    assert not list(tmp_path.iterdir())


def test_composition_uses_explicit_counts_and_zero_combinations(mini_adata):
    mini_adata.obs["condition"] = ["B"] * 60 + ["A"] * 40
    mini_adata.obs["reviewed"] = ["T"] * 30 + ["B"] * 30 + ["T"] * 40
    figure, rows = build_composition_plot(mini_adata, "reviewed", "condition", ["B", "A", "B"])
    assert rows["group"].drop_duplicates().tolist() == ["B", "A"]
    assert rows["count"].sum() == 100
    assert rows.loc[(rows.group == "A") & (rows.label == "B"), "count"].iloc[0] == 0
    assert rows.groupby("group").proportion.sum().eq(1).all()
    plt.close(figure)
