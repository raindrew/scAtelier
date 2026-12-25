"""Tests for module preflight checks."""

from scatelier.engine.context import AnalysisContext
from scatelier.engine.modules.s04_filter import S04FilterCells
from scatelier.engine.preflight import check_module_ready, validate_module_params


def test_preflight_requires_loaded_data():
    result = check_module_ready(S04FilterCells(), AnalysisContext())

    assert not result.ready
    assert result.errors == ["No data loaded. Set up your project first."]


def test_preflight_blocks_missing_upstream_steps(mini_adata):
    ctx = AnalysisContext(adata=mini_adata)

    result = check_module_ready(S04FilterCells(), ctx, {"filter_doublets": False})

    assert not result.ready
    assert result.errors == ["Run required steps first: Quality Control"]


def test_preflight_passes_when_dependencies_complete(mini_adata):
    ctx = AnalysisContext(adata=mini_adata)
    ctx.mark_complete("s02_qc", {})

    result = check_module_ready(S04FilterCells(), ctx, {"filter_doublets": False})

    assert result.ready
    assert result.errors == []


def test_validate_module_params_reports_range_errors():
    from scatelier.engine.modules.s03_doublets import S03DoubletDetection

    errors = validate_module_params(
        S03DoubletDetection(),
        {"expected_doublet_rate": 0.5},
    )

    assert errors == ["Expected Doublet Rate must be ≤ 0.3"]


def test_preflight_exposes_missing_dependencies_for_gui_navigation(mini_adata):
    from scatelier.engine.context import AnalysisContext
    from scatelier.engine.modules.s05_normalize import S05NormalizeHVG

    ctx = AnalysisContext()
    ctx.adata = mini_adata
    result = check_module_ready(S05NormalizeHVG(), ctx)

    assert not result.ready
    assert result.missing_dependencies == ["s04_filter"]
