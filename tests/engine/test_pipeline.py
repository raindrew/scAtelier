"""Tests for the Pipeline DAG execution engine."""

import pytest
from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.context import AnalysisContext
from scatelier.engine.pipeline import Pipeline
from scatelier.engine.registry import register, clear_registry
from scatelier.engine.params import ParamDefinition
from scatelier.engine.errors import DependencyError


# ---- Helper: create simple modules for testing ----
def _make_module(mid, name, deps=None, category="test", should_fail=False):
    """Create a minimal module for testing."""
    class M(BaseModule):
        def parameters(self):
            return {"test_param": ParamDefinition(key="test_param", label="Test", type="str", default="hello")}

        def run(self, adata, params=None, output_dir="", progress=None):
            if should_fail:
                return StepResult.fail(["Intentional failure"])
            return StepResult.ok(
                adata=adata,
                messages=[f"{self.module_id} done"],
            )

    M.module_id = mid
    M.name = name
    M.category = category
    M.dependencies = deps or []
    return M


def test_simple_linear_pipeline():
    clear_registry()

    s01 = register(_make_module("s01", "Step 1"))
    s02 = register(_make_module("s02", "Step 2", deps=["s01"]))
    s03 = register(_make_module("s03", "Step 3", deps=["s02"]))

    ctx = AnalysisContext()
    pipeline = Pipeline(modules=[s01, s02, s03], context=ctx)

    order = pipeline._topological_sort()
    assert order == ["s01", "s02", "s03"]


def test_dag_branching():
    clear_registry()

    s01 = register(_make_module("s01", "Load"))
    s02a = register(_make_module("s02a", "Branch A", deps=["s01"]))
    s02b = register(_make_module("s02b", "Branch B", deps=["s01"]))
    s03 = register(_make_module("s03", "Merge", deps=["s02a", "s02b"]))

    ctx = AnalysisContext()
    pipeline = Pipeline(modules=[s01, s02a, s02b, s03], context=ctx)

    order = pipeline._topological_sort()
    assert order[0] == "s01"
    assert order[-1] == "s03"
    assert set(order[1:3]) == {"s02a", "s02b"}


def test_cycle_detection():
    clear_registry()

    s01 = register(_make_module("a", "A", deps=["b"]))
    s02 = register(_make_module("b", "B", deps=["a"]))

    with pytest.raises(DependencyError, match="Cycle"):
        Pipeline(modules=[s01, s02], context=AnalysisContext())


def test_incremental_execution(mini_adata):
    clear_registry()

    s01 = register(_make_module("s01", "Step 1"))
    s02 = register(_make_module("s02", "Step 2", deps=["s01"]))

    ctx = AnalysisContext()
    # Pre-mark s01 as done
    ctx.mark_complete("s01", {})
    ctx.adata = mini_adata

    pipeline = Pipeline(modules=[s01, s02], context=ctx)
    results = pipeline.execute()

    # s01 should be skipped, s02 should run
    assert "s02" in results
    assert results["s02"].success


def test_failure_propagation(mini_adata):
    clear_registry()

    s01 = register(_make_module("s01", "Step 1", should_fail=True))
    s02 = register(_make_module("s02", "Step 2", deps=["s01"]))

    ctx = AnalysisContext()
    ctx.adata = mini_adata

    pipeline = Pipeline(modules=[s01, s02], context=ctx)

    with pytest.raises(Exception):
        pipeline.execute()

    assert pipeline.is_running is False


def test_pipeline_status():
    clear_registry()

    s01 = register(_make_module("s01", "Load"))
    s02 = register(_make_module("s02", "QC", deps=["s01"]))
    s03 = register(_make_module("s03", "Cluster", deps=["s02"]))

    ctx = AnalysisContext()
    ctx.mark_complete("s01", {})
    # s02 is ready, s03 is blocked

    pipeline = Pipeline(modules=[s01, s02, s03], context=ctx)
    status = pipeline.status()

    assert status["s01"] == "completed"
    assert status["s02"] == "ready"
    assert status["s03"] == "blocked"

    assert pipeline.next_ready() == ["s02"]


@pytest.mark.parametrize("target", ["s04_filter", "later"])
@pytest.mark.parametrize("remove", [True, False])
def test_target_respects_doublet_removal(target, remove, mini_adata):
    modules = [_make_module("s02_qc", "QC"),
               _make_module("s04_filter", "Filter", ["s02_qc"]),
               _make_module("s03_doublets", "Doublets", ["s02_qc"]),
               _make_module("later", "Later", ["s04_filter"])]
    ctx = AnalysisContext(adata=mini_adata)
    pipeline = Pipeline(modules, ctx)
    options = {} if remove else {"s04_filter": {"filter_doublets": False}}
    results = pipeline.execute(target=target, params=options)
    expected = ["s02_qc"] + (["s03_doublets"] if remove else []) + ["s04_filter"]
    assert list(results) == expected + (["later"] if target == "later" else [])
    assert not pipeline.execute(target=target, params=options)
