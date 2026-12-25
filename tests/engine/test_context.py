"""Tests for AnalysisContext."""

import os
from scatelier.engine.context import AnalysisContext
from scatelier.engine.base import StepResult


def test_context_creation():
    ctx = AnalysisContext(
        project_dir="/tmp/test_proj",
        project_name="Test",
        output_dir="/tmp/test_proj/outputs",
    )
    assert ctx.project_name == "Test"
    assert ctx.completed_steps == set()


def test_mark_complete():
    ctx = AnalysisContext()
    ctx.mark_complete("s02_qc", {"success": True, "messages": ["done"]})
    assert ctx.is_complete("s02_qc")


def test_is_ready():
    ctx = AnalysisContext()
    ctx.mark_complete("s01_load", {})
    ctx.mark_complete("s02_qc", {})

    # s03 depends on s01, s02
    assert ctx.is_ready(["s01_load", "s02_qc"])
    assert not ctx.is_ready(["s01_load", "s99_missing"])


def test_checkpoint_cycle(tmp_path):
    """Test save/load checkpoint."""
    import anndata
    import numpy as np

    ctx = AnalysisContext(project_dir=str(tmp_path), output_dir=str(tmp_path / "outputs"))

    # Create a simple AnnData
    adata = anndata.AnnData(
        X=np.ones((10, 5), dtype=np.float32),
        obs={"cluster": [str(i % 3) for i in range(10)]},
    )
    ctx.adata = adata
    ctx.save_checkpoint("after_qc")

    assert os.path.exists(ctx.checkpoint_path("after_qc"))
    assert "after_qc" in ctx.checkpoint_paths
    assert ctx.checkpoint_paths["after_qc"].startswith("checkpoints/after_qc__")


def test_project_folder_can_move_and_restore_latest_checkpoint(tmp_path):
    import shutil
    import anndata
    import numpy as np

    original = tmp_path / "original"
    original.mkdir()
    ctx = AnalysisContext(
        project_dir=str(original),
        project_name="Portable",
        output_dir=str(original / "outputs"),
        adata=anndata.AnnData(X=np.ones((4, 3), dtype=np.float32)),
    )
    ctx.save_checkpoint("s05_normalize")
    ctx.mark_complete("s05_normalize", {"status": "success"})
    ctx.save_project_file()

    moved = tmp_path / "moved"
    shutil.move(str(original), str(moved))
    loaded = AnalysisContext.load_project_file(str(moved))

    assert loaded.project_dir == str(moved.resolve())
    assert loaded.output_dir == str(moved.resolve() / "outputs")
    assert loaded.adata is not None
    assert loaded.adata.shape == (4, 3)
    assert loaded.checkpoint_paths["s05_normalize"].startswith("checkpoints/s05_normalize__")


def test_serialization():
    ctx = AnalysisContext(
        project_dir="/tmp/proj",
        project_name="Test Serialize",
        samples=[{"name": "s1", "path": "/data/s1"}],
    )
    ctx.mark_complete("s01_load", {"status": "success"})
    ctx.checkpoint_paths["after_qc"] = "/tmp/proj/checkpoints/after_qc.h5ad"

    data = ctx.to_dict()
    assert data["project_name"] == "Test Serialize"
    assert "s01_load" in data["completed_steps"]

    # Round-trip
    ctx2 = AnalysisContext.from_dict(data)
    assert ctx2.project_name == "Test Serialize"
    assert ctx2.is_complete("s01_load")
    assert ctx2.checkpoint_paths == ctx.checkpoint_paths


def test_save_load_project_file(tmp_path):
    ctx = AnalysisContext(
        project_dir=str(tmp_path),
        project_name="Test Save",
        output_dir=str(tmp_path / "outputs"),
    )
    ctx.mark_complete("s01_load", {"ok": True})
    ctx.save_project_file()

    # Load back
    ctx2 = AnalysisContext.load_project_file(str(tmp_path))
    assert ctx2.project_name == "Test Save"
    assert ctx2.is_complete("s01_load")


def test_record_step_result_warning_status():
    ctx = AnalysisContext()
    result = StepResult.ok(
        artifacts={"figures": ["qc.png"], "cells_before": 100},
        messages=["QC complete"],
        warnings=["Used fallback threshold"],
    )

    summary = ctx.record_step_result("s02_qc", result, params={"min_genes": 200})

    assert ctx.is_complete("s02_qc")
    assert summary["status"] == "warning"
    assert summary["success"] is True
    assert summary["metrics"]["cells_before"] == 100
    assert summary["artifact_keys"] == ["figures", "cells_before"]


def test_record_step_failure_is_not_complete():
    ctx = AnalysisContext()
    ctx.mark_complete("s03_doublet", {})

    summary = ctx.record_step_failure("s03_doublet", "scrublet is not installed")

    assert not ctx.is_complete("s03_doublet")
    assert summary["status"] == "failed"
    assert summary["errors"] == ["scrublet is not installed"]


def test_rerunning_upstream_step_invalidates_all_dependents():
    ctx = AnalysisContext()
    for module_id in (
        "s01_load",
        "s02_qc",
        "s03_doublets",
        "s04_filter",
        "s05_normalize",
        "s07_batch",
        "s08_clustering",
        "s09_markers",
        "s10_annotation",
        "s17_cellchat",
    ):
        ctx.mark_complete(module_id, {"status": "success"})

    invalidated = ctx.invalidate_downstream("s05_normalize")

    assert "s07_batch" in invalidated
    assert "s17_cellchat" in invalidated
    assert not ctx.is_complete("s08_clustering")
    assert ctx.is_complete("s05_normalize")
    assert ctx.is_complete("s04_filter")
