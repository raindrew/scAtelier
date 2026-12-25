"""Delivery-readiness regressions for project dashboard, runtime checks, and AI helpers."""

from scatelier.engine.agent import local_assist, run_agent_skill
from scatelier.engine.context import AnalysisContext
from scatelier.engine.preflight import check_environment, check_llm_readiness, format_environment_report


def test_environment_report_has_required_runtime_and_llm_status():
    report = check_environment(provider="deepseek", api_key="", include_optional=False)

    required = {dep.package_name for dep in report.dependencies if dep.required}
    assert {"scanpy", "anndata", "PySide6"}.issubset(required)
    assert isinstance(report.ready, bool)
    assert "Core runtime" in format_environment_report(report)


def test_llm_readiness_supports_offline_and_api_key_modes(monkeypatch):
    import scatelier.engine.preflight as preflight

    monkeypatch.setattr(preflight, "find_spec", lambda name: object())
    ready, message = check_llm_readiness("ollama", "")
    assert ready
    assert "Ollama" in message

    ready, message = check_llm_readiness("deepseek", "test-key")
    assert ready
    assert "deepseek" in message


def test_local_assistant_reports_capabilities_and_project_status():
    capabilities = local_assist("你能做什么")
    assert capabilities is not None
    assert capabilities.action.skill == "assistant_capabilities"
    assert "offline" in run_agent_skill(capabilities.action).lower()

    status = local_assist("项目状态")
    assert status is not None
    assert status.action.skill == "project_status"
    ctx = type(
        "Ctx",
        (),
        {
            "project_name": "demo",
            "completed_steps": ["s01_load"],
            "failed_steps": [],
            "n_cells": 10,
            "n_genes": 20,
            "cell_types": ["T cell"],
            "available_embeddings": ["X_umap"],
            "obs_columns": ["leiden"],
            "step_results": {"s01_load": "loaded"},
        },
    )()
    rendered = run_agent_skill(status.action, ctx)
    assert "demo" in rendered
    assert "10 cells" in rendered


def test_context_project_summary_fields_roundtrip(tmp_path):
    ctx = AnalysisContext(project_dir=str(tmp_path), project_name="demo", output_dir=str(tmp_path / "outputs"))
    ctx.mark_complete("s01_load", {"messages": ["loaded"]})
    ctx.record_step_failure("s03_doublets", "scrublet missing")
    ctx.save_project_file()

    loaded = AnalysisContext.load_project_file(str(tmp_path))
    assert loaded.project_name == "demo"
    assert loaded.is_complete("s01_load")
    assert loaded.step_status("s03_doublets") == "failed"



def test_beginner_workflow_dependencies_do_not_force_optional_steps():
    from scatelier.engine.modules.s04_filter import S04FilterCells
    from scatelier.engine.modules.s07_batch import S07BatchCorrection
    from scatelier.engine.modules.s15_gene_panel import S15GenePanel

    assert S04FilterCells.dependencies == ["s02_qc"]
    assert S07BatchCorrection.dependencies == ["s05_normalize"]
    assert S15GenePanel.dependencies == ["s08_clustering"]


def test_filter_cells_accepts_plural_doublet_column(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    from scatelier.engine.modules.s04_filter import S04FilterCells

    adata = AnnData(
        X=np.ones((4, 3), dtype=float),
        obs=pd.DataFrame(
            {
                "n_genes_by_counts": [1000, 1000, 1000, 1000],
                "total_counts": [2000, 2000, 2000, 2000],
                "pct_counts_mt": [1.0, 1.0, 1.0, 1.0],
                "predicted_doublets": [False, True, False, False],
            },
            index=[f"cell_{i}" for i in range(4)],
        ),
        var=pd.DataFrame(index=["A", "B", "C"]),
    )

    result = S04FilterCells().run(
        adata,
        params={"min_genes": 100, "min_counts": 100, "max_counts": 5000, "max_pct_mt": 10, "filter_doublets": True},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.adata.n_obs == 3


def test_gene_panel_falls_back_to_leiden_grouping(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    from scatelier.engine.modules.s15_gene_panel import S15GenePanel

    adata = AnnData(
        X=np.array([[1, 0], [2, 0], [0, 3], [0, 4]], dtype=float),
        obs=pd.DataFrame({"leiden": ["0", "0", "1", "1"]}, index=[f"cell_{i}" for i in range(4)]),
        var=pd.DataFrame(index=["CD3D", "MS4A1"]),
    )
    adata.layers["lognorm"] = adata.X.copy()
    adata.obsm["X_umap"] = np.array([[0, 0], [0.1, 0], [1, 1], [1.1, 1]], dtype=float)

    result = S15GenePanel().run(
        adata,
        params={"genes": "CD3D,MS4A1", "celltype_col": "cell_type", "output_type": "umap+violin"},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert (tmp_path / "15-gene-panel" / "violin_panel_1.pdf").exists()


def test_gene_panel_sanitizes_user_supplied_panel_filename(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    from scatelier.engine.modules.s15_gene_panel import S15GenePanel

    adata = AnnData(
        X=np.array([[1], [2], [3], [4]], dtype=float),
        obs=pd.DataFrame({"leiden": ["0", "0", "1", "1"]}),
        var=pd.DataFrame(index=["CD3D"]),
    )
    adata.layers["lognorm"] = adata.X.copy()
    adata.obsm["X_umap"] = np.array([[0, 0], [0.1, 0], [1, 1], [1.1, 1]], dtype=float)

    result = S15GenePanel().run(
        adata,
        params={
            "genes": "CD3D,NOT_A_GENE",
            "celltype_col": "leiden",
            "output_type": "dotplot",
            "gene_sets_json": '{"../../unsafe panel": ["CD3D"]}',
        },
        output_dir=str(tmp_path),
    )

    assert result.success
    assert result.status == "warning"
    assert result.artifacts["figures"] == ["dotplot_unsafe_panel.pdf"]
    assert (tmp_path / "15-gene-panel" / "dotplot_unsafe_panel.pdf").exists()



def test_marker_detection_single_cluster_gives_beginner_warning(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    from scatelier.engine.modules.s09_markers import S09MarkerGenes

    adata = AnnData(
        X=np.ones((8, 4), dtype=float),
        obs=pd.DataFrame({"leiden": ["0"] * 8}, index=[f"cell_{i}" for i in range(8)]),
        var=pd.DataFrame(index=[f"gene_{i}" for i in range(4)]),
    )
    adata.layers["lognorm"] = adata.X.copy()

    result = S09MarkerGenes().run(adata, params={}, output_dir=str(tmp_path))

    assert result.success
    assert result.status == "warning"
    assert result.artifacts["gene_scope"] == "skipped_single_cluster"
    assert result.artifacts["n_markers"] == 0
    assert "Only one cluster" in result.warnings[0]
    assert (tmp_path / "09-markers" / "all_markers.csv").exists()



def test_llm_offline_provider_runs_without_network(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    from scatelier.engine.modules.s20_llm import S20LLMAnalysis

    adata = AnnData(
        X=np.ones((3, 2), dtype=float),
        obs=pd.DataFrame({"cell_type": ["T", "B", "T"]}, index=["c1", "c2", "c3"]),
        var=pd.DataFrame(index=["CD3D", "MS4A1"]),
    )
    result = S20LLMAnalysis().run(
        adata,
        params={"task": "summarize_analysis", "provider": "offline", "model": "", "api_key": "", "base_url": ""},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert "Offline" in result.artifacts["response"]
    assert result.artifacts["model"] == "offline/local-rule-based"
    assert (tmp_path / "20-llm" / "summarize_analysis_offline.md").exists()


def test_export_uses_project_parameters_and_only_maintained_citations(monkeypatch, tmp_path):
    import json
    import zipfile
    from pathlib import Path

    import numpy as np
    import pandas as pd
    from anndata import AnnData

    import scatelier.engine.modules.s19_export as export_mod
    from scatelier.engine.modules.s19_export import S19Export

    project_dir = tmp_path / "project"
    output_dir = project_dir / "outputs"
    project_dir.mkdir()
    (project_dir / "analysis.py").write_text("print('analysis')\n", encoding="utf-8")
    ctx = AnalysisContext(
        project_dir=str(project_dir),
        project_name="export-test",
        output_dir=str(output_dir),
    )
    ctx.params = {"s02_qc": {"min_genes": 400}}
    ctx.mark_complete("s02_qc", {"status": "success"})
    ctx.save_project_file()

    monkeypatch.setattr(
        export_mod,
        "_detect_installed_packages",
        lambda: {"scanpy": "1.11", "unknown-package": "9.9"},
    )
    adata = AnnData(
        X=np.ones((2, 2)),
        obs=pd.DataFrame(index=["c1", "c2"]),
        var=pd.DataFrame(index=["g1", "g2"]),
    )
    result = S19Export().run(
        adata,
        params={"project_dir": str(project_dir), "include_source": True},
        output_dir=str(output_dir),
    )

    export_dir = Path(result.artifacts["output_dir"])
    snapshot = json.loads((export_dir / "parameters.json").read_text(encoding="utf-8"))
    citations = (export_dir / "citations.bib").read_text(encoding="utf-8")
    assert result.success
    assert snapshot["analysis_parameters"]["s02_qc"]["min_genes"] == 400
    assert "scatelier_scanpy" in citations
    assert "unknown-package" not in citations
    with zipfile.ZipFile(export_dir / "project_scripts.zip") as archive:
        assert "analysis.py" in archive.namelist()
        assert not any(name.startswith("outputs/") for name in archive.namelist())


def test_knk_uses_current_matrix_after_gene_subsetting(monkeypatch, tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    import scatelier.engine.modules.s18_knk as knk_mod
    from scatelier.engine.modules.s18_knk import S36ScTenifoldKnk

    genes = ["A", "B", "C", "D"] + [f"G{i}" for i in range(20)]
    adata = AnnData(
        X=np.arange(25 * len(genes), dtype=float).reshape(25, len(genes)),
        obs=pd.DataFrame(index=[f"cell_{i}" for i in range(25)]),
        var=pd.DataFrame(index=genes),
    )
    adata.raw = adata.copy()
    current_genes = ["B", "D"] + [f"G{i}" for i in range(18)]
    adata = adata[:, current_genes].copy()

    captured = {}

    def fake_run_knk_batch(expr_df, ko_genes, out_dir, tag="KO", **kwargs):
        captured["index"] = list(expr_df.index)
        captured["shape"] = expr_df.shape
        return {
            "B": pd.DataFrame(
                {
                    "gene": list(expr_df.index),
                    "FC": np.arange(len(expr_df)),
                    "p.adj": [0.01] + [0.8] * (len(expr_df) - 1),
                }
            )
        }

    monkeypatch.setattr(knk_mod, "run_knk_batch", fake_run_knk_batch)
    result = S36ScTenifoldKnk().run(
        adata,
        params={"ko_genes": "B", "volcano_padj_thr": 0.05, "volcano_fc_thr": 0.0},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert set(captured["index"]) == set(current_genes)
    assert "B" in captured["index"]
    assert "A" not in captured["index"]
    assert captured["shape"] == (20, 25)


def test_subcluster_fine_labels_accept_new_string_categories(tmp_path):
    import numpy as np
    import pandas as pd
    from anndata import AnnData

    import scatelier.engine.modules.s12_subcluster as sub_mod
    from scatelier.engine.modules.s12_subcluster import S16Subcluster

    adata = AnnData(
        X=np.ones((40, 4), dtype=float),
        obs=pd.DataFrame(
            {
                "cell_type": pd.Categorical(["T Cells"] * 40),
                "leiden": ["0"] * 20 + ["1"] * 20,
            },
            index=[f"cell_{i}" for i in range(40)],
        ),
        var=pd.DataFrame(index=["CD3D", "CD8A", "IL7R", "CCR7"]),
    )
    adata.obsm["X_pca"] = np.random.default_rng(1).normal(size=(40, 3))
    adata.obsm["X_umap"] = np.random.default_rng(2).normal(size=(40, 2))

    def fake_score_cell_level(ad_work, markers, cluster_key="leiden", auto_threshold=False):
        return {"0": "T Cells", "1": "T Cells"}, None

    def fake_run_subcluster_pipeline(adata_in, lineage_mask, fine_markers, leiden_resolution, cluster_key, output_dir, **kwargs):
        ad_sub = adata_in[lineage_mask, :].copy()
        ad_sub.obs[cluster_key] = ["0"] * 20 + ["1"] * 20
        subtype_col = cluster_key.replace("leiden", "subtype")
        ad_sub.obs[subtype_col] = ["CD4_Naive"] * 20 + ["CD8_Cytotoxic"] * 20
        return ad_sub, {"0": "CD4_Naive", "1": "CD8_Cytotoxic"}

    monkeypatch = __import__("pytest").MonkeyPatch()
    monkeypatch.setattr(sub_mod, "score_cell_level", fake_score_cell_level)
    monkeypatch.setattr(sub_mod, "run_subcluster_pipeline", fake_run_subcluster_pipeline)
    try:
        result = S16Subcluster().run(adata, params={"lineages": "T_cell"}, output_dir=str(tmp_path))
    finally:
        monkeypatch.undo()

    assert result.success
    assert set(result.adata.obs["cell_type_fine"]) == {"CD4_Naive", "CD8_Cytotoxic"}


def test_gsea_blank_gmt_uses_default_gene_sets(monkeypatch, tmp_path):
    import sys
    import types
    import pandas as pd

    from scatelier.engine.modules.s14_gsea import S13GSEA
    from scatelier.engine.shared.comparison_state import publish_comparison

    deg_dir = tmp_path / "13-deg"
    deg_dir.mkdir()
    pd.DataFrame(
        {
            "gene": ["IFIT1", "IFIT2", "ISG15", "MX1", "SOX10", "S100B", "CD3D", "LYZ"],
            "Z": [5, 4, 3, 2, -1, -2, -3, -4],
        }
    ).to_csv(deg_dir / "deg_demo.csv", index=False)
    publish_comparison(tmp_path, [deg_dir / "deg_demo.csv"])

    captured = {}

    def fake_prerank(**kwargs):
        captured["gene_sets"] = kwargs["gene_sets"]
        return types.SimpleNamespace(
            res2d=pd.DataFrame(
                {
                    "Term": ["Interferon_Response"],
                    "NES": [1.8],
                    "FDR q-val": [0.01],
                }
            )
        )

    monkeypatch.setitem(sys.modules, "gseapy", types.SimpleNamespace(prerank=fake_prerank))
    result = S13GSEA().run(
        None,
        params={"gmt_path": "", "ranking_metric": "Z", "min_size": 1, "max_size": 500, "permutation_num": 50},
        output_dir=str(tmp_path),
    )

    assert result.success
    assert isinstance(captured["gene_sets"], dict)
    assert "Interferon_Response" in captured["gene_sets"]
    assert any(path.endswith("gsea_results.csv") for path in result.artifacts["tables"])


def test_trajectory_parses_multiple_celltype_labels():
    from scatelier.engine.modules.s16_trajectory import S18Trajectory

    module = S18Trajectory()

    assert module._parse_label_list("Schwann Cells,T Cells CD4+\nNeutrophils") == [
        "Schwann Cells",
        "T Cells CD4+",
        "Neutrophils",
    ]
    assert module._parse_label_list(["Fibroblasts", " Myeloid "]) == ["Fibroblasts", "Myeloid"]
