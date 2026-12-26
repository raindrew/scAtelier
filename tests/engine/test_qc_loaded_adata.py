"""Tests for running QC on an AnnData object already loaded in memory."""

from scatelier.engine.modules.s02_qc import S02QC


def test_qc_accepts_loaded_adata(mini_adata, tmp_path):
    result = S02QC().run(
        mini_adata,
        params={
            "min_ncount": 1,
            "max_ncount": 100000,
            "min_nfeature": 1,
            "max_nfeature": 100000,
            "max_mt_percent": 100.0,
            "mt_pattern": "^MT-",
            "remove_mt_genes": False,
            "samples": "[]",
        },
        output_dir=str(tmp_path),
    )

    assert result.success, result.errors
    assert result.adata is not None
    assert result.adata.n_obs == mini_adata.n_obs
    assert "n_genes_by_counts" in result.adata.obs
    assert "total_counts" in result.adata.obs
    assert "pct_counts_mt" in result.adata.obs
    assert result.artifacts["n_cells_after"] == mini_adata.n_obs
    reasons = result.adata.obs.qc_reason
    for key in ("total_counts", "n_genes_by_counts", "pct_counts_mt"):
        assert result.artifacts["qc_reason_counts"].get(key, 0) == reasons.str.contains(key).sum()
    assert result.artifacts["n_flagged"] == reasons.ne("").sum()
    assert (tmp_path / "01-qc" / "loaded_qc_violin.png").exists()
    assert (tmp_path / "01-qc" / "loaded_qc_scatter.png").exists()
