"""Layered configuration system for scAtelier.

Inspired by cellxgene's AppConfig hierarchy:
  - AppConfig: top-level orchestrator
  - ServerConfig: paths, ports, resource limits
  - DatasetConfig: analysis parameters, defaults
  - ClientConfig: desktop GUI preferences
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


@dataclass
class ServerConfig:
    """Server/paths/resource configuration."""
    data_dir: str = "data"
    output_dir: str = "outputs"
    checkpoint_dir: str = "checkpoints"
    r_scripts_dir: str = ""
    tmp_dir: str = ""
    max_file_size_gb: float = 5.0
    max_cells_per_request: int = 100000
    max_genes_per_heatmap: int = 100
    r_path: str = ""
    use_system_r: bool = True


@dataclass
class DatasetConfig:
    """Default parameters for the scAtelier analysis workflow."""
    qc_min_genes: int = 500
    qc_min_counts: int = 1000
    qc_max_counts: int = 25000
    qc_max_pct_mt: float = 10.0
    qc_mt_pattern: str = "MT-"
    qc_min_cells_for_doublet: int = 50
    doublet_expected_rate: float = 0.05
    doublet_n_prin_comps: int = 30
    target_sum: float = 1e4
    n_hvg: int = 2000
    hvg_flavor: str = "seurat"
    n_pcs: int = 30
    batch_key: str = "sample"
    use_bbknn: bool = True
    bbknn_neighbors: int = 3
    n_neighbors: int = 15
    leiden_resolution: float = 0.5
    umap_min_dist: float = 0.3
    sc_leiden_resolution: float = 0.3
    marker_min_pct: float = 0.25
    marker_logfc_threshold: float = 0.25
    deg_test_method: str = "wilcoxon"
    deg_padj_cutoff: float = 0.05
    deg_logfc_threshold: float = 0.6
    gsea_permutations: int = 200
    gsea_min_size: int = 5
    gsea_max_size: int = 500
    cellchat_n_permutations: int = 200
    cellchat_min_cells: int = 10
    knk_n_top_genes: int = 500
    random_seed: int = 1234


@dataclass
class ClientConfig:
    """GUI preferences."""
    theme: str = "light"
    language: str = "en"
    font_family: str = "PingFang SC, Microsoft YaHei, Segoe UI, sans-serif"
    font_size: int = 13
    figure_dpi: int = 150
    figure_format: str = "pdf"
    default_page: str = "home"
    show_advanced_params: bool = False
    auto_check_updates: bool = False


@dataclass
class AppConfig:
    """Top-level configuration orchestrator.

    Load order: defaults → project.scatelier → environment variables
    """
    server: ServerConfig = field(default_factory=ServerConfig)
    dataset: DatasetConfig = field(default_factory=DatasetConfig)
    client: ClientConfig = field(default_factory=ClientConfig)

    def to_dict(self) -> dict[str, Any]:
        return {
            "server": self._dc_to_dict(self.server),
            "dataset": self._dc_to_dict(self.dataset),
            "client": self._dc_to_dict(self.client),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "AppConfig":
        return cls(
            server=ServerConfig(**data.get("server", {})),
            dataset=DatasetConfig(**data.get("dataset", {})),
            client=ClientConfig(**data.get("client", {})),
        )

    @classmethod
    def from_project(cls, project_dir: str) -> "AppConfig":
        config = cls()
        config_path = Path(project_dir) / "project.scatelier"
        if config_path.exists():
            with open(config_path) as f:
                data = json.load(f)
            if "config" in data:
                config = cls.from_dict(data["config"])
        if os.environ.get("SCATELIER_R_PATH"):
            config.server.r_path = os.environ["SCATELIER_R_PATH"]
        if os.environ.get("SCATELIER_DATA_DIR"):
            config.server.data_dir = os.environ["SCATELIER_DATA_DIR"]
        return config

    def get(self, key: str, default: Any = None) -> Any:
        parts = key.split(".")
        obj = {"server": self.server, "dataset": self.dataset, "client": self.client}
        for part in parts:
            if isinstance(obj, dict):
                obj = obj.get(part, default)
            else:
                obj = getattr(obj, part, default)
        return obj

    @staticmethod
    def _dc_to_dict(obj) -> dict:
        return {k: v for k, v in obj.__dict__.items() if not k.startswith("_")}
