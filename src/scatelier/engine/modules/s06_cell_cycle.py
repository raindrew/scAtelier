"""S06: Cell cycle scoring and regression."""

from typing import Any

import anndata
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.markers import S_GENES, G2M_GENES, resource_provenance


@register
class S06CellCycle(BaseModule):
    module_id = "s06_cell_cycle"
    name = "Cell Cycle Scoring"
    description = "Score S/G2M phases and regress out cell cycle effects"
    category = "preprocessing"
    dependencies = ["s05_normalize"]

    def parameters(self) -> dict[str, ParamDefinition]:
        return {
            "regress_cc": ParamDefinition(
                key="regress_cc", label="Regress Cell Cycle",
                type="bool", default=False,
                help="Regress out S and G2M scores along with MT%",
            ),
            "regress_mt": ParamDefinition(
                key="regress_mt", label="Regress MT%",
                type="bool", default=False,
                help="Also regress out MT percentage",
            ),
        }

    def run(
        self,
        adata: anndata.AnnData,
        params: dict[str, Any] = None,
        output_dir: str = "",
        progress: ProgressTracker = None,
    ) -> StepResult:
        params = params or {}
        regress_cc = params.get("regress_cc", False)
        regress_mt = params.get("regress_mt", False)

        if "lognorm" in adata.layers:
            adata.X = adata.layers["lognorm"].copy()
        if "regressed" in adata.layers:
            del adata.layers["regressed"]

        if progress:
            progress.step_start(100, "Cell cycle scoring...")

        # Filter marker genes to those present
        s_present = [g for g in S_GENES if g in adata.var_names]
        g2m_present = [g for g in G2M_GENES if g in adata.var_names]
        cc_ok = len(s_present) >= 5 and len(g2m_present) >= 5

        if cc_ok:
            sc.tl.score_genes_cell_cycle(
                adata, s_genes=s_present, g2m_genes=g2m_present
            )
            phase_counts = dict(adata.obs["phase"].value_counts())
        else:
            phase_counts = {"G1": adata.n_obs}
            adata.obs["phase"] = "G1"
            adata.obs["S_score"] = 0.0
            adata.obs["G2M_score"] = 0.0

        # Build regression keys
        regress_keys = []
        if regress_mt and "pct_counts_mt" in adata.obs.columns:
            regress_keys.append("pct_counts_mt")
        if regress_cc and cc_ok:
            regress_keys.extend(["S_score", "G2M_score"])

        if regress_keys:
            if progress:
                progress.step_progress(60, f"Regressing out: {regress_keys}")
            sc.pp.regress_out(adata, keys=regress_keys)
            adata.layers["regressed"] = adata.X.copy()
        else:
            if progress:
                progress.step_progress(60, "No regression variables selected")

        if progress:
            progress.step_complete(
                f"Cell cycle: {phase_counts}"
            )

        warnings = [] if cc_ok else [
            "Too few S/G2M marker genes were present; all cells were left as G1 and no cell-cycle regression was applied."
        ]
        import json
        adata.uns["scatelier_cell_cycle_resource"] = json.dumps(resource_provenance("cell_cycle"))
        return StepResult.ok(
            adata=adata,
            messages=[f"Cell cycle scored: {phase_counts}"],
            artifacts={
                "phase_counts": {str(k): int(v) for k, v in phase_counts.items()},
                "regressed": regress_keys,
                "s_genes_found": len(s_present),
                "g2m_genes_found": len(g2m_present),
            },
            warnings=warnings,
        )
