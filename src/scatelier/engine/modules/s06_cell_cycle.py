"""S06: Cell cycle scoring and regression."""

from typing import Any

import anndata
import scanpy as sc

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.progress import ProgressTracker
from scatelier.engine.registry import register
from scatelier.engine.shared.i18n import t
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
                help="Regress out S and G2M scores",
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

        # Validate requested regressors before discarding any previous result.
        s_present = [g for g in S_GENES if g in adata.var_names]
        g2m_present = [g for g in G2M_GENES if g in adata.var_names]
        cc_ok = len(s_present) >= 5 and len(g2m_present) >= 5
        if regress_cc and not cc_ok:
            return StepResult.fail([t("Cell-cycle regression requires at least five markers in each of S and G2M.")])
        if regress_mt and "pct_counts_mt" not in adata.obs:
            return StepResult.fail([t("Run QC to calculate pct_counts_mt before mitochondrial regression.")])

        if "lognorm" in adata.layers:
            adata.X = adata.layers["lognorm"].copy()
        if "regressed" in adata.layers:
            del adata.layers["regressed"]

        if progress:
            progress.step_start(100, "Cell cycle scoring...")

        if cc_ok:
            sc.tl.score_genes_cell_cycle(
                adata, s_genes=s_present, g2m_genes=g2m_present
            )
            phase_counts = {str(k): int(v) for k, v in adata.obs["phase"].value_counts().items()}
        else:
            phase_counts = {"Unknown": adata.n_obs}
            adata.obs["phase"] = "Unknown"
            adata.obs["S_score"] = float("nan")
            adata.obs["G2M_score"] = float("nan")

        # Build regression keys
        regress_keys = []
        if regress_mt:
            regress_keys.append("pct_counts_mt")
        if regress_cc:
            regress_keys.extend(["S_score", "G2M_score"])

        if regress_keys:
            if progress:
                progress.step_progress(60, f"Regressing out: {regress_keys}")
            sc.pp.regress_out(adata, keys=regress_keys)
            adata.layers["regressed"] = adata.X.copy()
        else:
            if progress:
                progress.step_progress(60, "No regression variables selected")

        counts = " · ".join(f"{key}: {count:,}" for key, count in phase_counts.items())
        summary = (t("Cell cycle scored: {counts}").format(counts=counts) if cc_ok else
                   t("Not enough S/G2M markers. Phase is Unknown and cell-cycle scores are unavailable."))
        if progress:
            progress.step_complete(summary)
        import json
        adata.uns["scatelier_cell_cycle_resource"] = json.dumps(resource_provenance("cell_cycle"))
        return StepResult.ok(
            adata=adata,
            messages=[summary] if cc_ok else [],
            artifacts={
                "phase_counts": phase_counts,
                "regressed": regress_keys,
                "s_genes_found": len(s_present),
                "g2m_genes_found": len(g2m_present),
            },
            warnings=[] if cc_ok else [summary],
        )
