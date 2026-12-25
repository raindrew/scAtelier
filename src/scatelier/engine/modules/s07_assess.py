"""Read-only integration diagnostics, embedded in the batch page."""

from scatelier.engine.base import BaseModule, StepResult
from scatelier.engine.params import ParamDefinition
from scatelier.engine.registry import register
from scatelier.engine.shared.integration_quality import assess_integration


@register
class S07AssessIntegration(BaseModule):
    module_id = "s07_assess"
    name = "Integration Assessment"
    description = "Read-only scIB label/batch silhouettes and graph connectivity; no aggregate winner"
    category = "integration"
    gui_hidden = True
    opt_in = True
    dependencies = ["s07_batch"]
    optional_dependencies = ["s10_annotation", "s12_subcluster"]

    def required_steps(self, adata=None):
        # Imported latent representations and reviewed labels are valid inputs.
        return []

    def parameters(self):
        return {
            "label_key": ParamDefinition("label_key", "Reviewed Cell Type Column", "str", ""),
            "batch_key": ParamDefinition("batch_key", "Batch Key", "str", "sample"),
            "before_rep": ParamDefinition("before_rep", "Before Representation", "str", "X_pca_batch", advanced=True),
            "after_rep": ParamDefinition("after_rep", "After Representation", "str", "X_harmony", advanced=True),
            "max_cells": ParamDefinition("max_cells", "Assessment Cell Limit", "int", 2000, 100, 5000, advanced=True),
            "quality_neighbors": ParamDefinition("quality_neighbors", "Assessment Graph Neighbors", "int", 15, 2, 100, advanced=True),
            "before_graph": ParamDefinition("before_graph", "Uncorrected Graph", "str", "scatelier_uncorrected_connectivities", advanced=True),
            "random_seed": ParamDefinition("random_seed", "Random Seed", "int", 0, 0, 2147483646, advanced=True),
        }

    def run(self, adata, params=None, output_dir="", progress=None):
        if adata is None:
            return StepResult.fail(["Load data with latent representations and reviewed labels before assessing integration."])
        if not output_dir:
            return StepResult.fail(["Select a project output folder before assessing integration; results are never written implicitly into the source-code directory."])
        try:
            _, audit, paths, figure, warnings = assess_integration(adata, params or {}, output_dir, progress)
        except (ImportError, OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
            return StepResult.fail([str(exc)])
        return StepResult.ok(adata=adata, data_changed=False, warnings=warnings,
            messages=["Integration assessment saved without modifying expression, representations, graphs or downstream analysis state. Higher mixing alone is not evidence of preserved biology."],
            metrics={"assessed_cells": audit["asw_cells"], "retained_labeled_cells": audit["retained_cells"],
                     "backend": "scib", "assessment_only": True},
            artifacts={"figures": [figure], "tables": paths})
