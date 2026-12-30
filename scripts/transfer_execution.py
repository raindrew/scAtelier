"""Run only the four exact, frozen operations, in disposable projects."""

from copy import deepcopy
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from scatelier.engine.agent import parse_agent_response, validate_agent_plan
from scatelier.engine.context import AnalysisContext
from scatelier.engine.shared.expression import rna_counts_digest
from scatelier.gui.workers import AgentPlanWorker
from transfer_inputs import expected_flags, load_inputs, questions, require


def approved(item, response, context):
    action = response.action
    if not action or action.action != "execute_plan" or len(action.plan) != 1:
        return None
    if item.get("module") not in {"s02_qc", "s04_filter", "s05_normalize"}:
        return None
    step = action.plan[0]
    if step.module_id != item["module"] or step.params != item["params"]:
        return None
    validation = validate_agent_plan(action, context)
    if not validation.ok or len(validation.action.plan) != 1:
        return None
    checked = validation.action.plan[0]
    if checked.module_id != step.module_id or checked.params != step.params:
        return None
    return validation.action.plan


def check_matrix(item, original, result, root):
    key = item["id"]
    stats = {"cells": result.n_obs, "genes": result.n_vars}
    if key in ("E1", "E2"):
        require(rna_counts_digest(result) == rna_counts_digest(original), "QC altered input")
        passed = expected_flags(original, item["dataset"])
        require(np.array_equal(result.obs.qc_pass, passed), "QC decisions")
        if key == "E2":
            require(result.obs.pct_counts_mt.isna().all(), "unavailable MT")
        stats.update(flagged=int((~passed).sum()), flags_sha256=hashlib.sha256(passed.tobytes()).hexdigest())
    elif key == "E3":
        keep = expected_flags(original, "brain")
        subset = original[keep]
        genes = np.asarray((subset.X > 0).sum(axis=0)).ravel() >= 3
        require(rna_counts_digest(result) == rna_counts_digest(subset[:, genes]), "filtered counts or identities")
        table, = root.glob("outputs/runs/*/01-qc/cell_filter_decisions.csv")
        audit = pd.read_csv(table, index_col=0)
        require(original.obs_names.equals(audit.index) and np.array_equal(keep, audit.retained), "filter audit")
    else:
        require(key == "E4", "unknown operation")
        require(rna_counts_digest(result, matrix=result.layers["counts"]) == rna_counts_digest(original),
                "changed counts or IDs")
        x = original.X.astype("float64")
        scale = 12000 / np.asarray(x.sum(axis=1)).ravel()
        expected = x.multiply(scale[:, None]).tocsr()
        expected.data = np.log1p(expected.data)
        for actual in (result.X, result.layers["lognorm"]):
            diff = (expected - actual).data
            require(np.all(np.abs(diff) <= 2e-6), "log normalization")
        hvg = result.var.highly_variable.to_numpy()
        require(hvg.sum() >= 1500 and result.uns["scatelier_normalization"]["hvg_flavor"] == "seurat",
                "variable genes")
        stats.update(selected=int(hvg.sum()), hvg_sha256=hashlib.sha256(hvg.tobytes()).hexdigest())
    return stats


def execute(item, response, source):
    module = item["module"]
    with tempfile.TemporaryDirectory(prefix="scatelier-transfer-") as tmp:
        root = Path(tmp)
        ctx = AnalysisContext(adata=source.adata.copy(), completed_steps=source.completed_steps.copy(),
                              step_results=deepcopy(source.step_results), params=deepcopy(source.params),
                              project_dir=tmp, output_dir=str(root / "outputs"))
        steps = approved(item, response, ctx)
        require(steps, "unexpected plan")
        ctx.save_checkpoint("input")
        ctx.save_project_file()
        worker = AgentPlanWorker(steps, ctx)
        errors = []
        worker.step_error.connect(lambda step, reason: errors.append(step))
        worker.run()
        require(not errors, "worker failed")
        restored = AnalysisContext.load_project_file(tmp)
        require(restored.is_complete(module) and restored.params[module] == item["params"], "saved operation")
        stats = check_matrix(item, source.adata, restored.adata, root)
        return restored, stats


def prepare(folder):
    """Create fixed prerequisites independent of model answers and provider order."""
    contexts = load_inputs(folder)
    expected = {}
    for item in questions():
        if "module" not in item:
            continue
        key = item["id"]
        plan = [{"module": item["module"], "params": item["params"]}]
        response = parse_agent_response(json.dumps({"action": "execute_plan", "plan": plan}))
        restored, expected[key] = execute(item, response, contexts[key])
        if key in ("E1", "E3"):
            contexts[{"E1": "E3", "E3": "E4"}[key]] = restored
    return contexts, expected
