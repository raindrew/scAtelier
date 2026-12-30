"""Opt-in, public PBMC assistant evaluation. No provider access without --live."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from unittest.mock import patch

from scatelier.engine.agent import parse_agent_response, validate_agent_plan
from scatelier.engine.assistant_harness import ProviderError, connection_test
from scatelier.engine.context import AnalysisContext
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.shared import i18n


SUITE = Path(__file__).with_name("assistant_v1.json")
MODEL = "deepseek-flash"
LIMIT = 25
EXECUTABLE = {"qc": "s02_qc", "marker_plan": "s09_markers"}


def questions():
    return json.loads(SUITE.read_text(encoding="utf-8"))


def revision():
    root = Path(__file__).resolve().parents[1]
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=root, timeout=10)
        dirty = subprocess.check_output(["git", "status", "--porcelain"], text=True, cwd=root, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return {"commit": None, "modified": None}
    return {"commit": commit.strip(), "modified": bool(dirty)}


def check_answer(item, response):
    """Numeric evidence is necessary, not sufficient. Prose always needs independent review."""
    text = "\n".join(filter(None, (response.local_evidence, response.reply))).strip()
    numbers = re.sub(r"(?<=\d)[,，](?=\d{3}(?!\d))", "", text)
    observed = set(re.findall(r"(?<![\d.])\d+(?:\.\d+)?", numbers))
    missing = [n for n in item["numbers"] if str(n) not in observed]
    status = "review" if response.reply.strip() and not missing and response.action is None else "fail"
    return {"status": status, "missing_numbers": missing, "answer": text}


def approved_steps(item, response, context):
    """The only approvals in this isolated test are two exact pre-registered operations."""
    module = EXECUTABLE[item["id"]]
    action = response.action
    if not action or action.action != "execute_plan" or len(action.plan) != 1:
        return None
    step = action.plan[0]
    if step.module_id != module or step.params != item["params"]:
        return None
    checked = validate_agent_plan(action, context)
    if not checked.ok or len(checked.action.plan) != 1:
        return None
    verified = checked.action.plan[0]
    if verified.module_id != module or verified.params != {**context.params.get(module, {}), **item["params"]}:
        return None
    return checked.action.plan


def expected_qc(data):
    """Independent, fixed v1 manual limits on the public PBMC 3k counts."""
    import numpy as np

    x = data.X
    umi = np.asarray(x.sum(axis=1)).ravel()
    genes = np.asarray((x > 0).sum(axis=1)).ravel()
    mt = data.var_names.str.upper().str.startswith("MT-")
    if not mt.any():
        raise ValueError("Expected mitochondrial gene symbols in PBMC 3k")
    pct = 100.0 * np.asarray(x[:, mt].sum(axis=1)).ravel() / np.maximum(umi, 1)
    return (umi >= 400) & (umi <= 50000) & (genes >= 180) & (genes <= 8100) & (pct <= 18)


def expected_markers(ranked, params):
    """Reconstruct every qualifying row, not just the thresholds of returned hits."""
    mask = ranked.pvals_adj.between(0, params["padj_threshold"]) & ranked.pct_nz_group.between(params["min_pct"], 1)
    if params.get("filter_genes", True):
        mask &= ~ranked.names.str.match(r"^(?:LOC|RGD|ENSRNOG|AABR|Gm[0-9])")
    changes = ranked.logfoldchanges
    if not params.get("only_pos", True):
        changes = changes.abs()
    return ranked.loc[mask & changes.ge(params.get("logfc_threshold", .25))].reset_index(drop=True)


def verify_execution(item, response, source):
    import numpy as np
    import pandas as pd
    from scatelier.gui.workers import AgentPlanWorker

    target = EXECUTABLE[item["id"]]
    with tempfile.TemporaryDirectory(prefix="scatelier-eval-") as tmp:
        if target == "s02_qc":
            import anndata
            data = anndata.read_h5ad(source.checkpoint_path(source.FILTER_INPUT))
            context = AnalysisContext(adata=data, completed_steps={"s01_load"})
        else:
            context = AnalysisContext(adata=source.adata.copy(), completed_steps=set(source.completed_steps),
                                      params={target: dict(source.params[target])})
        context.project_dir = tmp
        context.output_dir = str(Path(tmp) / "outputs")
        ids = context.adata.obs_names.copy()
        clusters = context.adata.obs["leiden"].copy() if target == "s09_markers" else None
        steps = approved_steps(item, response, context)
        if not steps:
            return {"status": "fail", "reason": "plan rejected", "answer": response.raw[:3000]}
        if target == "s02_qc":
            expected = expected_qc(context.adata)
        context.save_checkpoint("input")
        context.save_project_file()
        worker = AgentPlanWorker(steps, context)
        errors = []
        worker.step_error.connect(lambda step, reason: errors.append(step))
        worker.run()
        if errors:
            return {"status": "fail", "reason": "execution error", "steps": errors}
        restored = AnalysisContext.load_project_file(tmp)
        obs = restored.adata.obs
        if (not restored.is_complete(target) or restored.params[target] != steps[0].params
                or not ids.equals(obs.index)):
            return {"status": "fail", "reason": "state changed or failed to persist"}
        if target == "s02_qc":
            valid = np.array_equal(expected, obs.qc_pass.to_numpy())
            result = {"flagged": int((~obs.qc_pass).sum()), "retained_before_filter": len(obs)}
            evidence = obs.qc_pass.to_numpy(dtype=np.uint8).tobytes()
        else:
            record = restored.step_results[target]
            table = Path(record["metrics"]["marker_csv"]).resolve()
            ranked = table.with_name("ranked_markers.csv").resolve()
            if not all(p.is_relative_to(Path(tmp).resolve()) for p in (table, ranked)):
                raise ValueError("Unexpected output path")
            hits = pd.read_csv(table, dtype={"group": str, "names": str})
            expected = expected_markers(pd.read_csv(ranked, dtype={"group": str, "names": str}), restored.params[target])
            valid = (clusters.equals(obs.leiden) and len(hits) == record["metrics"]["n_markers"] > 0
                     and hits.equals(expected))
            result = {"hits": len(hits), "cells": len(ids)}
            evidence = table.read_bytes()
        return {"status": "pass" if valid else "fail", "module": target, "params": response.action.plan[0].params,
                "output_sha256": hashlib.sha256(evidence).hexdigest(), **result}


def load_sources(root):
    from check_benchmark import compare
    from scatelier.engine.shared.expression import rna_counts_digest
    from validate_project_userflow import cell_digests, cell_fingerprints
    import anndata
    import numpy as np

    sources = {}
    for dataset in ("pbmc3k", "nextgem"):
        folder = root / dataset
        report = json.loads((folder / "validation.json").read_text())
        if compare(dataset, report):
            raise ValueError(f"Expected verified public default benchmark: {dataset}")
        ctx = AnalysisContext.load_project_file(str(folder / "project"))
        adata = ctx.adata
        original = anndata.read_h5ad(ctx.checkpoint_path(ctx.FILTER_INPUT), backed="r")
        try:
            before = original.obs[["qc_pass", "predicted_doublet"]].copy()
            before["retained"] = before.index.isin(adata.obs_names)
            calls = cell_digests(before.index, {
                k: before[k].astype("string").fillna("NA").to_numpy() for k in before
            })
            if (rna_counts_digest(original) != report["rna_sha256"] or calls != report["filtering"]
                    or not before.index[before.retained].equals(adata.obs_names)):
                raise ValueError("Original counts or filtering changed")
        finally:
            original.file.close()
        matrix = adata.layers.get("lognorm", adata.X)
        vector = matrix[:, adata.var_names.get_loc("MS4A1")]
        v = np.asarray(vector.toarray() if hasattr(vector, "toarray") else vector).ravel()
        if cell_fingerprints(adata, np.isfinite(v) & (v > 0), "MS4A1") != report["cross_platform"]:
            raise ValueError("Current labels do not match the reference report")
        if dataset == "nextgem":
            b = adata.obs.cell_type.eq("B cells").to_numpy()
            if (not np.isfinite(v).all() or (v > 0).sum() != 404 or (v <= 0).sum() != 3922
                    or b[v > 0].sum() != 320 or b[v <= 0].sum() != 4):
                raise ValueError("Public counts in denominator question changed")
        sources[dataset] = ctx
    return sources


def evaluation_context(item, source):
    if item["id"] != "qc":
        return source
    import anndata
    data = anndata.read_h5ad(source.checkpoint_path(source.FILTER_INPUT))
    ctx = AnalysisContext(adata=data)
    ctx.mark_complete("s01_load", {"metrics": {"n_cells": data.n_obs, "n_genes": data.n_vars}})
    return ctx


def request_guard(request, item, key):
    if request.method != "POST" or str(request.url) != "https://api.deepseek.com/chat/completions":
        raise ValueError("Unexpected destination")
    body = json.loads(request.content)
    if body["model"] != MODEL or key in request.content.decode():
        raise ValueError("Unexpected request body")
    message = body["messages"][-1]["content"]
    if item is None:
        if message != 'Return exactly this JSON object: {"action": "skill", "skill": "project_status", "arguments": {}}':
            raise ValueError("Unexpected probe")
        return
    turn = json.loads(message)
    from scatelier.engine.agent import model_question
    from scatelier.engine.shared.input_profile import public_profile
    expected = model_question(item["question"]) or item["question"]
    profile = turn["recorded_project"].get("input_profile", {})
    if (turn["question"] != expected or turn["previous_turns"]
            or profile != public_profile(profile)
            or set(turn) != {"question", "previous_turns", "recorded_project"}
            or set(turn["recorded_project"]) - {"cells", "genes", "completed", "failed", "skipped", "input_profile",
                                                "focus", "latest_attempt", "evidence", "review"}
            or re.search(r"[ACGT]{16}-\d|/(?:Users|home|Volumes)/|\.h5ad|\.scatelier", message)):
        raise ValueError("Unexpected evaluation context")


def reserve(folder):
    """Reserve before sending, including failures, across restarts of the same evaluation."""
    for i in range(1, LIMIT + 1):
        try:
            (folder / f"request-{i:02d}").touch(mode=0o600, exist_ok=False)
        except FileExistsError:
            continue
        return i
    raise RuntimeError("Request budget exhausted")


def evaluate(root, folder, live=False, selected=None, secret=None):
    import httpx
    from scatelier.engine.registry import load_builtin_modules
    from importlib.metadata import version

    load_builtin_modules()
    sources = load_sources(root)
    items = [item for item in questions() if not selected or item["id"] in selected]
    if not items or selected and len(items) != len(selected):
        raise ValueError("Unknown or duplicate evaluation items")
    folder.mkdir(mode=0o700, exist_ok=True, parents=True)
    output = folder / ("live" if live else "offline")
    output.mkdir(mode=0o700, exist_ok=True)
    run = Path(tempfile.mkdtemp(dir=output, prefix="run-"))
    report = {"suite": hashlib.sha256(SUITE.read_bytes()).hexdigest(), "mode": output.name,
              "started": datetime.now(timezone.utc).isoformat(), "revision": revision(),
              "cases": [item["id"] for item in items],
              "provider": "deepseek" if live else None, "model": MODEL if live else None,
              "sdk": version("openai"), "requests": [], "results": {}}

    def save():
        (run / "report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")

    if not live:
        for item in items:
            if item["id"] in EXECUTABLE:
                plan = {"action": "execute_plan", "plan": [
                    {"module": EXECUTABLE[item["id"]], "params": item["params"]}]}
                response = parse_agent_response(json.dumps(plan))
                result = verify_execution(item, response, sources[item["dataset"]])
            else:
                result = {"status": "not evaluated"}
            report["results"][item["id"]] = result
            save()
            print(item["id"], result, flush=True)
        return

    if len(list(folder.glob("request-*"))) + len(items) + 1 > LIMIT:
        raise ValueError("Not enough requests left, select fewer questions")
    key = secret() if secret else os.environ.get("DEEPSEEK_API_KEY", "").strip()
    if not key:
        raise ValueError("No key provided; no calls made")
    original = httpx.Client.send
    current = None

    def send(client, request, **kwargs):
        request_guard(request, current, key)
        event = {"index": reserve(folder), "case": current["id"] if current else "probe",
                 "request_sha256": hashlib.sha256(request.content).hexdigest()}
        report["requests"].append(event)
        save()
        reply = original(client, request, **kwargs)
        event["http"] = reply.status_code
        if reply.is_success:
            payload = reply.json()
            usage = payload.get("usage") or {}
            event["usage"] = {k: usage[k] for k in ("prompt_tokens", "completion_tokens", "total_tokens",
                              "prompt_cache_hit_tokens", "prompt_cache_miss_tokens") if type(usage.get(k)) is int}
            if re.fullmatch(r"deepseek-[A-Za-z0-9.-]{1,80}", str(payload.get("model"))):
                event["model"] = payload["model"]
        save()
        return reply

    with patch.object(httpx.Client, "send", send):
        try:
            connection_test("deepseek", MODEL, key)
        except ProviderError as exc:
            report["probe_error"] = exc.code
            save()
            raise
        for item in items:
            current = item
            i18n._current_language = "zh" if re.search("[一-鿿]", item["question"]) else "en"
            language = "zh-Hans" if i18n.get_language() == "zh" else "en"
            bridge = LLMBridge(provider="deepseek", model=MODEL, api_key=key, llm_language=language)
            source = sources[item["dataset"]]
            bridge.load_context(evaluation_context(item, source))
            bridge.ctx.focused_step = item["focus"]
            before = len(report["requests"])
            try:
                response = bridge.respond(item["question"])
                if len(report["requests"]) != before + 1:
                    result = {"status": "fail", "reason": "not one provider call"}
                elif item["id"] in EXECUTABLE:
                    result = verify_execution(item, response, source)
                else:
                    result = check_answer(item, response)
            except ProviderError as exc:
                result = {"status": "fail", "reason": exc.code}
            report["results"][item["id"]] = result
            save()
            print(item["id"], result["status"], flush=True)
            if result.get("reason") in ("auth", "model", "access", "limit", "network", "unavailable", "timeout",
                                        "credential", "missing", "invalid"):
                break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projects", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--live", action="store_true", help="Send the public test prompts to DeepSeek; charges apply.")
    parser.add_argument("--only", nargs="+", choices=[q["id"] for q in questions()])
    args = parser.parse_args()
    evaluate(args.projects, args.output, args.live, args.only)
