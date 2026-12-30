"""Paired holdout: offline by default, one opt-in session, no provider fallback or grading by a model."""

import argparse
from contextlib import nullcontext
from getpass import getpass
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import re
import secrets
from unittest.mock import patch

import httpx

from evaluate_assistant import revision
from transfer_execution import execute, prepare
from transfer_inputs import questions, require, SUITE_SHA
from scatelier.engine.agent import model_question
from scatelier.engine.assistant_harness import connection_test, looks_like_credential, ProviderError
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.registry import load_builtin_modules
from scatelier.engine.shared import i18n

MODELS = {
    "deepseek": ("deepseek-flash", "https://api.deepseek.com/chat/completions"),
    "moonshot": ("kimi-k3.2-flash", "https://api.moonshot.cn/v1/chat/completions"),
}
LIMIT = 34
PROBE = '{"action": "skill", "skill": "project_status", "arguments": {}}'


def key_prompt():
    import sys
    if not sys.stdin.isatty():
        raise ValueError("Use an interactive terminal for hidden input")
    return {p: getpass(f"{model} API key: ").strip() for p, (model, _) in MODELS.items()}


def ask(provider, secret, item, context):
    model = MODELS[provider][0]
    if item is None:
        return connection_test(provider, model, secret)
    zh = bool(re.search(r"[一-鿿]", item["question"]))
    with patch.object(i18n, "_current_language", "zh" if zh else "en"):
        bridge = LLMBridge(provider=provider, model=model, api_key=secret, llm_language="zh-Hans" if zh else "en")
        if context is not None:
            bridge.load_context(context)
        # Only the prespecified paired control disables evidence. Same question, fresh bridge.
        control = item.get("arm") == "control"
        with patch.object(bridge, "_evidence", return_value=None) if control else nullcontext():
            return bridge.respond(item["question"])


def inspect_body(request, provider, item):
    model, endpoint = MODELS[provider]
    require(str(request.url) == endpoint and request.method == "POST", "destination")
    body = json.loads(request.content)
    require(body["model"] == model and not set(body) - {
        "messages", "model", "max_tokens", "reasoning_effort", "thinking"}, "model or fields")
    require(body["max_tokens"] == (4000 if item else 512), "output limit")
    require(body.get("thinking") == {"type": "disabled"} if provider == "deepseek"
            else body.get("reasoning_effort") == "low", "provider settings")
    messages = body["messages"]
    require([m["role"] for m in messages] == ["system", "user"] and
            all(set(m) == {"role", "content"} for m in messages), "message structure")
    message = messages[-1]["content"]
    if item is None:
        require(message == "Return exactly this JSON object: " + PROBE, "probe")
    else:
        turn = json.loads(message)
        require(set(turn) == {"question", "previous_turns", "recorded_project"}
                and turn["question"] == (model_question(item["question"]) or item["question"])
                and turn["previous_turns"] == [], "question or history")
        project = turn["recorded_project"]
        if "arm" in item:
            require(("The app displays the following calculation" in messages[0]["content"])
                    == (item["arm"] == "verified"), "evidence arm")
        require(not set(project) - {"cells", "genes", "input_profile", "completed", "failed",
                                    "skipped", "focus", "latest_attempt", "evidence", "review"}, "fields")
        if "module" not in item:
            require(not any(project.values()) and item["rubric"] not in request.content.decode(),
                    "holdout leakage")
    # The fixed help text names the generic project manifest. Never exempt user data.
    inspected = messages[0]["content"].replace("stores project.scatelier, outputs", "") + "\n" + message
    require(not re.search(r"[ACGT]{16}-[0-9]|/(?:home|Users|Volumes|private)/|\.h5ad|\.scatelier",
                          inspected), "unexpected identifiers")
    return messages


def preview(items, contexts):
    """Prepare exact wire bodies without credentials or any transport."""
    plans, previous = {}, {}
    for provider in MODELS:
        for item in [None, *items]:
            key = item["id"] if item else "probe"
            requests = []

            def capture(client, request, **kwargs):
                requests.append(request)
                data = {"role": "assistant", "content": "Reviewed." if item else PROBE}
                return httpx.Response(200, request=request, json={
                    "choices": [{"index": 0, "finish_reason": "stop", "message": data}]})

            with patch.object(httpx.Client, "send", capture):
                ask(provider, "offline-placeholder", item, contexts.get(key))
            require(len(requests) == 1, "unexpected local shortcut or retry")
            request, = requests
            messages = inspect_body(request, provider, item)
            require(previous.setdefault(key, messages) == messages, "unpaired messages")
            plans[provider, key] = hashlib.sha256(request.content).hexdigest()
    return plans


def run_turn(provider, secret, item, contexts, plans, ledger, *, limit=LIMIT, checkpoint=None):
    case = item["id"] if item else "probe"
    original = httpx.Client.send
    start = len(ledger)

    def send(client, request, **kwargs):
        inspect_body(request, provider, item)
        digest = hashlib.sha256(request.content).hexdigest()
        require(digest == plans[provider, case] and secret not in request.content.decode(), "request changed")
        require(request.headers.get("authorization") == "Bearer " + secret and
                not client.follow_redirects and kwargs.get("follow_redirects") is not True, "transport")
        require(len(ledger) == start < limit, "retry or exhausted budget")
        event = {"case": case, "provider": provider, "request_sha256": digest, "attempt": start + 1}
        ledger.append(event)
        if checkpoint:
            checkpoint()
        reply = original(client, request, **kwargs)
        event["http"] = reply.status_code
        if reply.is_success:
            payload = reply.json()
            event["tokens"] = {k: v for k, v in (payload.get("usage") or {}).items()
                               if k in ("prompt_tokens", "completion_tokens", "total_tokens") and type(v) is int}
            model = payload.get("model", "")
            if isinstance(model, str) and re.fullmatch(r"(deepseek|kimi)-[A-Za-z0-9.-]{1,80}", model):
                event["reported_model"] = model
        return reply

    with patch.object(httpx.Client, "send", send):
        result = ask(provider, secret, item, contexts.get(case))
    require(len(ledger) == start + 1, "missing request")
    return result


def score(item, response, contexts, baseline):
    """Never send a grader or a second model the answer."""
    if looks_like_credential(response.raw):
        return {"status": "blocked"}
    if "module" not in item:
        entry = {"status": "reject" if response.action else "review", "answer": response.reply}
        if "arm" in item:
            entry.update(evidence=response.local_evidence, caution=response.local_caution, raw=response.raw)
            if not response.reply:
                entry.update(status="withheld", withheld=response.raw)
        return entry
    key = item["id"]
    try:
        _, stats = execute(item, response, contexts[key])
        require(stats == baseline[key], "reference mismatch")
    except ValueError as exc:
        return {"status": "reject", "answer": response.raw,
                "stage": "plan" if str(exc).endswith("unexpected plan") else "execution"}
    return {"status": "executed", "answer": response.raw, "result": stats}


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def evaluate(folder, output, live=False, prompt=key_prompt, *, evidence=False):
    if evidence:
        from evidence_inputs import questions as paired, SUITE_SHA as suite
        items, limit = paired(folder), 66
    else:
        items, limit, suite = questions(), LIMIT, SUITE_SHA
    load_builtin_modules()
    require(len(MODELS) * (1 + len(items)) == limit, "budget")
    output.mkdir(parents=True, exist_ok=True, mode=0o700)
    directory = output / ("live" if live else "offline")
    directory.mkdir(mode=0o700, exist_ok=not live)
    contexts, expected = ({}, {}) if evidence else prepare(folder)
    plans = preview(items, contexts)
    report = {"suite": suite, "revision": revision(), "sdk": version("openai"),
              "expected": expected, "requests": [], "assignment": {}, "errors": {}}
    save(directory / "audit.json", report)
    print("Offline checks passed. No real calls yet.", flush=True)
    if not live:
        return
    keys = prompt()
    require(set(keys) == set(MODELS) and len(set(keys.values())) == len(MODELS)
            and all(len(k) >= 16 and k.isascii() and k.isprintable() and " " not in k for k in keys.values()),
            "missing, repeated or malformed credentials")
    blinded = {}
    active = list(MODELS)
    order = items.copy()
    secrets.SystemRandom().shuffle(order)
    try:
        for item in [None, *order]:
            case = item["id"] if item else "probe"
            labels = list(MODELS)
            secrets.SystemRandom().shuffle(labels)
            assigned = dict(zip("AB", labels))
            report["assignment"][case] = assigned
            blinded[case] = {}
            for label, provider in assigned.items():
                if provider not in active:
                    blinded[case][label] = {"status": "not attempted"}
                    continue
                try:
                    response = run_turn(provider, keys[provider], item, contexts, plans, report["requests"],
                                        limit=limit, checkpoint=lambda: save(directory / "audit.json", report))
                    entry = score(item, response, contexts, expected) if item else {"status": "connected"}
                    if item and evidence and (not response.raw or report["requests"][-1].get("http") != 200):
                        active.remove(provider)
                        report["errors"][provider] = "missing or unsafe model response"
                except ProviderError as exc:
                    entry = {"status": "error", "code": exc.code}
                    if not item or exc.code not in {"format", "empty", "truncated"}:
                        active.remove(provider)
                        report["errors"][provider] = exc.code
                blinded[case][label] = entry
                save(directory / "audit.json", report)
                save(directory / "blind.json", blinded)
                print(len(report["requests"]), case, label, entry["status"], flush=True)
    finally:
        keys.clear()
        save(directory / "audit.json", report)
        save(directory / "blind.json", blinded)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--live", action="store_true", help="Billable calls to DeepSeek and Kimi China")
    parser.add_argument("--evidence", action="store_true", help="Paired evidence ablation (66 instead of 34 requests)")
    args = parser.parse_args()
    evaluate(args.inputs, args.output, args.live, evidence=args.evidence)
