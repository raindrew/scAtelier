"""Offline replay of a private paired evidence run. No credentials, SDK calls or raw output."""
import argparse
from collections import Counter
import json
from pathlib import Path
from unittest.mock import patch

from evidence_inputs import questions, SUITE_SHA
from scatelier.engine.assistant_harness import looks_like_credential
from scatelier.engine.llm_bridge import LLMBridge
from scatelier.engine.modules import s20_llm
from scatelier.engine.shared import i18n


def require(condition):
    if not condition:
        raise ValueError("Incomplete, unsafe or mismatched evidence archive")


def replay(items, audit, blind):
    """Re-score visibility, not correctness. Block the provider boundary even on malformed inputs."""
    assignments = audit["assignment"]
    require(audit["suite"] == SUITE_SHA and not audit["errors"])
    expected = {i["id"] for i in items} | {"probe"}
    require(set(blind) == set(assignments) == expected)
    providers = {"deepseek", "moonshot"}
    ledger = audit["requests"]
    require(len(ledger) == len(expected)*2 and all(r.get("http") == 200 for r in ledger))
    require({(r["case"], r["provider"]) for r in ledger} ==
            {(k, p) for k in expected for p in providers})
    stats = {p: Counter() for p in sorted(providers)}
    for item in items:
        key = item["id"]
        require(set(blind[key]) == set(assignments[key]) == {"A", "B"})
        require(set(assignments[key].values()) == providers)
        if item["arm"] != "verified":
            continue
        rows = set()
        for label, entry in blind[key].items():
            raw = entry.get("raw") or entry.get("withheld") or entry["answer"]
            require(isinstance(raw, str) and 0 < len(raw) <= 32000 and not looks_like_credential(raw))
            provider = assignments[key][label]
            message = item["question"]
            language = "zh" if any("一" <= c <= "鿿" for c in message) else "en"
            with patch.object(i18n, "_current_language", language), \
                    patch.object(s20_llm, "_call_llm", return_value=raw) as stub:
                bridge = LLMBridge(provider=provider)
                response = bridge.respond(message)
                require(stub.call_count == 1 and not bridge.ctx.messages and response.action is None)
                require(response.local_evidence.startswith(("Supplied counts", "按所给计数")))
                rows.add(response.local_evidence)
            mode = "local_only"
            if response.reply:
                mode = "full" if response.reply == raw.strip() else "excerpt"
                if mode == "excerpt":
                    require(response.reply.startswith(("Model excerpt", "模型解释节选")))
            stats[provider][mode] += 1
        require(len(rows) == 1)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True, help="Existing private live subdirectory")
    args = parser.parse_args()
    files = [args.archive / name for name in ("audit.json", "blind.json")]
    require(all(f.is_file() and f.stat().st_size <= 8_000_000 for f in files))
    result = replay(questions(args.inputs), *(json.loads(f.read_text(encoding="utf-8")) for f in files))
    print(json.dumps({"visibility_only": result}, sort_keys=True))


if __name__ == "__main__":
    main()
