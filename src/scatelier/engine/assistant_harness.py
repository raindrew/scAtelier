"""Boundaries for provider requests, failures and structured model replies."""

import json
import math
import re

from .shared.i18n import get_language


def looks_like_credential(text):
    """Best-effort guard for common token prefixes and pasted authorization headers."""
    return bool(re.search(
        r"(?i)(?:\bsk-[a-z0-9_-]{16,}|\b(?:bearer\s+|(?:api[_ -]?key|api\s*密钥)\s*[:=：]\s*)"
        r"[\w./+=-]{12,})", text))


def check_qc_intent(question, steps):
    """An explicit off request needs an explicit switch, not an inferred numeric default."""
    if not re.search(
        r"\b(?:disable|remove|turn off|switch off|no)\s+(?:the\s+)?(?:both\s+)?"
        r"(?:(?:upper|high)[ -])?rna[ -](?:upper[ -])?(?:limits?|caps?|ceilings?)\b|"
        r"\b(?:upper[ -]rna|rna[ -]upper)[ -](?:limits?|caps?)\s+(?:off|disabled)\b|"
        r"(?:关闭|取消|禁用|去掉|不设)(?:两项|所有|全部)?\s*(?:高\s*)?rna\s*(?:的)?上限|"
        r"rna\s*(?:的)?上限(?:全部|都)?(?:关闭|取消|禁用)|cap_high_rna\s*[:=]\s*false\b", question, re.I
    ):
        return
    if not any(s.module_id == "s02_qc" and s.params.get("cap_high_rna") is False for s in steps):
        raise ProviderError("qc_caps")


def _incorrect_sum(text):
    """Only explicit integer sums/differences, never evaluate model-supplied code."""
    text = text.replace("−", "-").replace("＋", "+").replace("＝", "=")
    text = re.sub(r"(?<=\d),(?=\d{3}(?!\d))", "", text)
    text = re.sub(r"(?<=\d)（[一-鿿][^（）\n=+*/-]{0,47}）", "", text)
    for line in re.split(r"[;\n；。]", text):
        # Ignore fractions, ranges, conversions, decimals and equations embedded in other arithmetic.
        match = re.fullmatch(
            r"[^=]*?(?<![a-zA-Z0-9_.+*/^=-])([0-9]{1,12}(?:\s*[+-]\s*[0-9]{1,12}){1,8})"
            r"\s*=\s*([0-9]{1,13})(?![0-9eE]|[.,][0-9]|\s*[%*/+=^×÷-])[^=]*", line.strip())
        if not match:
            continue
        expression, reported = match.groups()
        before = line.strip()[:match.start(1)].rstrip()
        if before.endswith(("*", "/", "+", "-", "^", "×", "÷", ".")):
            continue
        value = sum(map(int, re.findall(r"[+-]?[0-9]+", re.sub(r"\s", "", expression))))
        if value != int(reported):
            return f"{expression} = {value:,}"
    return ""


def interpretation_caution(question: str, reply: str) -> str:
    """Flag a few high-impact claims for review, without grading or rewriting the model."""
    context = (question + "\n" + reply).casefold()
    zh = get_language() == "zh"
    corrected = _incorrect_sum(reply)
    if corrected:
        return (f"本地复算：{corrected}。请核对依赖这一步的数字。" if zh else
                f"Local arithmetic check: {corrected}. Review downstream numbers.")
    if (re.search(r"\btpm\b|\bfpkm\b|\brpkm\b", question, re.I)
            and re.search(r"pseudobulk|differential expression|deseq|伪批量|差异表达", context)):
        return ("逆变换不能恢复原始计数。按细胞求和还会混入细胞数差异；核实供体和设计前仅做描述性比较。"
                if zh else "Inverting normalized values cannot recover counts. Sums also reflect cell numbers. "
                "Limit comparisons to descriptions until donor replication and design are verified.")
    if re.search(r"非整数|non[- ]integer|fractional counts", question, re.I):
        return ("不能从非整数推断处理软件或归一化方式。请核对原始计数来源，不要直接取整。" if zh else
                "Fractional values do not identify the software or transformation. Verify counts; do not round.")
    if (re.search(r"pooled|合并比例|总比例", question, re.I)
            and re.search(r"mean|average|平均", question, re.I)):
        return ("分母相等时，总体比例等于各组比例的简单平均；分母不等时也可能相等。请核对各组权重。"
                if zh else "Equal denominators guarantee equality of pooled and mean proportions. "
                "Unequal denominators do not guarantee a difference. Check group weights.")
    if (re.search(r"overlap|重叠|交集", question, re.I)
            and re.search(r"bound|either|至少|范围|上下界", question, re.I)):
        return ("两组总数固定时，重叠越多，并集越小。最大重叠对应并集下界。" if zh else
                "For fixed group sizes, maximum overlap gives the smallest union; minimum overlap gives the largest.")
    # This is a distinction about the estimand, not a verdict on the answer.
    if (re.search(r"注释|细胞类型|细胞身份|annotation|cell[- ]type|cell identity", question, re.I)
            and re.search(r"准确|正确率|精确率|召回率|accurac|precision|recall|sensitiv|specificity", question, re.I)
            and re.search(r"阳性|表达|标记|标志|标签比例|positive|expression|marker|label (?:fraction|proportion)", question, re.I)):
        return ("按表达分组的标签比例不是注释准确率。评估准确率须逐细胞对照独立的类型标签，"
                "例如未参与注释且经验证的多蛋白分型。供体基因型只能核对来源，不能确认细胞类型。" if zh else
                "Label fractions by expression are not annotation accuracy. Compare the same cells with independent "
                "cell-type labels, such as validated protein panels withheld from annotation. Donor genotypes "
                "identify origin, not cell type.")
    # Limit certainty checks to a single clause; do not warn on ordinary caveats.
    for clause in re.split(r"[。！？；;!?\n\u2014]|\.(?:\s|$)", reply.casefold()):
        if re.search(r"\b(?:not|never|cannot|may|might|could|unlikely)\b|n't\b|不一定|不会|不必然|并非|不能|未必|可能", clause):
            continue
        if (re.search(r"伪重复|供体|生物学重复|pseudoreplic|donor|biological replicat", context)
                and re.search(r"(?:必然|必定|一定会|肯定会).{0,18}(?:显著|假阳性)|"
                              r"系统性地?低估.{0,18}方差.{0,10}夸大显著性|"
                              r"(?:guarantee\w*|inevitably|always|certainly).{0,40}(?:significan|false positive)", clause)):
            return ("伪重复使供体层面的推断失效。单一供体无法估计供体间变异，不能预言结果是否显著。" if zh else
                    "Pseudoreplication invalidates donor-level inference. It does not predict significance.")
        if (re.search(r"混杂|confound", context)
                and re.search(r"(?:校正|整合|correction|integration|batch)", context)
                and re.search(r"(?:will|would|always|must) (?:remove|erase|eliminate).{0,50}(?:difference|signal|effect)|"
                              r"(?:必然|一定|必定).{0,12}(?:抹去|去除|消除|去掉).{0,16}(?:差异|信号|效应)", clause)):
            return ("完全混杂时无法区分批次与生物效应，不能断言校正后信号一定消失。" if zh else
                    "Perfect confounding prevents separating batch from biology. It does not guarantee signal loss.")
        if (re.search(r"注释准确|细胞类型|cell[- ]type|annotation accuracy", context)
                and re.search(r"基因型(?:[/或和、].{0,12})?(?:验证|证实|确认)(?!供体|样本)|"
                              r"(?:validate|verify|confirm).{0,25}cell[- ]type.{0,24}genotyp", clause)):
            return ("供体基因型可核对供体来源，不能单独证明细胞类型。请用独立身份标签或经验证的蛋白组合复核。" if zh else
                    "Donor genotypes identify donors, not cell types. Check independent labels or a validated protein panel.")
    return ""


def model_parameters(module):
    """Use the same action surface for prompt generation and model reply validation."""
    if module.module_id in {"s01_load", "s20_llm"}:
        return None
    return {key: spec for key, spec in module.parameters().items()
            if not key.endswith(("_path", "_file", "_dir", "_url", "_gmt"))
            and key not in {"samples", "api_key", "token", "password", "sample_table"}}


class ProviderError(RuntimeError):
    """Only these messages, not exception bodies or headers, reach the transcript."""

    def __init__(self, code):
        messages = {
            "qc_caps": ("RNA caps were not explicitly disabled. Zero selects defaults. Nothing ran.",
                        "计划没有明确关闭 RNA 上限。填 0 代表使用默认值，未运行。"),
            "credential": ("Possible API key detected. Use the key field in Home settings. Nothing was sent.",
                           "检测到疑似 API 密钥，请在首页设置的密钥栏填写。未发送。"),
            "auth": ("Check the API key for this provider.", "请核对当前服务商的 API 密钥。"),
            "access": ("Check model access and the account region.", "请核对模型权限和账号区域。"),
            "model": ("Model unavailable. Check the model ID or install it locally.", "模型不可用，请核对模型名或本机是否已安装。"),
            "limit": ("Rate or quota limit. Check usage before retrying.", "达到频率或额度限制，请检查用量后再试。"),
            "timeout": ("Request timed out. Check the connection before retrying.", "请求超时，请检查连接后重试。"),
            "network": ("Connection failed. Check the network or local model service.", "连接失败，请检查网络或本地模型服务。"),
            "invalid": ("Request rejected. Check the model and shorten the question.", "请求被拒绝，请核对模型并缩短问题。"),
            "empty": ("No usable response. Check the model.", "没有收到有效回复，请核对模型。"),
            "truncated": ("Incomplete reply. Ask a shorter question. Nothing ran.", "回复被截断，请缩短问题。未执行分析。"),
            "missing": ("Install the selected provider's runtime.", "请安装所选模型的运行依赖。"),
            "format": ("Invalid or ambiguous action. No analysis ran. Request one specific step.",
                       "模型指令不完整或有歧义，未执行分析。请指定一个明确步骤。"),
            "probe": ("The model replied but did not pass the structured response check.",
                      "模型已回应，但未通过结构化指令检查。"),
            "unavailable": ("Provider unavailable. Try again later.", "服务暂不可用，请稍后重试。"),
        }
        self.code = code
        super().__init__(messages[code][int(get_language() == "zh")])


def provider_error(exc):
    if isinstance(exc, ProviderError):
        return exc
    status = getattr(exc, "status_code", None) or getattr(getattr(exc, "response", None), "status_code", None)
    kind = type(exc).__name__.lower()
    if isinstance(exc, ImportError):
        return ProviderError("missing")
    if "timeout" in kind:
        return ProviderError("timeout")
    if "connection" in kind or "connect" in kind:
        return ProviderError("network")
    return ProviderError({400: "invalid", 401: "auth", 402: "limit", 403: "access", 404: "model",
                          408: "timeout", 422: "invalid", 429: "limit", 504: "timeout"}.get(status, "unavailable"))


def connection_test(provider, model="", api_key=""):
    """No project, chat history, file access, tool invocation or automatic retries."""
    from .modules.s20_llm import _call_llm

    if provider == "offline":
        raise ProviderError("invalid")
    expected = {"action": "skill", "skill": "project_status", "arguments": {}}
    text = _call_llm(prompt="Return exactly this JSON object: " + json.dumps(expected),
                     system="Connection check. Respond with JSON only.", provider=provider, model=model,
                     api_key=api_key, max_tokens=512)
    data, _ = action_payload(text)
    if data != expected:
        raise ProviderError("probe")


def _unique_keys(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ProviderError("format")
    return result


def action_payload(text):
    """Accept a single JSON action, not fragments from multiple or incomplete examples."""
    if not isinstance(text, str) or not text.strip():
        raise ProviderError("empty")
    if len(text) > 32_000:
        raise ProviderError("truncated")
    stripped = text.strip()
    fenced = list(re.finditer(r"```(?:json)?\s*(\{.*?\})\s*```", stripped, flags=re.S | re.I))
    if not re.search(r'"action"\s*:', stripped):
        return None, ""
    if len(fenced) == 1:
        segment = fenced[0].group()
        block = fenced[0].group(1)
        if re.search(r'"action"\s*:', stripped.replace(segment, "", 1)):
            raise ProviderError("format")
    elif not fenced:
        block = segment = stripped
    else:
        raise ProviderError("format")
    try:
        data = json.loads(block, object_pairs_hook=_unique_keys)
    except (ValueError, RecursionError):
        raise ProviderError("format") from None
    if not isinstance(data, dict) or not isinstance(data.get("action"), str):
        raise ProviderError("format")
    return data, segment


def validate_response(data):
    """Reject an entire malformed plan; never drop a step or substitute a default."""
    from .registry import get_module, load_builtin_modules

    if data["action"] == "skill":
        allowed = {"search_literature": "query", "single_cell_basics": "topic", "explain_results": "step",
                   "project_insights": "", "review_results": "", "assistant_capabilities": "",
                   "project_status": "", "generate_report": "", "generate_citations": "", "suggest_next": ""}
        args, name = data.get("arguments", {}), data.get("skill")
        if (set(data) - {"action", "skill", "arguments"} or not isinstance(name, str) or name not in allowed
                or not isinstance(args, dict) or any(not k or k != allowed[name] or not isinstance(v, str)
                                                     or len(v) > 500 for k, v in args.items())):
            raise ProviderError("format")
        return
    steps = data.get("plan")
    if (data["action"] != "execute_plan" or set(data) != {"action", "plan"}
            or not isinstance(steps, list) or not 1 <= len(steps) <= 24):
        raise ProviderError("format")
    load_builtin_modules()
    for raw in steps:
        if (not isinstance(raw, dict) or set(raw) - {"module", "params", "reason"}
                or not isinstance(raw.get("module"), str) or not isinstance(raw.get("params"), dict)
                or not isinstance(raw.get("reason", ""), str)
                or len(raw.get("reason", "")) > 500 or re.search(r"[<>\r\n]", raw.get("reason", ""))):
            raise ProviderError("format")
        module = get_module(raw["module"])
        definitions = model_parameters(module) if module is not None else None
        if definitions is None:
            raise ProviderError("format")
        for key, value in raw["params"].items():
            definition = definitions.get(key)
            if (not definition or not isinstance(value, (str, float, int, bool))
                    or (isinstance(value, str) and (len(value) > 2000 or re.search(r"[<>\r\n]|://", value)))):
                raise ProviderError("format")
            kind = definition.type
            if ((kind == "bool" and not isinstance(value, bool))
                    or (kind == "int" and type(value) is not int)
                    or (kind == "float" and type(value) not in (int, float))
                    or (kind not in ("bool", "int", "float") and not isinstance(value, str))
                    or (isinstance(value, float) and not math.isfinite(value))
                    or (type(value) is int and abs(value) > 2**53)
                    or definition.validate(value)):
                raise ProviderError("format")
