"""Read-only arithmetic over explicit margins or current step records, never model output."""

from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral
import re
import unicodedata

from .shared.i18n import get_language
from .shared.result_insights import result_available


def tr(en, zh):
    return zh if get_language() == "zh" else en


def count(value):
    if isinstance(value, bool) or not isinstance(value, Integral) or not 0 <= value < 10**12:
        raise ValueError("Expected a non-negative count")
    return int(value)


def rate(n, total):
    if n > total or total <= 0:
        raise ValueError("Invalid denominator")
    return f"{n:,}/{total:,} ({100*n/total:.2f}%)"


@dataclass(frozen=True)
class Evidence:
    lines: tuple[str, ...]
    external: bool = False
    blocked: bool = False

    @property
    def report(self):
        if self.blocked:
            return self.lines[0]
        source = (tr("Supplied counts, not independently verified", "按所给计数复算，来源未经核实")
                  if self.external else tr("Current records by step", "本项目各步骤记录"))
        return source + "\n" + "\n".join(f"[E{i}] {line}" for i, line in enumerate(self.lines, 1))

    def instruction(self):
        return (
            "\nThe app displays the following calculation separately; this satisfies all requests for numbers. "
            "Interpret its meaning and limitations only. Cite relevant rows as [E1], etc. "
            "Answer only the non-arithmetic part in one short standalone paragraph. "
            "Do not repeat quantities even in words, give formulas or compare magnitudes. "
            "Use only references like [E1] for calculated facts. No numbered lists or actions. "
            "Never infer cell identity, accuracy, biological replication, or causality from counts. "
            "Do not compare different step populations as if matched. "
            "Normalized expression is not raw counts for count-based inference.\n" + self.report
        )

    def explanation(self, text, question):
        """Check references and numeric separation, NOT the truth of qualitative prose."""
        clean = unicodedata.normalize("NFKC", text)
        refs = re.findall(r"\[E([0-9]+)\]", clean)
        rest = re.sub(r"\[E[0-9]+\]", "", clean)
        if (not refs or not set(refs) <= {str(i) for i in range(1, len(self.lines) + 1)}
                or re.search(r"[\[\]{}]|\x60{3}|\bE[0-9]+", rest)):
            return ""
        identifiers = set(_SYMBOL.findall(question))
        if qualitative(rest, identifiers) and not re.search(r"\bbetween\s+\[E[0-9]+\]", clean, re.I):
            return text
        # Keep one contiguous closing caveat, never splice clauses or rewrite a claim.
        for paragraph in reversed(re.split(r"\n\s*\n", text)[-4:]):
            if len(paragraph) > 800:
                continue
            if not re.search(r"[.?!。？！]\s*$", paragraph):
                continue
            for start in re.finditer(r"(?:^|(?<=[。！？])|(?<=[.!?])\s)\s*", paragraph):
                candidate = paragraph[start.end():]
                if _LIMITATION.match(candidate.removeprefix("**")):
                    plain = unicodedata.normalize("NFKC", candidate)
                    if qualitative(re.sub(r"\[E[0-9]+\]", "", plain), identifiers):
                        return candidate
        return ""


_SYMBOL = re.compile(r"(?<![A-Za-z0-9_])[A-Z]{2,}[0-9]+[A-Z0-9]*(?![A-Za-z0-9_])")
_LIMITATION = re.compile(
    r"(?:No[,. :]|Neither\b|These (?:counts|labels|data)\b|This (?:does not|cannot|is not|only)\b|"
    r"Rounding\b|Summing\b|Random cell splits\b|Cannot\b|Without\b|不能|不可以|无法|仅凭|这只|这不|"
    r"这些(?:计数|数字|标签)|分母不|若每|双细胞判定|要(?:判断|验证|评估))", re.I)
_NUMBER_WORD = re.compile(
    r"\b(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|[a-z]+teen|"
    r"twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety|hundred|thousand|million|billion|"
    r"percent|twice|half|quarter)\b|"
    r"百分之|[零〇一二两三四五六七八九十百千万亿]{2,}|[一二两三四五六七八九十](?:分之|个|成|例|倍|点[一二三四五六七八九])", re.I)


def qualitative(text, identifiers):
    text = _SYMBOL.sub(lambda m: "" if m[0] in identifiers else m[0], text)
    return (bool(re.search(r"[a-zA-Z一-鿿]", text))
            and not re.search(r"[%‰=<>≤≥+/∪∩⊆]|[零〇百千万亿]", text)
            and not any(c.isnumeric() and c not in "一二三四五六七八九十" for c in text)
            and not _NUMBER_WORD.search(text))


def union(total, a, b, both):
    total, a, b = map(count, (total, a, b))
    if not total or max(a, b) > total:
        raise ValueError("Invalid margins")
    low, high = max(0, a+b-total), min(a, b)
    if both is not None:
        both = count(both)
        if not low <= both <= high:
            raise ValueError("Impossible overlap")
        either = a + b - both
        return (tr(f"Either: {rate(either, total)}; neither: {total-either:,}.",
                   f"任一：{rate(either, total)}；均不满足：{total-either:,}。"),
                tr(f"Both: {both:,}; A only: {a-both:,}; B only: {b-both:,}.",
                   f"交集：{both:,}；仅 A：{a-both:,}；仅 B：{b-both:,}。"))
    lo, hi = a+b-high, a+b-low
    smaller, larger = ("A", "B") if a <= b else ("B", "A")
    return (tr(f"Either: {lo:,} to {hi:,} / {total:,}; neither: {total-hi:,} to {total-lo:,}.",
               f"任一：{lo:,} 至 {hi:,} / {total:,}；均不满足：{total-hi:,} 至 {total-lo:,}。"),
            tr(f"Overlap {low:,} to {high:,}. Minimum union when {smaller} is contained in {larger}.",
               f"交集范围 {low:,} 至 {high:,}。{smaller} 全部落在 {larger} 内时，并集最小。"))


def margins(fields):
    fields = {k: None if k == "both" and v is None else count(v) for k, v in fields.items()}
    total = fields["total"]
    if set(fields) in ({"total", "a", "b"}, {"total", "a", "b", "both"}):
        return union(total, fields["a"], fields["b"], fields.get("both"))
    if set(fields) == {"total", "positive", "unknown"}:
        pos, unknown = fields["positive"], fields["unknown"]
        resolved = total - unknown
        all_rate = rate(pos, total)
        upper = rate(pos+unknown, total)
        known = rate(pos, resolved) if resolved else tr("undefined", "无定义")
        return (tr(f"Positive among resolved: {known}; observed over all: {all_rate}.",
                   f"已定标签中阳性：{known}；全部中的已知阳性：{all_rate}。"),
                tr(f"If resolved labels hold, lower bound = observed; upper = {upper}. Unresolved: {unknown:,}.",
                   f"假定已定标签正确，下界为已知阳性占比，上界 {upper}；未定 {unknown:,}。"))
    if set(fields) == {"total", "positive"}:
        return (tr("Positive: ", "阳性：") + rate(fields["positive"], total),)
    raise ValueError("Unsupported schema")


def groups(pairs):
    pairs = [(count(n), count(d)) for n, d in pairs]
    if not 2 <= len(pairs) <= 32 or any(not d or n > d for n, d in pairs):
        raise ValueError("Invalid groups")
    pooled = rate(sum(n for n, _ in pairs), sum(d for _, d in pairs))
    mean = sum(Fraction(n, d) for n, d in pairs) / len(pairs)
    equal = len({d for _, d in pairs}) == 1
    return (tr(f"Pooled across disjoint groups: {pooled}. Larger groups have more weight.",
               f"假定各组互斥，合并：{pooled}。分母越大，权重越高。"),
            tr(f"Equal weight per group (n={len(pairs)}): {float(100*mean):.2f}%.",
               f"各组等权平均（{len(pairs)} 组）：{float(100*mean):.2f}%。") +
            (tr(" Equal denominators guarantee equality.", " 分母相同，两者必相等。") if equal else
             tr(" Unequal denominators; rates may still coincide. Equal denominators guarantee equality.",
                " 分母不同，两者仍可能相等；分母相同则必相等。")))


_FIELDS = {"总数": "total", "阳性": "positive", "未定": "unknown", "交集": "both", "重叠": "both"}
_INPUT = re.compile(r"(?<![a-zA-Z])(counts|计数|groups|分组)\s*[:：](?=\s*(?:[a-zA-Z一-鿿]+\s*=|[0-9]+\s*/))", re.I)


def supplied(question):
    """A single, delimited block, with no guessing the roles of numbers in free prose."""
    headers = list(_INPUT.finditer(question))
    if not headers:
        return None
    try:
        header, = headers
        block = re.split(r"[;；\n。]", question[header.end():], maxsplit=1)[0].strip()
        parts = re.split(r"[,，]", block)
        if header[1].lower() in ("groups", "分组"):
            pairs = []
            for part in parts:
                m = re.fullmatch(r"\s*([0-9]{1,12})\s*/\s*([0-9]{1,12})\s*", part)
                if not m:
                    raise ValueError
                pairs.append(tuple(map(int, m.groups())))
            return Evidence(groups(pairs), external=True)
        data = {}
        for part in parts:
            m = re.fullmatch(r"\s*([a-zA-Z一-鿿]+)\s*=\s*([0-9]{1,12}|\?)\s*", part)
            if not m:
                raise ValueError
            key = _FIELDS.get(m[1], m[1].lower())
            if key in data:
                raise ValueError
            data[key] = None if (key, m[2]) == ("both", "?") else int(m[2])
        return Evidence(margins(data), external=True)
    except (ValueError, KeyError):
        return Evidence((tr("Check one set of counts and its denominator. Example: Counts: total=100, A=40, B=30, both=?;",
                            "请核对同一总体的计数和分母。例如：计数：总数=100，A=40，B=30，交集=?；"),),
                        external=True, blocked=True)


_STEPS = {
    "s02_qc": r"\bqc\b|quality control|质控",
    "s03_doublets": r"doublets?|untested|双细胞|未检测",
    "s04_filter": r"filter|retention|retained|excluded|过滤|保留|排除",
    "s10_annotation": r"unassigned|unknown|未分配|未注释",
    "s14_gsea": r"gsea|enrichment|富集",
}


def step_line(step, data):
    def get(key):
        return count(data[key])

    if step == "s02_qc":
        value = rate(get("n_flagged"), get("n_cells_before"))
        return tr(f"QC flagged: {value}. Preview only.", f"质控标记：{value}。预览未删除细胞。")
    if step == "s03_doublets":
        tested, untested = get("tested_cells"), get("untested_cells")
        value = rate(get("total_doublets"), tested)
        coverage = rate(tested, tested + untested)
        return tr(f"Possible doublets among tested: {value}; untested: {untested:,}; coverage: {coverage}. "
                  "Neither untested nor negative confirms a singlet.",
                  f"受检中疑似双细胞：{value}；未检测：{untested:,}；覆盖率：{coverage}。未检测或阴性都不能确认单细胞。")
    if step == "s04_filter":
        total, kept = get("n_before"), get("n_after")
        value = rate(kept, total)
        line = tr(f"Filter retained: {value}; excluded: {total-kept:,}.",
                  f"过滤保留：{value}；排除：{total-kept:,}。")
        if "excluded_qc" in data and "excluded_doublets" in data:
            qc, extra = get("excluded_qc"), get("excluded_doublets")
            if qc + extra != total - kept:
                raise ValueError("Exclusions do not reconcile")
            line += tr(f" QC: {qc:,}; additional doublet exclusions: {extra:,}.",
                       f" 质控排除：{qc:,}；双细胞额外排除：{extra:,}。")
        return line
    if step == "s10_annotation":
        composition = data.get("composition")
        if not isinstance(composition, dict) or get("unassigned_cells") != count(composition.get("Unknown", 0)):
            raise ValueError("Missing composition or conflicting Unknown count")
        value = rate(get("unassigned_cells"), sum(map(count, composition.values())))
        return tr(f"Literal Unknown in label table: {value}. Not an error rate.",
                  f"标签表内 Unknown：{value}。不是错误率。")
    if step == "s14_gsea":
        value = rate(get("passing_terms"), get("tested_terms"))
        return tr(f"Enrichment terms passing / tested: {value}. Terms may repeat across comparisons.",
                  f"富集达标条目 / 受检条目：{value}。同一条目可在不同组间比较中重复计入。")
    raise ValueError("Unsupported step")


def project_lines(context):
    lines = {}
    for step in _STEPS:
        if not result_available(context, step):
            if step in context.step_results or context.latest_attempt(step):
                lines[step] = ""
            continue
        record = context.step_results[step]
        try:
            metrics = record.get("metrics") or {}
            artifacts = record.get("artifacts") or {}
            if not isinstance(metrics, dict) or not isinstance(artifacts, dict):
                raise ValueError("Invalid step record")
            for key in metrics.keys() & artifacts.keys():
                if key in {"n_before", "n_after", "n_flagged", "n_cells_before", "tested_cells",
                           "untested_cells", "total_doublets", "excluded_qc", "excluded_doublets",
                           "passing_terms", "tested_terms", "unassigned_cells"} and (
                        count(metrics[key]) != count(artifacts[key])):
                    raise ValueError("Conflicting sources")
            line = step_line(step, {**artifacts, **metrics})
            if context.step_status(step) == "warning" or record.get("warnings"):
                line += tr(" Review step warnings.", " 请复查该步警告。")
            lines[step] = line
        except (KeyError, ValueError, TypeError):
            lines[step] = ""
    return lines


def boundary(question):
    """Local limits on interpretation, not a claim that the model was validated."""
    if re.search(r"(?i)\b(?:rpkm|fpkm|tpm)\b", question):
        return tr("Normalized expression is not raw counts. Verify the measured columns and original units.",
                  "归一化表达量不是原始计数，请核对实际测量的列和原始单位。")
    if re.search(r"(?i)doublet|双细胞|cell identity|细胞身份|注释准确", question):
        return tr("Thresholds alone do not validate cell identity or doublet calls.",
                  "仅凭阈值不能验证细胞身份或确认双细胞。")
    if re.search(r"(?i)donor|patient|供体|患者|重复", question):
        return tr("Cell counts do not establish independent biological replication.",
                  "细胞数量不能证明存在独立的生物学重复。")
    return ""


def for_question(question, records, focus, *, project=True):
    external = supplied(question)
    if external and not external.blocked and (note := boundary(question)):
        return Evidence((*external.lines, note), external=True)
    if external or not project:
        return external
    if not re.search(r"核算|复算|比例|百分比|多少|覆盖率|recalculate|how many|fraction|percentage|coverage|\brate\b",
                     question, re.I):
        return None
    if re.search(r"(?i)external|outside study|another dataset|另有|外部|文献|其他项目", question):
        return None
    steps = [k for k, pattern in _STEPS.items() if re.search(pattern, question, re.I)]
    if not steps and focus in _STEPS and re.search(r"本页|此步|this (?:page|step)", question, re.I):
        steps = [focus]
    if not steps:
        return None
    if not all(records.get(k) for k in steps):
        if records or re.search(r"本次|本项目|当前|核算|复算|my project|this step|recalculate", question, re.I):
            return Evidence((tr("Current step counts are missing, stale or inconsistent. Check the run and denominators.",
                                "本次步骤计数缺失、已过期或相互矛盾，请核对运行记录和分母。"),), blocked=True)
        return None
    return Evidence(tuple(records[k] for k in steps))
