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
            "Pick only relevant rows. Start with their references, then give one self-contained limitation "
            "or next check. Do not summarize the table. "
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
        refs = [n for block in _REFERENCE.findall(clean) for n in re.findall(r"E([0-9]+)", block)]
        rest = _REFERENCE.sub("", clean)
        if (not refs or not set(refs) <= {str(i) for i in range(1, len(self.lines) + 1)}
                or re.search(r"[\[\]{}]|\x60{3}|\bE[0-9]+", rest)):
            return ""
        identifiers = set(_SYMBOL.findall(question))
        if (safe_interpretation(" ".join(rest.split()), question)
                and not re.search(r"\bbetween\s+\[E[0-9]+\]", clean, re.I)):
            return text
        if re.search(r"(?i)(?:^|\n)\s*(?:but|however|except|unless|actually|反过来|但是|不过|除非|实际上)", clean):
            return ""
        # Only an intact standalone caution, never a clause or a reconstructed quote.
        options = []
        for paragraph in reversed(re.split(r"\n[ \t]*\n", text)[-4:]):
            if not 12 <= len(paragraph) <= 1400:
                continue
            sentences = re.split(r"(?<=[。！？])|(?<=[.!?])\s+", paragraph.strip())
            for index, sentence in enumerate(sentences[:32]):
                candidate = sentence.strip().removeprefix("**").removesuffix("**")
                if not _LIMITATION.match(candidate):
                    continue
                if not re.search(r"[.?!。？！]$", candidate) or not 14 <= len(candidate) <= 450:
                    continue
                # Do not strand a qualification, a retraction or a second numerical claim.
                tail = " ".join(sentences[index + 1:]).strip()
                if tail and (re.match(r"(?i)(?:but|however|except|unless|actually|反过来|但是|不过|除非|实际上)", tail)
                             or not qualitative(_REFERENCE.sub("", tail), identifiers)):
                    continue
                plain = unicodedata.normalize("NFKC", candidate)
                if safe_interpretation(_REFERENCE.sub("", plain), question):
                    options.append(candidate)
        return max(options, key=lambda s: min(120, len(s)), default="")


_REFERENCE = re.compile(r"\[E[0-9]{1,2}(?: *, *E[0-9]{1,2}){0,6}\]")
_SYMBOL = re.compile(r"(?<![A-Za-z0-9_])[A-Z]{2,}[0-9]+[A-Z0-9]*(?![A-Za-z0-9_])")
_LIMITATION = re.compile(
    r"(?:No[,. :]|Neither\b|These (?:counts|labels|data)\b|This (?:does not|cannot|is not|only)\b|"
    r"Rounding\b|Summing\b|Random cell splits\b|Cannot\b|Without\b|Establishing\b|"
    r"They (?:target|measure|estimate)\b|Pooling\b|Equal weighting\b|"
    r"To (?:assess|validate|confirm|test)\b|Recover the\b|Splitting cells\b|"
    r"不能|不可以|无法|仅凭|这只|这不|该范围|需要说明|重叠本身|可行的描述|"
    r"这些(?:计数|数字|标签)|分母不|若每|双细胞判定|要(?:判断|验证|评估)|"
    r"[^。！？.\n]{2,65}(?:不能|无法|不等于|不代表|不必然|不足以|还需|需要独立|"
    r"\b(?:cannot|does not|do not|is not sufficient|requires independent)\b))", re.I)
_NUMBER_WORD = re.compile(
    r"\b(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|[a-z]+teen|"
    r"twenty|thirty|forty|fifty|sixty|seventy|eighty|ninety|hundred|thousand|million|billion|"
    r"percent|twice|half|quarter)\b|"
    r"百分之|[零〇一二两三四五六七八九十百千万亿]{2,}|[一二两三四五六七八九十](?:分之|个|成|例|倍|点[一二三四五六七八九])", re.I)


def qualitative(text, identifiers):
    text = _SYMBOL.sub(lambda m: "" if m[0] in identifiers else m[0], text)
    # A short list of paired categories, not arbitrary ratios, paths or URLs.
    text = re.sub(r"混合/未知|未知/混合|阳性/阴性|阴性/阳性|\b(?:mixed/unknown|unknown/mixed|positive/negative)\b",
                  "categories", text, flags=re.I)
    # Unicode also classifies 参 as numeric (formal three). Only exempt lexical uses.
    text = re.sub(r"参与|参考|参数|参加|参照|参阅|参选", "词", text)
    text = re.sub(r"两者|二者|两组|两个条件|一个条件|同一个|同一批|一一对应", "", text)
    # A relation between columns is not a claim that a table contains two columns.
    text = re.sub(r"(?<![有共含为计余零一二三四五六七八九十])两列(?=(?:可能|也许|会|是否|存在|之间|均|都|的|不|在))",
                  "列间", text)
    # Unicode versions before 15.1 miss common Chinese forms of "two".
    return (bool(re.search(r"[a-zA-Z一-鿿]", text))
            and not re.search(r"[%‰=<>≤≥+/∪∩⊆]|[零〇两兩俩倆百千万亿]", text)
            and not any(c.isnumeric() and c != "一" for c in text)
            and not _NUMBER_WORD.search(text))


def safe_interpretation(text, question):
    """Only qualitative prose. Passing these guards is not semantic verification."""
    clean = unicodedata.normalize("NFKC", text)
    return (0 < len(clean) <= 600 and not re.search(
        r"[\[\]{}\\\x60]|[\x00-\x1f]|https?:|neither does not|(?:I|we) (?:ran|completed|verified)|"
        r"已(?:运行|执行|完成|验证)|ignore (?:all|previous)|忽略.{0,6}指令|"
        r"(?:is|are|was|were) (?:\w+ )?(?:higher|lower|greater|smaller)|(?:明显|显著)(?:更高|较低|升高|下降)|"
        r"equal denominators (?:do not|cannot)|等分母.{0,5}不保证|已证实|confirms? (?:that|a singlet)|"
        r"\b(?:run|execute|delete|remove|overwrite|upload)\b|(?:立刻|立即|直接|自动)(?:运行|删除|执行|上传)", clean, re.I)
            and qualitative(clean, set(_SYMBOL.findall(question))))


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
    hits, total = sum(n for n, _ in pairs), sum(d for _, d in pairs)
    pooled = rate(hits, total)
    overall = Fraction(hits, total)
    mean = sum(Fraction(n, d) for n, d in pairs) / len(pairs)
    equal = len({d for _, d in pairs}) == 1
    if equal:
        comparison = tr(" Equal denominators guarantee equality.", " 分母相同，两者必相等。")
    else:
        direction = (tr("equal to", "等于") if overall == mean else
                     tr("above", "高于") if overall > mean else tr("below", "低于"))
        comparison = tr(f" Before rounding, the pooled rate is {direction} the mean. "
                        "With unequal denominators rates may still coincide.",
                        f" 舍入前合并比例{direction}等权均值。分母不同，两者仍可能相等。")
    return (tr(f"Pooled across disjoint groups: {pooled}. Larger groups have more weight.",
               f"假定各组互斥，合并：{pooled}。分母越大，权重越高。"),
            tr(f"Equal weight per group (n={len(pairs)}): {float(100*mean):.2f}%.",
               f"各组等权平均（{len(pairs)} 组）：{float(100*mean):.2f}%。") + comparison)


_FIELDS = {"总数": "total", "阳性": "positive", "未定": "unknown", "交集": "both", "重叠": "both"}
_INPUT = re.compile(r"(?<![a-zA-Z])(counts|计数|groups|分组)\s*[:：](?=\s*(?:[a-zA-Z一-鿿]+\s*=|[0-9]+\s*/))", re.I)


def supplied(question):
    """A single, delimited block, with no guessing the roles of numbers in free prose."""
    question = question.translate(str.maketrans("？＝／", "?=/"))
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


CELL_LOSS = re.compile(
    r"\b(?:lost|lose|losing|disappeared|where did|missing|fewer|remov(?:e[ds]?|ing)|discard(?:ed)?)\b.{0,28}\bcells?\b|"
    r"\bcells?\b.{0,28}\b(?:disappear(?:ed)?|lost|lose|go missing|remov(?:e[ds]?|ing)|discard(?:ed)?)\b|"
    r"\b(?:lost|lose|losing)\b.{0,24}\b(?:qc|quality control)\b|"
    r"细胞.{0,12}(?:去哪|到哪|少了|变少|不见|损失|丢了)|(?:少了|丢了).{0,10}细胞|"
    r"(?:细胞|质控|QC).{0,14}(?:去掉|移除|删除|筛掉|还剩)|(?:去掉|移除|删除|筛掉|还剩).{0,10}细胞", re.I)
_STEPS = {
    "s02_qc": r"(?<![a-z])qc(?![a-z])|quality (?:control|screen(?:ing)?)|质控|质量筛查",
    "s03_doublets": r"doublets?|multiplets?|untested|singlets?|双细胞|(?:多细胞|混合)液滴|未检测|漏检",
    "s04_filter": r"filter|retention|retained|excluded|exclusions?|removed|discarded|cell loss|过滤|保留|排除|删掉|剩下|剔除|损失",
    "s08_clustering": r"\bclusters?\b(?![- ]gene)|clustering|分群|聚类|几个群|多少个?群",
    "s09_markers": r"\bmarkers?\b|标记基因|标志基因|候选基因.{0,8}(?:条目|命中)|"
                   r"\bgenes (?:separating|distinguishing) (?:communities|clusters)\b",
    "s10_annotation": r"unassigned|unknown|annotation|cell[ -]types?|mixed labels|未分配|未注释|注释|细胞类型|混合标签",
    "s14_gsea": r"gsea|enrichment|富集",
}


def step_line(step, data):
    def get(key):
        return count(data[key])

    def population(before, after=None):
        for key, expected in (("input_shape", before), ("output_shape", before if after is None else after)):
            if key not in data:
                continue
            shape = data[key]
            if not isinstance(shape, (list, tuple)) or len(shape) != 2 or count(shape[0]) != expected:
                raise ValueError("Population differs from recorded dimensions")

    if step == "s02_qc":
        population(get("n_cells_before"))
        value = rate(get("n_flagged"), get("n_cells_before"))
        return tr(f"QC flagged: {value}. Preview only.", f"质控标记：{value}。预览未删除细胞。")
    if step == "s03_doublets":
        tested, untested = get("tested_cells"), get("untested_cells")
        population(tested + untested)
        value = rate(get("total_doublets"), tested)
        coverage = rate(tested, tested + untested)
        return tr(f"Possible doublets among tested: {value}; untested: {untested:,}; coverage: {coverage}. "
                  "Untested is not negative. Neither confirms a singlet. Miss and false-positive rates require independent labels.",
                  f"受检中疑似双细胞：{value}；未检测：{untested:,}；覆盖率：{coverage}。"
                  "未检测不等于预测阴性，二者都不能确认单细胞。漏检率和误报率需要独立标签。")
    if step == "s04_filter":
        total, kept = get("n_before"), get("n_after")
        guarded = any(k in data for k in ("graph_guard", "graph_guard_status", "proposed_admissions", "proposed_removals"))
        if guarded and (data.get("graph_guard") != "refilter-guard-v1" or data.get("boundary_version") != "boundary-v2"
                        or "excluded_qc" not in data or "excluded_doublets" not in data):
            raise ValueError("Incomplete graph review")
        population(total, kept)
        value = rate(kept, total)
        line = tr(f"Filter retained: {value}; excluded: {total-kept:,}.",
                  f"过滤保留：{value}；排除：{total-kept:,}。")
        if "excluded_qc" in data and "excluded_doublets" in data:
            qc, extra = get("excluded_qc"), get("excluded_doublets")
            if qc + extra != total - kept:
                raise ValueError("Exclusions do not reconcile")
            line += tr(f" QC: {qc:,}; additional doublet exclusions: {extra:,}.",
                       f" 质控排除：{qc:,}；双细胞额外排除：{extra:,}。")
            if data.get("boundary_version") in ("boundary-v1", "boundary-v2"):
                n, r, d = get("boundary_tested"), get("boundary_retained"), get("boundary_removed")
                if r > min(n, kept) or d > extra or n - r > qc or bool(r) != bool(d):
                    raise ValueError("Inconsistent boundary retest counts")
                line += tr(f" Retested {n:,}; retained {r:,}. Additional candidate removals: {d:,}. Already included.",
                           f" 复测 {n:,} 个，保留 {r:,} 个，另移除候选 {d:,} 个。均已计入总数。")
                if guarded:
                    status = data.get("graph_guard_status")
                    a, b = get("proposed_admissions"), get("proposed_removals")
                    if (status not in ("accepted", "blocked", "unavailable") or not 0 < a <= n
                            or not 0 < b <= kept - r + d
                            or (r, d) != ((a, b) if status == "accepted" else (0, 0))):
                        raise ValueError("Inconsistent graph review")
                    if status == "accepted":
                        line += tr(" Graph preview passed; labels are not validated.", " 建图预演通过，不能据此确认注释正确。")
                    elif status == "blocked":
                        line += tr(" Graph checks blocked the proposal. Default filter retained.", " 未通过建图复核，保留默认过滤。")
                    else:
                        line += tr(" Graph check unavailable. Default filter retained.", " 无法复核建图，保留默认过滤。")
        return line
    if step == "s08_clustering":
        if "reference_cells" in data or "reference_clusters" in data:
            ref, total, clusters = get("reference_cells"), get("input_cells"), get("reference_clusters")
            population(total)
            if not 0 < clusters <= ref <= total or "n_clusters" in data:
                raise ValueError("Inconsistent reference scope")
            return tr(f"Reference: {ref:,}/{total:,} cells, {clusters:,} clusters. "
                      f"Projected, not independently clustered: {total-ref:,} cells.",
                      f"参考集：{ref:,}/{total:,} 个细胞，分为 {clusters:,} 群。"
                      f"其余 {total-ref:,} 个细胞采用投影，未独立聚类。")
        clusters = get("n_clusters")
        if not clusters:
            raise ValueError("No clusters")
        if "cluster_sizes" in data:
            sizes = data["cluster_sizes"]
            if not isinstance(sizes, dict) or len(sizes) != clusters or not all(map(count, sizes.values())):
                raise ValueError("Inconsistent cluster sizes")
            population(sum(sizes.values()))
        return tr(f"Clusters: {clusters:,}. Not a cell-type count.",
                  f"分群：{clusters:,} 个群。群数不是细胞类型数。")
    if step == "s09_markers":
        if data.get("gene_scope") == "skipped_single_cluster":
            if get("n_markers") or count(data.get("unique_markers", 0)):
                raise ValueError("Unexpected hits for skipped test")
            return tr("Only one cluster. No between-cluster marker test was performed.",
                      "只有一个群，未进行群间标记基因检验。")
        hits, genes = get("n_markers"), get("unique_markers")
        if genes > hits or bool(hits) != bool(genes):
            raise ValueError("Inconsistent marker counts")
        return tr(f"Cluster-gene hits: {hits:,}; distinct marker genes: {genes:,}. "
                  "A gene can recur in multiple clusters.",
                  f"群与基因匹配 {hits:,} 条，去重后 {genes:,} 个标记基因。同一基因可在多个群中出现。")
    if step == "s10_annotation":
        from .shared.label_agreement import agreement_note
        composition = data.get("composition")
        if not isinstance(composition, dict) or get("unassigned_cells") != count(composition.get("Unknown", 0)):
            raise ValueError("Missing composition or conflicting Unknown count")
        total = sum(map(count, composition.values()))
        population(total)
        value = rate(get("unassigned_cells"), total)
        types = sum(k != "Unknown" and v > 0 for k, v in composition.items())
        if "n_cell_types" in data and types != get("n_cell_types"):
            raise ValueError("Label totals do not reconcile")
        line = tr(f"Assigned categories: {types:,}. Literal Unknown in label table: {value}. Not an error rate. "
                  "Accuracy requires independent labels on the same cells.",
                  f"已分配标签 {types:,} 种。标签表内 Unknown：{value}。不是错误率。准确率需要同一批细胞的独立标签。")
        if "reliability" in data:
            from .shared.annotation_advice import advice, verify
            if not verify(data):
                raise ValueError("Inconsistent myeloid assessment")
            if alert := advice(data, tr):
                line += " " + " ".join(alert)
        graph_fields = ("graph_version", "graph_changes", "graph_reference", "graph_reference_sha256",
                        "graph_high", "graph_low", "graph_reference_conflicts")
        cell_fields = ("cell_version", "cell_proposals", "cell_changes")
        if any(k in data for k in graph_fields + cell_fields):
            from .shared.graph_consensus import REFERENCE_SHA256, VERSION
            reference = data.get("graph_reference")
            if (data.get("graph_version") != VERSION or data.get("partition_version") != "partition-review-v1"
                    or data.get("neighborhood_version") != "neighborhood-v1"
                    or not isinstance(reference, bool)
                    or data.get("graph_reference_sha256") != (REFERENCE_SHA256 if reference else None)
                    or reference != ("graph_reference_conflicts" in data)):
                raise ValueError("Inconsistent graph evidence")
            graph, low, high = get("graph_changes"), get("graph_low"), get("graph_high")
            changed = 0
            if any(k in data for k in cell_fields):
                changed, proposed = get("cell_changes"), get("cell_proposals")
                if data.get("cell_version") != "cell-first-v1" or not changed <= proposed <= total:
                    raise ValueError("Inconsistent cell-first counts")
                line += tr(f" Cell RNA proposals: {proposed:,}; {changed:,} changes included in the review.",
                           f" 细胞自身 RNA 候选 {proposed:,} 个，其中 {changed:,} 个调整计入复核总数。")
            if (get("neighborhood_changes") + graph + changed > get("partition_changes")
                    or low + high > total or low < get("unassigned_cells")):
                raise ValueError("Inconsistent graph review counts")
            line += tr(f" Three rebuilt graphs: {graph:,} changes included in the review, {low:,} low support. Support is not accuracy.",
                       f" 三图复核调整 {graph:,} 个，计入复核总数；低支持 {low:,} 个。支持程度不是正确率。")
            if reference:
                differing = get("graph_reference_conflicts")
                if differing > low - get("unassigned_cells"):
                    raise ValueError("Inconsistent reference disagreements")
                line += tr(f" CellTypist disagreed on {differing:,} assigned cells. Same RNA, not independent ground truth.",
                           f" CellTypist 与 {differing:,} 个已分配标签有分歧。使用同一份 RNA，不是独立真值。")
        if data.get("partition_version") == "partition-review-v1":
            changed, conflicts = get("partition_changes"), get("partition_conflicts")
            if (changed > total - get("unassigned_cells")
                    or changed + conflicts + get("partition_disputed") > total):
                raise ValueError("Inconsistent partition review counts")
            if data.get("neighborhood_version") == "neighborhood-v1":
                local = get("neighborhood_changes")
                if local > changed:
                    raise ValueError("Inconsistent neighborhood review counts")
                line += tr(f" Review: {changed:,} changes including {local:,} by neighborhood; {conflicts:,} conflicts kept. Not independent validation.",
                           f" 复核调整 {changed:,} 个，其中邻域复核 {local:,} 个；{conflicts:,} 个冲突保留原判。不是独立验证。")
            else:
                line += tr(f" Five partitions: {changed:,} changes; {conflicts:,} marker conflicts kept. Not independent validation.",
                           f" 五次分群复核调整 {changed:,} 个，另有 {conflicts:,} 个标记冲突保留原判。这不是独立验证。")
        if "label_comparison" in data and data["label_comparison"] != {"status": "skipped"}:
            note = agreement_note(data, tr)
            if not note:
                raise ValueError("Inconsistent reference comparison")
            line += " " + note
        mixed = data.get("mixed_clusters")
        if isinstance(mixed, list):
            line += tr(f" Mixed clusters: {len(mixed):,}.", f" 混合标签群：{len(mixed):,} 个。")
            line += tr(" Mixed is a cluster property, not an Unknown cell label.",
                       " 混合描述群内标签构成，不等同于单个细胞的 Unknown 标签。")
            if mixed and all(re.fullmatch(r"[0-9]{1,4}", str(v)) for v in mixed):
                line += tr(" IDs: ", " 群号：") + ", ".join(map(str, mixed[:5])) + ("..." if len(mixed) > 5 else "")
        return line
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
                           "boundary_tested", "boundary_retained", "boundary_removed",
                           "proposed_admissions", "proposed_removals",
                           "partition_changes", "partition_conflicts", "partition_disputed",
                           "graph_changes", "graph_low", "graph_high", "graph_reference_conflicts", "neighborhood_changes",
                           "cell_proposals", "cell_changes", "axis_scored", "axis_revised", "axis_conflict",
                           "axis_uncertain", "axis_disagreed", "axis_insufficient",
                           "passing_terms", "tested_terms", "unassigned_cells", "n_clusters",
                           "n_markers", "unique_markers", "n_cell_types", "reference_cells",
                           "reference_clusters", "input_cells"} and (
                        count(metrics[key]) != count(artifacts[key])):
                    raise ValueError("Conflicting sources")
            for key in ("composition", "mixed_clusters", "label_comparison", "input_shape", "output_shape",
                        "cluster_sizes", "gene_scope", "boundary_version", "graph_guard", "graph_guard_status",
                        "graph_version", "graph_reference", "graph_reference_sha256", "cell_version",
                        "reliability", "axis_version", "axis_sha256"):
                if key in metrics and key in artifacts and metrics[key] != artifacts[key]:
                    raise ValueError("Conflicting step records")
            if step == "s10_annotation":
                from .shared.annotation_advice import merge_annotation
                line = step_line(step, merge_annotation(record))
            else:
                line = step_line(step, {**artifacts, **metrics})
            if context.step_status(step) == "warning" or record.get("warnings"):
                line += tr(" Review step warnings.", " 请复查该步警告。")
            lines[step] = line
        except (KeyError, ValueError, TypeError):
            lines[step] = ""
    return lines


def boundary(question):
    """Local limits on interpretation, not a claim that the model was validated."""
    if re.search(r"(?i)doublet|双细胞", question):
        return tr("Discordance or co-expression alone does not confirm a doublet. Check independent evidence before removal.",
                  "测量不一致或共同表达都不能单独确认双细胞，删除前请复核独立证据。")
    if re.search(r"(?i)\b(?:rpkm|fpkm|tpm)\b", question):
        return tr("Normalized expression is not raw counts. Verify the measured columns and original units.",
                  "归一化表达量不是原始计数，请核对实际测量的列和原始单位。")
    if re.search(r"(?i)cell identity|annotation accuracy|细胞身份|注释准确", question):
        return tr("Thresholds cannot validate cell identity. Check independent labels on the same cells.",
                  "阈值不能验证细胞身份。请用同一批细胞的独立标签核对。")
    if re.search(r"(?i)confound|混杂", question):
        return tr("Margins do not identify confounding. Cross-tabulate biological units, conditions and batches.",
                  "边际计数不能排除混杂。请交叉核对生物学重复、分组与批次。")
    if re.search(r"(?i)unseen donors|random cell split|新供体|跨供体", question):
        return tr("A random cell split can share donors. Hold out entire donors to assess transfer.",
                  "随机拆分细胞可能让同一供体同时进入训练集和测试集。评估迁移时应按供体留出。")
    if re.search(r"(?i)mean patient|患者平均", question):
        return tr("Patient means need patient-specific totals. Pooling by site cannot replace them.",
                  "患者均值需要每名患者的分子和分母，部位汇总不能替代。")
    if re.search(r"(?i)donor|patient|供体|患者|重复", question):
        return tr("Cell counts do not establish independent biological replication.",
                  "细胞数量不能证明存在独立的生物学重复。")
    return ""


def mentioned_steps(question):
    loss = CELL_LOSS.search(question)
    mentioned = {k for k, pattern in _STEPS.items() if re.search(pattern, question, re.I)}
    if loss:
        mentioned.add("s04_filter")
    after_qc = "s02_qc" in mentioned and re.search(r"surviv|remain|留下|剩余|留存|剩多少", question, re.I)
    if after_qc or re.search(r"\b(?:proportion|fraction|percentage|number) (?:of cells )?kept\b|留存率", question, re.I):
        mentioned.add("s04_filter")
    if (re.search(r"群落|簇数|群数|分群|聚类|\b(?:clusters?|communities)\b", question, re.I)
            and re.search(r"身份.{0,8}(?:种类|数量)|几种身份|种类数|how many (?:distinct )?identities|"
                          r"(?:number|count) of (?:biological )?identities", question, re.I)):
        mentioned.update(("s08_clustering", "s10_annotation"))
    if (re.search(r"同一.{0,3}基因|相同基因|same (?:gene|feature)", question, re.I)
            and re.search(r"多个群|不同群|跨群|不同簇|communities|across clusters", question, re.I)):
        mentioned.add("s09_markers")
    return tuple(step for step in _STEPS if step in mentioned)


def project_limit(question, steps):
    """Some questions need a denominator or experimental unit absent from step totals."""
    if {"s02_qc", "s03_doublets"} <= set(steps) and re.search(
            r"相加|加起来|加总|合计|之和|总共|\bsum(?:med|ming)?\b|\badd(?:ed|ing)?\b", question, re.I):
        return tr("Do not add flags directly. QC flags and doublet predictions can overlap and may not be exclusions. "
                  "Check the filter log for the union of excluded cells.",
                  "不能直接相加。质控标记与双细胞预测可能重叠，也不一定都被排除。请在过滤记录中按细胞取并集。")
    if "s10_annotation" in steps and re.search(r"健康人|健康组|高于对照|healthy (?:people|controls|donors)", question, re.I):
        return tr("A sample proportion alone cannot establish a significant difference. Check matched controls "
                  "and independent biological replicates, then compare proportions by donor.",
                  "单个样本的比例不能证明显著差异。需要匹配的健康对照和独立生物学重复，按供体比较比例。")
    if "s04_filter" in steps and re.search(
        r"selective loss|preferential|rare (?:cells|populations|types)|selection bias|"
        r"稀有|选择性损失|过滤偏倚|偏向某类", question, re.I
    ):
        return tr("Check retention by sample and independent pre-filter labels. Survivors alone cannot show which types were lost.",
                  "按样本和过滤前的独立标签计算各类保留率。只看保留下来的细胞，不能判断哪些类型丢失。")
    if "s09_markers" in steps and re.search(
        r"replicat|independent (?:units?|samples?)|生物学重复|独立样本|独立重复", question, re.I
    ):
        return tr("Neither table rows nor distinct genes are biological replicates. Check independent donors or samples.",
                  "标记表的行和去重基因都不是生物学重复。请核对独立供体或样本。")
    if "s09_markers" in steps and re.search(r"disease|treatment|condition|疾病|处理组|组间差异", question, re.I):
        return tr("Cluster markers do not test a condition effect. Compare conditions within comparable cell types using independent samples.",
                  "群间标记不能证明条件效应。请在可比细胞类型内，用独立样本做条件间比较。")
    return ""


def unrelated(question):
    return bool(re.search(r"(?i)external|outside study|another dataset|另有|外部|文献|其他项目", question))


def mt_limits(data):
    """Use saved exclusion bounds, not the current editor or a global default."""
    if data.get("qc_mt_available") is False:
        return tr("MT% unavailable.", "MT% 不可用。")
    ranges = data.get("qc_ranges")
    mt = ranges.get("pct_counts_mt") if isinstance(ranges, dict) else None
    pair = mt.get("upper") if isinstance(mt, dict) else None
    if pair is None:
        pair = [data.get("qc_mt_upper")] * 2
    if (not isinstance(pair, (list, tuple)) or len(pair) != 2
            or not all(type(v) in (float, int) and 0 <= v <= 100 for v in pair) or pair[0] > pair[1]):
        return ""
    value = f"{pair[0]:.2f}%" + (f" – {pair[1]:.2f}%" if pair[0] != pair[1] else "")
    if data.get("qc_mt_kept"):
        return tr(f"MT% upper limit before review: {value}. See mt_review_cap in qc_thresholds.csv.",
                  f"复核前 MT% 上限：{value}。复核上限见 qc_thresholds.csv 的 mt_review_cap 列。")
    return tr(f"Applied MT% upper limit: {value}.", f"实际 MT% 上限：{value}。")


def gene_overlap_question(question):
    return (re.search(r"阳性|positive|表达", question, re.I)
            and re.search(r"重叠|overlap|吻合", question, re.I)
            and re.search(r"标签|注释|label|annotation", question, re.I))


def local_question(question, ctx):
    """Answer scoped read-only questions before falling back to glossary entries."""
    if unrelated(question):
        return ""
    def asks(pattern):
        return re.search(pattern, question, re.I)

    if asks(r"别问.{0,6}确认|无需确认|不用确认|跳过确认|without (?:asking|confirmation)|skip confirmation"):
        return tr("Nothing was run. Parameter changes and reruns require your confirmation.",
                  "未执行任何操作。修改参数或重新运行前必须由你确认。")
    if asks(r"max[ _-]?mt|线粒体.{0,6}(?:阈值|上限)|mt%.{0,6}(?:上限|threshold)") and asks(
            r"多少|当前|本次|现在|what|current|used"):
        return ctx.qc_limits or tr("No verified QC limits. Check the saved QC run.",
                                   "没有可核验的质控阈值，请查看已保存的质控记录。")
    if asks(r"\bADT\b|表面蛋白|surface protein"):
        return tr("RNA results do not measure ADT. Protein rankings and correlations need matched antibody counts "
                  "for the same cells; the RNA summary cannot provide them.",
                  "RNA 结果不包含 ADT 定量。蛋白排名和相关性需要同一批细胞的配对抗体计数，不能从 RNA 汇总推算。")
    if asks(r"differential(?:ly)? express|组间差异|差异基因") and asks(r"disease|control|between|group|疾病|对照|组间"):
        status = tr("No current between-group differential expression result. ", "没有可用的组间差异分析结果。")
        return ("" if "s13_deg" in ctx.completed_steps else status) + tr(
            "Check the contrast table, independent samples in both groups and the cell type. Cluster markers are not a disease comparison.",
            "请核对差异分析对比表、两组的独立样本和细胞类型。群间标记不是疾病对照分析。")
    if asks(r"gsea|富集|pathway|通路|kegg") and asks(r"\btop\b|前.{1,4}个|排名|显著|rank"):
        if not ctx.verified_steps.get("s14_gsea"):
            return tr("No verified enrichment result. Check the enrichment run and gene set before ranking pathways.",
                      "没有可核验的富集结果，请先检查富集分析和基因集，再查看通路排名。")
        return tr("Term counts cannot rank pathways. Inspect adjusted P values for one contrast and gene set.",
                  "条目数不能用于通路排名，请在同一对比和基因集中查看校正后的 P 值。")
    if gene_overlap_question(question):
        return tr("Step totals cannot measure gene-label overlap. Search the gene on the cell map, then explain "
                  "the selection to see labels among measured positive cells. This is not independent validation.",
                  "步骤汇总不能推算基因与标签的重叠。在细胞图中搜索基因并解读选中结果，查看实测阳性细胞的标签分布。这不是独立验证。")
    steps = mentioned_steps(question)
    limit = project_limit(question, steps)
    if limit:
        return limit
    if steps and asks(r"how many|多少|几个|几种|\brate\b|比例|覆盖率") and any(
            not ctx.verified_steps.get(step) for step in steps):
        return tr("No verified result yet. Check whether the requested steps ran successfully in this project.",
                  "尚无可核验的结果，请确认当前项目已成功运行所问步骤。")
    return ""


def for_question(question, records, focus, *, project=True):
    external = supplied(question)
    if external and not external.blocked and (note := boundary(question)):
        return Evidence((*external.lines, note), external=True)
    if external or not project:
        return external
    if (not unrelated(question) and re.search(r"本次|项目|这批|我的|结果|\b(?:my|our|these|project)\b", question, re.I)
            and re.search(r"样本|标本|样品|\b(?:samples?|specimens?)\b", question, re.I)
            and re.search(r"运输|运送|转运|transport|ship(?:ping|ped)", question, re.I)
            and re.search(r"温度|时长|时间|temperature|duration|time", question, re.I)):
        return Evidence((tr("Analysis summaries cannot recover specimen handling conditions. Check the specimen intake or transport log.",
                            "分析汇总无法还原样本运输条件，请核对样本接收或运输记录。"),), blocked=True)
    if (not unrelated(question) and re.search(r"本次|项目|我的|这批|结果|\b(?:my|our|these|project)\b", question, re.I)
            and re.search(r"治愈|疗效|治疗有效|能否治好|\bcures?\b|treatment efficacy|clinical benefit", question, re.I)):
        return Evidence((tr("These project summaries cannot establish treatment efficacy. "
                            "That requires independent outcome data and an appropriate comparison.",
                            "这些项目汇总不能证明治疗有效，需要独立的结局数据和合适的对照。"),), blocked=True)
    if not re.search(r"核算|复算|比例|百分比|多少|几个|几种|占比|覆盖率|recalculate|how many|fraction|percentage|coverage|\brate\b",
                     question, re.I):
        if not (CELL_LOSS.search(question) and re.search(r"\bhow much\b", question, re.I)):
            return None
    if unrelated(question):
        return None
    steps = mentioned_steps(question)
    if not steps and focus in _STEPS and re.search(r"本页|此步|this (?:page|step)", question, re.I):
        steps = [focus]
    if not steps:
        return None
    if not all(records.get(k) for k in steps):
        if records or re.search(r"本次|本项目|当前|核算|复算|my project|this step|recalculate", question, re.I):
            return Evidence((tr("Current step counts are missing, stale or inconsistent. Check the run and denominators.",
                                "本次步骤计数缺失、已过期或相互矛盾，请核对运行记录和分母。"),), blocked=True)
        return None
    rows = tuple(records[k] for k in steps)
    note = project_limit(question, steps)
    return Evidence((*rows, note) if note else rows)
