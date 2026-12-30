# Research evidence / 科研证据核验

## Ask for a calculation

In desktop chat, ask “What fraction was flagged by QC?” or “How many cells
were filtered?” The assistant looks for current step records, not a number
in a previous reply. It checks counts and their denominators, not the raw
measurement process. Supported summaries are QC preview, doublet calls and
coverage, filter retention, literal Unknown in the annotation composition,
and enrichment hits per tested term across successful comparisons. A missing
or superseded record cannot support a result. Warning flags require review.

For external counts use one block ending in a semicolon. Do not use thousands
separators. Integers only, up to 12 digits. Each fraction is part / total.

- `Counts: total=100,A=40,B=30,both=10; how many meet either criterion?`
  Same population, overlapping subsets. Change the intersection to `?` or
  omit it for tight bounds. A zero intersection is **known** disjointness.
- `Counts: total=100,positive=20,unknown=10; compare denominators`
  Positives exclude unresolved cases. Bounds assume resolved labels hold;
  omit unknown for a simple proportion.
- `Groups: 1/2,1/6; compare pooled and group-balanced rates`
  Two to 32 non-overlapping groups with positive denominators. Pooled: 25%;
  equal group weights: 33.33%. Groups need not be independent donors.

The app computes these locally. Prefix a supported question with `/ask` for a
read-only model explanation. The app supplies the local rows alongside your
question and software instructions; no full project summary or conversation
history accompanies these turns. The model cannot change the calculation.
External inputs are **not** authenticated. These rates are descriptive,
not estimates of annotation accuracy, statistical significance or causation.

References such as [E1] are local rows, not paper citations. They expire after
the turn. The checker rejects unknown references and screens for numeric
claims, including common number words. It may show a labeled contiguous caveat
instead of the whole reply. It cannot verify entailment, every spelling of a
number, or free-text scientific claims. Review excerpts in context; withheld
text is not a failed analysis. Other questions use the normal [assistant
routing](ASSISTANT_RELIABILITY.md); arbitrary prose, files, and the standalone
analysis module are **not** covered. Never put sensitive data in a question.

## 中文用法

聊天框可直接问“质控标记比例是多少？”“过滤后保留多少？”或“双细胞检测覆盖率是多少？”。
软件按各步骤自己的运行记录计算，不套用当前剩余细胞数；还支持标签组成表内的 Unknown
和富集达标条目占比。步骤有警告需复查，失败、过期或计数矛盾的记录不能用作证据。

外部汇总每次只输入一组，分号结束，不用千位分隔符，计数为最多 12 位的非负整数：

- `计数：总数=100，A=40，B=30，交集=10；多少满足任一条件？` 两项必须在同一总体测量。交集未知填问号，不要填零。
- `计数：总数=100，阳性=20，未定=10；未定会怎样影响比例？` 阳性不包含未定；范围假定已定标签正确。简单比例可省略未定。
- `分组：1/2，1/6；比较合并和等权比例` 各组互斥，分母大于零，支持 2 至 32 组。不能把任意分组视为独立供体。

以上默认本机复算。加“问模型：”可让已配置的模型只读解释，发送本题、软件说明与本地计算，
不附带历史对话或常规项目摘要。外部计数本身未经核实。[E1] 等指本轮计算行，不是文献引用。
模型解释可能被隐藏或只展示标明来源的连续节选。核验不保证文字推理、所有数字写法和
生物学结论正确。普通自由问答与独立分析模块不受此机制全面保护。请勿输入敏感信息。

## Paired evaluation / 配对盲测

Four studies held out from the preceding assistant suites. Public studies may
have appeared in model training or other software tests. This is a read-only
assistant evaluation, not a new biological validation, execution benchmark,
or comparison of clinical performance.

| Anonymous task | Public source | Inputs actually used |
| --- | --- | --- |
| C1-C4 | [Cord blood CITE-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100866) | 8,617 aligned RNA and antibody columns; thresholds are illustrative |
| T1-T4 | [Head and neck cancer](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103322) | 5,902 profiles, source label and site/processing flags |
| I1-I4 | [Human islet diabetes study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81608) | 1,600 RPKM columns, not a presumed match to the reported 1,492 cells |
| P1-P4 | [Human pancreatic inDrop](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) | 8,569 published labels across four donors, not ground truth |

Place the five original supplementary files named in
[evidence_inputs.py](../scripts/evidence_inputs.py) outside the checkout.
Use a full development environment. The script checks file and question hashes.
It does not download data. The default only validates paired request bodies
with mock responses. CI uses synthetic fixtures only for this suite.

```sh
python scripts/evaluate_transfer.py --evidence --inputs "$INPUTS" --output "$OUTPUT"
```

Only an explicit `--live` requests a paid run. One connection check and
16 fresh questions with and without evidence per provider, up to 66 total
attempts for this session. Keep the same private output directory; a new
directory starts a new budget. Never publish audit files, keys or replies.
Use the original commit for the original prompt. Score A/B in `live/blind.json`
before viewing the per-question assignment in `live/audit.json`. The arm is
visible, model labels are randomized per question, and writing style may leak
identity. This is not double blind. Check numerical roles, reasoning and
unsupported claims, not just final values. Separate raw candidates, what was
actually shown and local fallback. Do not grade redaction as correct reasoning.

At `4b4ffe5`, DeepSeek Flash and Kimi K3.2 Flash each returned 33 HTTP successes.
A single masked review of the control answers accepted 6/16 and 15/16 respectively.
With local rows, 32/32 calculation displays agreed with independent column and
set checks (16 unique tasks, **not** 32 independent datasets). Of 32 model
interpretations only six were displayed by that build; one included a false
arithmetic statement written in words. Do not infer improved model reasoning.
Subsequent **offline replay**, not a fresh model run, retained three full
explanations and seven labeled excerpts, withholding 22. New prompts and
unseen cases still need prospective evaluation.

本次 16 道题同题对照，模型身份逐题打乱，评审能看到是否启用核验。对照组完整通过数
分别为 6/16 和 15/16。本机复算 16 题均与独立核对一致，但不等于模型答对。
首版只展示 6/32 段解释，其中一段仍有英文数词表述的算术错误。改进后离线回放保留
3 段完整解释、7 段节选，其余 22 段隐藏。这不是新的在线盲测，不能据此声称推理能力提高。
