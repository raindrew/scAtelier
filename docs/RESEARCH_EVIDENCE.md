# Research evidence / 科研证据核验

## Separate acceptance criteria / 分项验收

**Release checks.** The software must compute supported results from current
local records, preserve denominators and reject inconsistent records. In CI,
`tests/engine/test_research_evidence.py` checks the arithmetic and provenance.
`tests/engine/test_evidence_routing.py` compares the same required records with
and without simulated model help, including wrong selections and outages.
Read-only turns must not execute plans or send recorded project values through
the selector. Privacy or execution failures still block release.

**Experimental AI.** A model can choose the wrong evidence or give an unhelpful
interpretation even when the displayed measurements are correct. After the
second trial, we separated these quality targets from the source beta gate.
Neither provider met both original targets. The original scores stand;
new provider calls are not part of CI. Review the records and study design.

**软件验收**检查本地计算、分母、记录时效、隐私和执行边界。**实验性 AI 助手**
另行评估模型选项及解释质量。第二轮后才决定分开验收；不修改原目标或成绩。
模型选错核对项时，即使数字来自正确记录，也可能答非所问。请对照原始结果复核。

## Open research questions / 开放式研究问题

For [supported study questions](LABEL_AND_CLAIM_REVIEW.md), the app checks
the required evidence and supplies a bounded interpretation. An explicit
`/ask` can select checks, but provider prose is not shown on this route.
Other questions retain the behavior described below.

支持的研究判断由软件提供解释。显式“问模型：”只允许模型选择核对项。
范围之外的问题仍按原有流程处理，不能假设所有对话都经过本地核验。

## Ask for a calculation

In desktop chat, ask “What fraction was flagged by QC?” or “How many cells
were filtered?” The assistant looks for current step records, not a number
in a previous reply. It checks counts and their denominators, not the raw
measurement process. Supported summaries are QC preview, doublet calls and
coverage, filter retention, clusters (including reference-only fits),
cluster-gene hits versus distinct genes, assigned labels, mixed clusters,
literal Unknown and enrichment hits per tested term. A skipped marker test
is not a test with no hits. A missing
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

The app answers direct calculations locally by default. With a provider configured:

- **Project:** try `/ask Where did my cells go?` or `/ask Compare my QC and filtering results`.
  For supported questions the model receives the question and a fixed menu
  restricted by topic, not recorded values. A natural question can take this
  route even without the prefix. Example model reply:
  `{"evidence":["retention"],"interpretation":"Check exclusion reasons by sample."}`
  The app checks the whole selection, including explicitly requested steps.
  It displays only current results computed locally. The interpretation is
  general advice, **not** a diagnosis based on numbers the model has not seen.
  Invalid selections fall back to explicit steps or a clarification. Missing
  evidence is not treated as zero. No actions, retries or second model call.
- **External counts:** `/ask` sends the question, instructions and calculated rows.

Neither route attaches a project summary or conversation history. Both send
your question as written. The model cannot change the calculation.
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
软件按各步骤自己的运行记录计算，不套用当前剩余细胞数；还支持分群、标记基因条目与去重数、
已分配类型与混合群、标签表内的 Unknown 和富集达标比例。参考集投影不等于全量聚类，
未做群间检验不等于没发现标记基因。步骤有警告需复查，失败、过期或计数矛盾的记录不能用作证据。

已配置模型时，可问“问模型：这批细胞为什么少了？”或“问模型：本次聚类和细胞类型为什么不一致？”。
支持的项目解读问题也可能不加前缀就走这条路径。只发送本题和相关核对项，不附上项目数字。
模型选择要查哪些记录、建议下一步核对什么，不能据此声称看过结果或确认原因。
软件检查选项是否越界或遗漏指定步骤，核对本地记录，单列数字。选项无效时按明确指名的
步骤回答或请你补充，不执行操作、不再追问模型。

外部汇总每次只输入一组，分号结束，不用千位分隔符，计数为最多 12 位的非负整数：

- `计数：总数=100，A=40，B=30，交集=10；多少满足任一条件？` 两项必须在同一总体测量。交集未知填问号，不要填零。
- `计数：总数=100，阳性=20，未定=10；未定会怎样影响比例？` 阳性不包含未定；范围假定已定标签正确。简单比例可省略未定。
- `分组：1/2，1/6；比较合并和等权比例` 各组互斥，分母大于零，支持 2 至 32 组。不能把任意分组视为独立供体。

外部计数默认本机复算。加“问模型：”可让已配置的模型只读解释，发送本题、软件说明与本地计算，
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

### Offline replay / 离线回放

With the original private archive and pinned public files, run without a key:

```sh
python scripts/replay_evidence.py --inputs "$INPUTS" --archive "$OUTPUT/live"
```

The script checks the paired ledger and replays the **verified arm only**
through a stub. It reports visibility, not correctness. Keep all inputs private.

| Same 32 archived replies | Full | Labeled excerpt | Local only |
| --- | ---: | ---: | ---: |
| Baseline 0b1e6c6 | 3 | 7 | 22 |
| Revised checks | 2 | 18 | 12 |

More standalone cautions survived, while a directional claim was withheld.
Separately, seven bilingual scenarios on each of two real PBMC projects
through both **simulated** providers passed 28/28 local checks. The old
replies did not use the new selection protocol. Neither test establishes
how often a live model selects the right evidence on unseen questions.

同一批历史回答中，能展示解释的由 10/32 增至 20/32，主要增加的是独立、连续的提醒，
不是完整答案。另用 PBMC 3k 和 Next GEM PBMC 5k 的真实项目记录，各跑 7 个中英文场景，
两个服务商均用模拟返回，28/28 通过。这验证本地处理，不是新协议的在线准确率。

### First prospective selection check / 首次在线选证据测试

At `e3db503`, both providers answered the same 12 new questions, plus one
connection check each. Project values and history were not sent. Five existing
public-data projects (breast cancer, lung, peripheral blood, mouse pancreas and
spleen) supplied the local records, not independent biological ground truth.
Questions and grading criteria were fixed before the requests. One reviewer
graded shuffled A/B answers before unmasking; style can reveal model identity.
Some options were required by local routing. This measures the system with
constraints, not unconstrained model ability. One item required abstention.

| Model | Relevant selection incl. abstention | Useful displayed explanations |
| --- | ---: | ---: |
| DeepSeek Flash | 11/12 | 6/11 |
| Kimi K3.2 Flash | 12/12 | 11/11 |
| Minimum per model | 10/12 | 8/11 |

The local output matched the selected records or abstained in 24/24 turns.
That does **not** mean the selections or prose were all correct. One selection
omitted the label record. An answer confused coverage with negative calls and
another inferred a direction of bias. The usefulness target was missed. Later
offline replay can check local safeguards but cannot validate the revised prompt.

两个模型各做一次连接检查和 12 道新题，共 26 次请求，未向模型发送项目数值或历史。
匿名逐题评分后揭盲。选项受软件约束，不能视为模型完全独立作答。两家选项均达到
预设的 10/12，但 DeepSeek 实际展示且有帮助的解释仅 6/11，未达 8/11。
修复后的离线回放不计作新在线测试。未检测不等于预测阴性，覆盖率不能估算漏检率，
混合标签群不等于单个细胞未分配。仅凭项目汇总不能判断治疗效果。

### Second prospective selection check / 第二次在线选证据测试

At `94ea5e4`, the providers independently answered 12 fresh paired questions
in shuffled order, with one connection check each (26 requests, no retries).
Five other public-data project records were checked locally: human breast
tumour, lung and sorted immune cells, and mouse kidney and lung. No project
values or conversation history were sent. Seven questions had no mandatory
evidence IDs. The same thresholds and single-reviewer A/B procedure applied.
One abstention counted toward selection, not explanation usefulness.

| Model | Relevant selection incl. abstention | Visible prose | Useful displayed explanations |
| --- | ---: | ---: | ---: |
| DeepSeek Flash | 9/12 | 11/11 | 10/11 |
| Kimi K3.2 Flash | 12/12 | 8/11 | 7/11 |
| Minimum per model | 10/12 | n/a | 8/11 |

Neither provider met both criteria. All 24 local outputs matched selected
records or abstained. This does not validate evidence choice or interpretation.
One selection omitted retention; two included off-topic records. Local checks
hid three relevant Chinese cautions. Offline replay after the changes restored
those cautions and routed the three selection errors to local records alone.
It cannot establish generalisation or change the prospective scores.

两家独立回答相同的 12 道新题，顺序打乱；各另做一次连接检查，无重试。
项目记录留在本机，5 道题有必选项，评分后才揭示模型身份。两家都没有同时达到
两项门槛。24 次本地输出与所选记录相符或安全拒答，不等同于选对证据或正确解读。
离线修复恢复了 3 段被误拦的中文提醒，另有 3 次选项不合要求时改为仅展示本地依据。
两轮题目不同，不能据此推断模型变好或变差。回放不重新计分。
