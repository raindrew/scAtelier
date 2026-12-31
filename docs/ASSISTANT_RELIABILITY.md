# Assistant: From Question To Verified Action

## Choose the route

The desktop uses one local router, an optional model and the standard analysis
workers. It does not run an autonomous agent in the background.

| Request | What happens |
| --- | --- |
| Open the assistant, or finish a step with the panel open | One local finding, caution and suggested check when enough linked results exist. No model request. |
| `/overview` or 综合解读 | Local cross-step evidence, without a new analysis. |
| `/ask Where did my cells go?` or 问模型：这批细胞为什么少了？ | [Read-only evidence selection](RESEARCH_EVIDENCE.md). The model can request relevant checks. Only the app supplies project figures. |
| `/explain` or 解释结果 | The current step, or a review on Home. A highlighted gene is interpreted locally. |
| `/ask Why might groups differ?` or 问模型：有哪些替代解释？ | Read-only model response. No skills or plans. Offline mode cannot do this. |
| Run QC | A simple command can produce a local plan without a key. |
| Run QC with a fixed minimum of 180 genes | A configured model can propose parameters. Check the method, thresholds and every added prerequisite before confirming. |
| `/help` or 你能做什么 | Built-in help. |

## Connect a model

The normal desktop installation includes the provider libraries. For a minimal
source install, add the `llm` extra in the same environment. On **Home → Settings**,
choose the provider. Leave the model field blank for its displayed default or
enter a model ID supported by the account and endpoint. Use a session-only key
or the environment variable shown in the key field. Ollama needs a running local
server on port 11434 and an installed model, not a cloud key.

**Test connection** makes one small, potentially billable request to return a
fixed project-status action. The action is never executed. No project or chat
history is sent. A successful test checks access and structured output for that
request, not long-context support, interpretation quality or future availability.
For errors check the provider/key, model access and region, quota, then network.
The app does not silently retry or switch providers. See [data handling](../SECURITY.md).

The provider adapters target [OpenAI Chat Completions](https://developers.openai.com/api/reference/resources/chat/subresources/completions/methods/create),
[Anthropic](https://platform.claude.com/docs/en/about-claude/models/overview),
[DeepSeek](https://api-docs.deepseek.com/quick_start/pricing),
[Qwen](https://help.aliyun.com/zh/model-studio/compatibility-of-openai-with-dashscope),
[GLM](https://docs.bigmodel.cn/cn/update/new-releases) and
[Kimi](https://platform.kimi.com/docs/api/chat). Account and model availability vary.

## Evidence boundaries

Compare QC flags with actual exclusions only for matching denominators. Doublet
exclusions beyond QC are not all predicted doublets. Retention bias needs labels
from before filtering; post-filter labels alone cannot establish it. Compare
mixed clusters with multiple markers and independent evidence. Do not count
unassigned cells as a known type. Only link enrichment to a gene comparison
with a matching comparison run ID. Proportions are not gene rankings. Failed
or interrupted steps take priority over downstream narratives.

Gene highlighting uses finite readings only. The label fraction within each
expression group counts all measured cells in that group, including unassigned
cells. For example, 9/10 labeled X among positives does not mean 90% accuracy.
An accuracy audit needs independent cell-type labels paired by cell ID, not
donor IDs or the same markers reused as truth. Check coverage and abstentions,
then per-class precision and recall. Protein gates may only cover a subset.

基因高亮只统计有效读数。每组标签比例的分母包含组内未分配细胞。例如，10 个阳性
细胞中有 9 个标为某类，不等于注释准确率 90%。请按细胞 ID 对齐独立类型标签，
先检查参考覆盖率与未判定数，再分别核对各类精确率和召回率。供体身份、参与注释的
同一组标记均不能当作独立类型真值，蛋白分型也可能只覆盖部分细胞。

In read-only mode, explicit standalone hypotheticals (for example, `/ask Suppose
each condition was sequenced in a different lab...`) omit the project summary
and prior turns from that request. Mention the current project explicitly to
include its context. A design limitation is not a prediction of significance or
of how integration changes the data. Donor identity alone is not cell-type truth.

在只读问答中，以“假设”“假如”等开头、且不引用项目或上文的独立问题，默认不附带
项目汇总及历史对话。需要结合实际结果时，请明确写“结合当前项目”。设计缺陷限制可作
出的推断，不代表必然显著或校正必然消除某个信号；供体身份也不能证明细胞类型。

For [supported counts](RESEARCH_EVIDENCE.md), the app computes and displays the facts
first. It can withhold the model answer or label a contiguous excerpt. Other
turns follow the original behavior below.

对[支持的计数问题](RESEARCH_EVIDENCE.md)，先在本机复算，模型解释可能被隐藏或标明节选。
对支持的项目解读问题，模型只看到本题和可选的核对项。若问题不足以确定该看哪些数据，
助手会请你指明分析步骤。外部计数和普通聊天的发送范围不同，详见[隐私说明](../SECURITY.md)。
以下原文提示机制适用于其他对话。

The chat panel may show a separate local caution for some strong statistical or
identity claims. It uses wording cues, not a second model. It can miss errors or
flag valid text. It does not edit the original answer or certify its accuracy.

聊天面板可能在模型原文下另列本地复核提示。提示只识别部分高风险措辞，可能漏报或
误报，不修改原文、不追加模型请求；没有提示不代表回答已验证。

The input hint uses fixed species, assay and count categories. A count preview
is not proof of raw counts. The confirmation lists global RNA ceilings before
library-specific overrides or adaptive tightening. In manual QC, zero selects
default upper limits (50,000 counts and 8,100 genes). To turn both limits off,
the model must explicitly set `cap_high_rna=false`. Review the values before
confirming, particularly with plate-based read counts. Local checks cover some
explicit integer sums, overlapping sets, pooled fractions and transformed units;
they do not verify general mathematical or scientific reasoning.

在线输入提示只使用固定的物种、测序类型与计数状态类别，预检没有发现问题不等于已证明是
原始计数。确认前请核对全局 RNA 上限，尤其注意板式测序的读数与 UMI 不同。手动质控中
填 0 代表默认上限（50,000 个计数和 8,100 个基因），并非关闭。关闭两项上限需要明确设置
`cap_high_rna=false`。单文库设置和自适应收紧另计。部分整数加减、集合重叠、汇总比例
和表达单位有本地复核提示，不是通用验算器。见[跨研究验收](ASSISTANT_TRANSFER.md)。

## User Experience

The assistant still uses the existing chat panel and confirmation dialog. No new
navigation page or mode is required. A simple request such as "Rerun clustering"
can be handled offline; the requested completed step now actually runs again.

Saved settings are reused. Explicit parameter changes override only the named
settings. Missing prerequisites use their own saved settings, including a decision
to continue without doublet filtering. The confirmation warns about downstream
results that will become outdated. Declining a preview never starts the plan.
During execution, Stop rolls back the uncommitted step at a progress checkpoint
or before saving. Previously committed steps are not rolled back.

Local checks distinguish a saved QC setting from the actual library limits,
mixed clusters from Unknown labels, and tested from untested cells. Local
replies follow the interface language. The model does not see the underlying
records in evidence selection. Its qualitative output is screened, not proven
correct. A rejected interpretation does not invalidate the local calculation.

Only short, explicitly recognized commands use the offline execution shortcut.
Requests containing parameter changes, exclusions or multiple operations are not
reduced to a default run. A configured model receives the complete request; the
offline helper explains that it cannot reliably prepare that plan and runs nothing.
Questions and negative commands are not execution requests. Subcluster requests
no longer accidentally select whole-dataset clustering.

After an AI-driven run, the parameter editor displays the settings actually used.
Completed plans collapse the log area so figures have more room; failures keep the
diagnostics available. The assistant input, Send button and thinking state are
translated in Chinese and English. Plans containing warnings are not displayed as
unqualified successes, and skipped steps never become completed in assistant state.
The Send button reserves enough width for both labels under the real application
style; finished-run screenshots wait for the layout to settle after logs collapse.

## Tool Contract

- A requested completed step is a rerun; only reusable, non-requested prerequisites
  can be omitted. Dependency planning accounts for invalidation by requested reruns.
- Explicit settings for a prerequisite are retained even if it appears later in
  the original model response. Planning does not mutate the actual project.
- Unknown parameter names, empty plans, duplicate requested modules and dependency
  cycles are rejected. They cannot silently turn into a default or zero-step success.
- One model turn can return text or one action. Partial actions, duplicate JSON
  keys, unsupported parameter types and ambiguous plans fail as a unit. A model
  cannot load files via the import step or call another model through s20_llm.
  A reply from an older project revision is not applied to the new revision.
- Every stage checks its current data, required completed steps, parameters and
  packages immediately before running. A skipped prerequisite cannot authorize a
  dependent stage. Data loaded by an earlier stage is checked again at execution.
- Exceptions invalidate stale downstream status. Failure-status write errors are
  logged without hiding the original calculation error or reporting completion.
- The model manual is generated from the same permitted parameters used for
  action validation, including advanced choices and declared numeric ranges.
- Project and branch changes clear the old assistant conversation and interpretation.
  Invalidated results are removed from the current-result summary. On-demand H5AD
  latent representation names are exposed without loading expression.
- Redacted saved credentials are never reused as literal API keys. Confirmation
  text does not display credential values.

The executor still uses the existing project commit/checkpoint mechanism. This is
not arbitrary Python/shell execution, a complete run-history system, or a rollback
mechanism for third-party in-place mutations. Rerunning QC on an already filtered
object cannot recover cells previously removed; reload original counts for that.

## Interpretation And Checks

For the fixed, opt-in PBMC scientific reasoning and execution suite, see
[Assistant evaluation](ASSISTANT_EVALUATION.md). Ordinary tests never require a paid account.

Run `python -m pytest tests/engine/test_assistant_harness.py tests/gui/test_assistant_harness_gui.py`
in a full development environment. These tests intercept model traffic and exercise
the SDK request, provider failures, read-only questions, rejection, cancellation,
real QC execution after confirmation and project reload. They do not use an account.
The [PBMC workflows](../scripts/validate_project_userflow.py) separately check
observed counts, mixed-cluster review and the local path on public data.
