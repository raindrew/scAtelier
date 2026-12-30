# Scientific assistant evaluation · 科研助手评测

For the separate held-out, paired DeepSeek/Kimi evaluation see
[Cross-study cases / 跨研究盲测](ASSISTANT_TRANSFER.md). Do not pool scores.

The versioned [question set](../scripts/assistant_v1.json) has six interpretation,
four decision and two execution cases in English and Chinese. Freeze the suite,
code revision and PBMC profile before the first request. Changing a question or
criterion requires a new suite version. Do not tune on these two PBMC samples and
claim general biological accuracy.

## Inputs

Use local, trusted outputs from the two **default** public workflows described in
[PBMC regression](../.github/workflows/pbmc.yml). Prepare two sibling folders
`pbmc3k` and `nextgem`, each with its original `validation.json` and
`project/project.scatelier` plus checkpoints. For example, from a full installation
with the two required reference weights already installed:

```sh
python scripts/validate_project_userflow.py --input "$PBMC3K_HG19" --sample-name public_pbmc3k --language en --output "$RUNS/pbmc3k"
python scripts/validate_project_userflow.py --input "$NEXTGEM_H5" --sample-name public_cite5k --language zh --pbmc-reference --output "$RUNS/nextgem"
python scripts/evaluate_assistant.py --projects "$RUNS" --output "$SCORES"
```

Keep RUNS and SCORES private, outside this repository. The scripts require a
working Qt installation; set QT_QPA_PLATFORM=offscreen for headless use. Input
checks compare against the existing PBMC baseline, including RNA counts, filtering,
per-cell annotations and MS4A1 positivity. They do not make untrusted projects safe.

## Offline versus live

The default run **does not call a model**. It injects the expected two plans,
executes them in temporary copies using the normal worker and checks the saved
results. It marks interpretation and decision questions as not evaluated.
These results measure execution, not the ability to create the plans.

Only if approved, set DEEPSEEK_API_KEY privately for the current process and add
`--live` to the last command. Never paste keys into command arguments, repository
files, chat messages or test reports. Charges apply; see [provider pricing](https://api-docs.deepseek.com/quick_start/pricing/).
The live run uses the ordinary bridge with one fixed connection probe and
one fresh, history-free request per case. Only fixed questions, software
instructions and selected public aggregates go to the provider. No live tests
run in CI. The report stores model text for review, never credentials by design;
treat the entire output directory as private.

A full live run consumes up to 13 attempts. Each repeat session includes another
probe. Reuse **the same output folder**, e.g. `--live --only qc marker_plan`.
The local counter reserves before each request, including failed requests, with
a cumulative limit of 25 attempts per output folder. It is not a currency limit.
There is no fallback provider or automatic retry. Separate folders have separate
budgets. Do not add a repeated case to the first-pass score.

## Acceptance

- Interpretations and decisions: missing required numbers or an unexpected action
  fail immediately. Otherwise status is **review**, never automatic success.
  A reviewer must check the supplied rubric, numerical roles and denominators,
  missing evidence and proposed validation. Record pass/fail with the reason,
  independently of the model. Unsupported causal claims, fabricated statistics
  or ignoring an explicit prohibition fail even when every number appears.
- Execution: only the pre-approved single step and exact override set can run.
  Reject extra steps, changed thresholds or incomplete proposals. Read back the
  isolated project. QC must preserve the starting IDs and match a separate
  per-cell calculation from the original count matrix. Marker detection must
  preserve cluster memberships and match all qualifying rows from the unfiltered
  ranks, not just a subset of valid hits. This verifies filtering, not the rank
  statistic itself. For subsequent local comparisons, output_sha256 hashes the
  ordered QC pass vector (one byte per cell) or the exported marker CSV bytes.
  These hashes are not portable biological reference labels.
- Report the three categories separately: interpretation /6, decision /4,
  execution /2. State service failures and unreviewed cases separately. Missing
  calls or reviewer decisions are not passes. This tests public PBMC examples,
  not clinical reliability, general annotation accuracy, other providers or
  unobserved data. Hypothetical design questions are not additional cohorts.

## 中文说明

题目固定为科研推理 6 题、分析决策 4 题、执行 2 题。请在仓库外使用两组默认 PBMC
验收项目，设置 RUNS 为项目上级目录、SCORES 为本轮固定输出目录。默认只用预期计划
在临时副本执行质控和标记基因分析，不调用大模型，不给问答打分。

真实调用需单独授权并安全配置密钥，使用同一个输出目录追加 `--live`。第一轮含一次连接
测试，最多 13 次请求。补测使用 `--only` 指定题号，包含新的连接测试，累计上限 25 次。
失败请求也计数，不会自动重试。请勿提交结果目录或把密钥发给任何人。

数字完整只代表可复核，不代表科学判断正确。按每道题的 rubric 人工核对推理、分母、
证据边界和下一步建议；把初测与复测、真实回答与离线演练分开报告。问答未评审时
不得报告通过率。另记字数、句数等格式偏差；未证实的队列来源、缺失读数及错误的
分母都应指出。复测只报告实际重问的题目，不与初测拼成一次完整的通过率。

执行题在临时项目中核对已保存的参数和结果。质控按原始计数重新计算每个细胞的
通过状态；标记基因题从完整排名表重新筛选，核对是否多报或漏报，不等于独立验证
排名算法。output_sha256 是按细胞顺序的通过标记（每个细胞一字节）或标记表 CSV
文件的摘要，只用于核对本次输出，不是生物学真值。
