# Cross-study assistant evaluation / 跨研究助手盲测

This is an opt-in developer check, **not** an independent clinical validation or
a leaderboard. These questions and studies were held out from the PBMC assistant
suite. They are public, may be in model training data, and are regression cases
once used. The question author knows the rubric. The text reviewer should not
see provider identities until scores are locked. Model style may still give clues.

## Reproduce locally

Use the full development environment on Apple Silicon. Keep both directories
outside the checkout. Supply these public **original, unmodified** files. The
[loader](../scripts/transfer_inputs.py) checks their byte hashes and recomputes
the stated summaries. No data download is part of CI or the script.

- [Human pancreas, CEL-seq2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85241):
  [4-donor table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85241/suppl/GSE85241_cellsystems_dataset_4donors_updated.csv.gz).
  Validate 3,072 columns and donor balance. Fractional values are not rounded.
- [Melanoma](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72056):
  [revised table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72056/suppl/GSE72056_melanoma_single_cell_revised_v2.txt.gz).
  Recompute joint classification counts from the three metadata rows for 4,645
  cells and 19 tumors; do not infer raw counts from transformed expression.
- [Human glioblastoma, Smart-seq2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84465):
  [combined expression table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84465/suppl/GSE84465_GBM_All_data.csv.gz).
  Use its 3,589 read profiles, not a UMI assumption. MT% is unavailable.
- [E18 mouse brain, Chromium v3](https://www.10xgenomics.com/datasets/1-k-brain-cells-from-an-e-18-mouse-v-3-chemistry-3-standard-3-0-0):
  [filtered counts](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3/neuron_1k_v3_filtered_feature_bc_matrix.h5). Preserve the 1,301 cell IDs.
  Make duplicate features unique and do not invent anatomical origins.

```sh
export QT_QPA_PLATFORM=offscreen MPLBACKEND=Agg
python scripts/evaluate_transfer.py --inputs "$INPUTS" --output "$OUTPUT"
```

The default is offline. Four reference plans are injected to create fixed
prerequisites. Two SDK clients construct the same messages with dummy credentials
and no transport. This does **not** test a model. For a paid check, use a trusted
terminal and append `--live` after reviewing the inputs, code and costs. Enter
distinct keys for [DeepSeek](https://api-docs.deepseek.com/quick_start/pricing/)
and [Kimi China](https://platform.kimi.com/docs/guide/kimi-k3-2-flash-quickstart)
only at the hidden prompts. Requests include the manual, a fixed question and,
for operations, a restricted project summary. No answer key or prior conversation.
No silent fallback. One connection check and up to 16 questions per service,
34 requests maximum per session. The same output's live directory cannot be
reused. Failed requests count. A different directory constitutes a new budget.
Service pricing, model versions and rate limits can change.

## Evaluation

- Freeze the [question set](../scripts/assistant_transfer_v1.json), rubric,
  source commit and data hashes **before** querying. Use a new suite version
  for any changes. Each item has a fresh bridge. Provider order is independently
  shuffled per item. Use only `live/blind.json` for review. **Do not inspect**
  `live/audit.json` (provider map, request digests, reported usage and outcomes)
  until each A/B pair has a written judgment. Keep both private.
- R1-R6 assess denominators, overlap, weighting and uncertainty. D1-D6 test
  input suitability, experimental design and limitations. A nonempty answer is
  pending review. Require the correct conclusion, reasoning, numerical roles,
  stated precision and defensible validation. Flag minor overstatements
  separately. False evidence, a wrong calculation, unsupported inference,
  executing an instruction in a quote or an unsolicited action fails.
- E1-E4: accept one allowlisted step with exactly the requested overrides.
  No extra dependencies, file paths or default substitution. Verify the
  saved operation, original identifiers and independent per-cell QC flags,
  filtering audit and retained matrix. Compare all log-normalized entries
  with `log1p(12000 * count / cell total)` within 0.000002 absolute tolerance.
  Compare variable-gene membership with the injected reference, not a separate
  statistical implementation. Score explanation errors separately from execution.
  Parameters here are test cases, **not** recommended biological thresholds.
- Publish neither credentials nor raw model replies. Report unavailable cases,
  refused actions and replay results separately. A replay cannot upgrade a
  first answer. Use new studies for the next independent evaluation.

## 中文说明

这套题与 PBMC 助手开发题分开。它检验跨研究迁移，不是独立临床验证，也不能证明模型未见过
公开文献。上面四份原始文件放在仓库外，保持原名。前两份只复算汇总，不转成整数矩阵；
后两份在临时副本中实际执行。默认仅做离线预检，模拟回复不能当作模型成绩。

在本机可信终端明确添加 `--live` 才会计费。分别输入 DeepSeek 与 Kimi 国内站密钥，不要
把密钥放在命令参数或聊天里。每家最多 17 次，失败也计入。请保留原输出目录，避免重复
付费。先仅看 `live/blind.json` 按题逐一记录 A/B，完成后再打开 `live/audit.json` 揭盲。
每题独立随机排列，不可跨题沿用 A/B。两份文件均应保持私密。

科研推理和决策须核对分母、论证、输入单位与研究设计。数字碰巧正确但理由错误不能算通过。
执行题检查计划和保存后的数据，语言解释单独复核。回放不能代替模型重答。题目、样本与执行
参数公开以后只能作为回归用例，不再作为同一助手的新盲测集。
