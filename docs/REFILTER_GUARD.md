# Rebuilding graphs after filtering / 过滤后重新建图

**Use the default filter for the primary analysis.** For an optional sensitivity
analysis, duplicate the project branch before filtering and enable **Boundary
retest (experimental)**. A failed or unavailable preview keeps the default
cell list, not part of the proposal. A pass does not establish cell type,
singlet status, or stability at every graph setting.

**主分析仍用默认过滤。** 如需评估敏感性，先在过滤前另建分支，再启用
“边界复测（试验性）”。预演未通过或证据不足，均保留原名单，不做部分改动。
通过不等于细胞类型正确、排除了双细胞，或所有建图设置下都稳定。

## Protocol / 规则

- [Boundary v2](NEIGHBORHOOD_REVIEW.md) proposes paired changes within
  captures. Only a nonempty proposal triggers `refilter-guard-v1`.
  No pretrained, protein, tag or reference labels are supplied to the guard.
  No change to the original QC scores, doublet calls or downstream annotator.
- Refit separately on each cell list from counts: configured gene filters,
  10,000 total normalization, log1p, Seurat HVGs (target 2,000), 30 PCs
  (seed 0). Rebuild exact graphs and run Leiden (0.5, two iterations) at
  (neighbors, seed) = (9,211), (16,223), (27,227), (8,347), (14,353),
  (21,359), (28,367). Use enriched cluster markers and RNA lineage review
  as proxies, **not** S10 final labels. These are fixed preview settings,
  not a simulation of subsequent batch correction or custom parameters.
- Require at least 500 shared cells per represented capture, at most 20,000
  retained per list, ≥200 retained genes and 2–200 clusters per probe.
  Abstain on invalid or missing evidence, or above 25 million dense input
  elements / 80 million sparse entries. Both lists use the pooled graph;
  evaluate all represented captures separately as well as jointly.
- For both shared IDs and entire lists, reject increases in variable cells,
  cells ever Unknown, total Unknown calls or Unknown calls in any one probe.
  Also reject an increase in the **whole-list** number of conflicting cells
  (≥2 different known labels), >1% known-to-known switches across paired
  calls (denominator: shared cells × 7), or no paired known calls in any probe.
  Counts, not rates. Shared conflicts are reported separately, not vetoed.
- In `01-qc/`, check **applied** decisions in `cell_filter_decisions.csv`.
  Proposed flags are not applied calls. `graph_guard.json` records status,
  settings, reasons and counts; `first_row` locates a capture by zero-based
  data row in the decisions table. When both previews complete,
  `graph_guard_cells.csv` lists their per-cell calls. Blank = not on that
  list, not Unknown. Keep these tables private.

仅在同一文库有成对改动建议时启动。按两份名单分别从计数重做基因过滤、
归一化、高变基因选择和主成分，再用上述七组参数重建邻接图。以富集标记
和 RNA 谱系复核预演，不读取外部真值，也不改写最终注释。每份名单最多
2 万个细胞，每个参与文库至少有 500 个共有细胞。对整体及每个文库，
共有名单和完整名单上的波动数、曾未注释数、未注释总次数和各轮未注释数
均不得上升；完整名单的已知类型冲突数也不得上升。共有细胞跨名单的
已知类型切换不得超过全部配对次数的 1%，每轮都要有双方均已注释的细胞。
共有名单内部冲突单独列出。请核对实际过滤记录、预演摘要和逐细胞表，
空白表示不在该名单。逐细胞表含标识符，不要公开上传。

## Mac replay / 本机实测

[Same 29 inputs](NEIGHBORHOOD_REVIEW.md#local-comparison--本机对照),
360,491 input rows including a constructed sorted pool; not 29 independent
donors or a blind biological test. Includes myeloma, T-ALL, NSCLC 5′,
breast tumor, lupus, lung, PBMC, and mouse Smart-seq2 spleen and pancreas.
Compared with `21a529f`. Rechecked QC, primary calls where applicable, IDs,
PCs and graph fingerprints from counts. No batch correction. For each
retained set, hold seed-0 PCs fixed and rebuild graphs, recomputing the
five partitions and neighborhood review. Align IDs within each input.
Nine (neighbors, seed) pairs, different from the guard:

1. (15,0), (10,31), (25,83)
2. (12,19), (18,47), (22,109)
3. (11,401), (17,409), (24,419) held out from preview design, same cohorts.

| Filter / 过滤 | Retained | Variable | Known conflicts | Ever Unknown | Unknown calls |
|---|---:|---:|---:|---:|---:|
| Default / 默认 | 316,073 | 31,505 | 17,253 | 23,663 | 98,884 |
| Previous optional / 原试验 | 316,129 | 31,673 | 17,498 | 23,987 | 101,681 |
| Guarded optional / 加复核 | 316,084 | 31,241 | 17,337 | 23,045 | 98,258 |

- Two of eight proposed captures passed, both myeloma. Six reverted; 21
  other inputs unchanged. Among 17 tagged captures, 47 admissions (36
  singlet, 4 doublet, 7 negative tags) and 36 removals (34 doublet, 2
  singlet). Relative to default, retained doublet tags 32,763 → 32,733
  of 48,957, singlet tags 154,797 → 154,831 of 174,436. Same-sample
  doublets can escape tagging. The old optional filter retained 32,663
  doublet tags; **the guard gives up some removal and recovery**.
- Protein proxies: NK retained 2,752 → 2,757 of 3,533 (previous optional
  2,773), T 14,209 → 14,211 of 14,457, monocytes 4,920 and macrophages
  216 unchanged. In the eight proposed captures, matching calls across
  nine graphs on the same proxy-positive IDs increased 121,681 → 121,770.
  Other proxy types called NK rose 2,721 → 2,728 on the full lists.
- Across all nine settings, variable includes changes to/from Unknown;
  calls are repeated measurements, not replicates. Despite fewer variable
  cells overall, **84 more known conflicts** than default. Variable cells
  in group 1 increased 22,207 → 22,477; group 3 decreased 23,316 → 23,101.
  Reassigning T/NK conflicts by RNA alone was not shipped: apparent
  stabilization included doublet-tagged cells. No claim of broad benefit
  outside these captures. Fourteen additional application runs through
  S10 with checkpoint readback checked the paths including PCA refitting;
  these are not nine full end-to-end runs per input.

复用 29 份输入，九组建图参数与筛查分开，第三组为留出的参数，不是新队列。
只有两份骨髓瘤文库实际改变。与默认相比，多留 5 个 NK 蛋白代理细胞，
少留 30 个双细胞标签，但补回者仍含 4 个双细胞标签，移除者含 2 个单细胞
标签。相对旧版试验过滤，保留的 NK 少 16 个，残留双细胞标签多 70 个。
九组汇总波动少 264 个，曾未注释少 618 个，但已知类型冲突多 84 个，
第一组波动也增加 270 个。未用强制改判消除分歧。没有证据证明其他组织
同样获益。另做 14 次从载入至注释、存档读回的验证，并非每份输入都完整跑九遍。

## Compare your branches / 对照自己的分支

Use separate project branches for the same input and matched settings in
the same order. Changing the S08 seed also refits uncorrected PCA. Each
list must have identical IDs across its own runs. The tool cannot verify
that similarly named barcodes come from the same source. Run once per
input; it reports full and shared denominators, not biological accuracy.

每份输入单独比较。确保来源一致、参数一一对应、顺序相同。每一侧内部的
细胞名单必须一致。工具不能判断不同来源的同名条码是否代表同一细胞。

```sh
python scripts/check_partition_stability.py --neighborhood \
  default0/partition_review.csv default31/partition_review.csv \
  --filtered review0/partition_review.csv review31/partition_review.csv
```
