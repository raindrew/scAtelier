# Partition stability / 分群稳定性

**Annotation → Partition stability** compares the original broad RNA call
with a review on the same neighborhood graph. A stable label can be wrong.
Votes are correlated, not independent models or probabilities. **Support / 5**
counts trials matching the displayed final call, including Unknown. No
cluster, embedding, marker test or cell selection is changed by this review.
See `partition_review.csv` for all five labels and the original call,
`lineage_review.csv` for upstream evidence, `lineage_rules.json` for settings.
Use the final per-cell labels, not the majority mapping, for composition.

**细胞注释 → 分群稳定性**：对照原始标签、复核结果和支持票。票数指五次中与
最终标签相同的次数，包括未分配，并非准确率。优先看“冲突保留原判”的细胞；
结合独立蛋白、受体或其他实验信息核实。五次分群共用一张图，不能当作五次
独立验证。复核不改原分群、降维、标记检验和细胞名单。计算组成时用逐细胞
标签，不用簇的多数标签。过滤阶段的试验性复测是另一项会改变名单的操作。

## Rules / 规则

- In-memory S08 Leiden, multi-tissue cluster scoring only. Require the
  recorded cell-to-cluster and weighted-graph fingerprints, 500–50,000
  cells, resolution 0.1–3, ≤5 million stored edges, ≤200 groups per trial.
  Old projects without the recorded basis, other annotation methods and
  custom panels keep their previous path. An unavailable review is not a pass.
- Five two-iteration Leiden trials (seed, resolution multiplier):
  (13, 0.8), (37, 0.9), (71, 1), (101, 1.1), (137, 1.2).
  Repeat the same enriched cluster scoring and [lineage checks](LINEAGE_CONTEXT.md).
  Only T/NK and monocyte/macrophage pairs can change. Both anchor panels
  must be measurable. Only assigned T/NK labels based on the cluster
  alone can change with ≥4 supporting votes. Preserve assigned myeloid
  calls; require ≥2 target and zero opposing myeloid anchors to resolve
  an Unknown monocyte/macrophage tie. For Unknown, the
  original top two must be a positive pair and no trial can support a
  different known label; three votes with two abstentions need ≥3 cell
  markers. Otherwise require ≥2 cell markers. Require ≥1 candidate anchor
  (≥2 for NK and myeloid). Two competing anchors, one DC anchor, or one T anchor
  against NK veto a change. B/plasma calls with competing T markers are
  flagged, not reassigned. No new category is used to absorb disagreement.
- 只在可核实原图和分群时复核。仅允许 T/NK 或单核/巨噬细胞对内调整；
  已有细胞自身证据的判定不能被多数票推翻。未定细胞要求原簇前两名同属一对、
  没有反对票，并有自身标记支持。已定髓系不改判，未定髓系要求至少两个同向
  标记且竞争一方为零。B/浆细胞与 T 标记冲突只提示，不自动改名。

## Repeat / 复现

Use separate branches per seed. Start from the same retained cells, run
S08–S10 with default multi-tissue cluster scoring, and compare exports for
**one capture at a time**. Check `weighted_graph_sha256` in S08 first:
different graphs test more than partition sensitivity. Compare retention
separately. The command rejects duplicates, blank labels and unequal
cell sets; it prints no barcodes. Do not use the same trials as the probes.

```sh
python scripts/check_partition_stability.py run0/partition_review.csv run42/partition_review.csv run109/partition_review.csv
```

逐文库按精确细胞 ID 核对。先核对邻接图摘要，若图也改变，需单列结果。
变动包含与 Unknown 的切换；已知冲突指至少两个不同已知标签，即使第三次为
Unknown 也计入。未定次数按细胞和运行计数，不能当作独立样本。

## Local checks / 本机实测

Exploratory paired Mac evaluation, not a prospective blind test. **303,501**
input cells, **260,235** retained by the unchanged primary workflow.
25 inputs, not 25 donors: all 12 GSE284727 myeloma captures and five
GSE234610 T-ALL captures ([source and tags](PROTEIN_REVIEW.md)), plus
[NSCLC 5′, two PBMC inputs, Wu breast tumors, HLCA Jain/Misharin lung,
Kang lupus blood and mouse Smart-seq2 spleen and pancreas](STABLE_REVIEW.md).
As in the previous check, skip droplet detection for the atlas subset and
plate inputs. No protein, receptor or hash labels in prediction.

Run through S08 once per input, reuse each fixed graph and the five trial
votes. For each probe rerun two-iteration Leiden and multi-tissue scoring
before and after review. Same cells in both arms, baseline is the call
immediately before partition review. Probes are (seed, resolution).
Both sets informed safeguards. The second exposed 16 initially matching
monocyte calls revised to macrophages. That regression led to preserving
assigned myeloid calls. Neither set is an independent accuracy test.

| Probes | Variable cells | Conflicting known cells | Ever Unknown | Unknown calls / 780,705 |
| --- | ---: | ---: | ---: | ---: |
| 0, 42, 109 at 0.5 | 13,483 → 13,099 | 2,965 → 2,909 | 16,204 → 15,876 | 31,270 → 30,942 |
| (211, .425), (503, .5), (997, .575) | 22,661 → 21,931 | 8,566 → 8,547 | 19,418 → 18,696 | 32,896 → 32,174 |

- Variable cells fell on 9 inputs and were unchanged on 16 in each set.
  First set: Po2C5, Po2C6 and TALL9 used in development, 3,528 → 3,333;
  17 other inputs, 4,426 → 4,245; five stress inputs (Po1C3, Po2C4,
  Po3C1, TALL6, TALL7), 5,529 → 5,521. The stress inputs exposed a
  cross-family failure and informed the fix. TALL9 still has 2,490
  variable cells. Rebuilding the graph for each of the first three seeds
  in Kang: only 1,614 → 1,608 variable cells out of 27,769.
- [Protein and receptor proxies](LINEAGE_CONTEXT.md#repeat--复查), not full
  truth. Among 22,097 retained protein-positive cells, first-set matches
  across 66,291 calls: 61,846 → 61,965; known mismatches 3,645 → 3,634.
  Monocyte matches rose by 85 but mismatches also rose by 3.
  Second set: 61,680 → 61,952 matches and **3,399 → 3,402 mismatches**.
  Five unknowns became mismatches, two mismatches became matches.
  No initially matching protein or receptor calls were lost in either set.
  For 2,811 paired receptor positives, matches 7,962 → 7,963 of 8,433
  in each set. Repeated calls are not independent replicates.
- Additional check outside the 25: three [HLCA](DECISION_REVIEW.md)
  subsets (Misharin/Budinger, Krasnow, Lafyatis/Rojas) and the artificial
  B/monocyte pool. Skip droplet detection. 56,990 inputs, 55,838 retained.
  Variable cells 4,980 → 4,978 and 1,727 → 1,726. Negligible transfer;
  do not treat RNA-derived study labels as independent truth.
- 默认名单不变。两组扰动中各有 9 份输入变动减少、16 份不变；重新建图的改善
  很小。第二组蛋白对照中，5 次未定补判不匹配，纠正 2 次旧判，净增 3 次不匹配。
  两组均参与了问题定位，不能当作盲测。补充肺图谱和混合对照的改善很小。

## Experimental filter / 试验性过滤

**Off by default.** Compare only in a separate branch after adaptive QC
and automatic doublet detection on the same libraries. Use recommended
filtering with doublet and joint removal, no all-candidate or mixture
removal. The [read-only sensitivity table](STABLE_REVIEW.md) is preferable
when the primary graph must stay fixed. Admitted cells cannot be counted
again as excluded queries. Inspect `cell_filter_decisions.csv` by cell ID.

Both sides must qualify in the same library (1,000–50,000 QC passes,
automatic Scrublet cutoff without review flag, cross-check tested,
simulation AUC ≥0.8). Retest eligible MT-only queries from the existing
sensitivity screen with the MT candidate flag, pair score <0.05 and MT
fraction ≤1.1 times the maximum passing fraction. Skip above 0.5% or
250 queries. Refit Scrublet on QC passes plus queries, using only query
scores below both the primary cutoff and the refit core median. Separately
exclude retained review candidates with cross-score ≥0.75, simulated
percentile ≥50, coexpression percentile ≥95 and detected genes ≥the
95th percentile; skip the library above 0.25%. No quota filling.
Primary calls remain intact: a retested admission is still originally
`qc_excluded`, not a verified singlet.

Across 17 tagged captures, 7 changed. Of 65 queries, 49 admitted
(29 singlet, 3 doublet and 17 other tags); 95 removed (92 doublet and 3
singlet tags). Retained doublet tags 32,763 → 32,674 / 48,957; singlet
tags 154,797 → 154,823 / 174,436. Protein proxy retention: T +4, monocyte
+2, NK and macrophage unchanged. Hashing misses same-sample doublets;
residual disagreement is substantial. After rebuilding affected graphs,
first-set variable cells **13,099 → 14,495** and Unknown calls
**30,942 → 32,771** across the panel (260,189 retained after retest).
The populations differ. Do not infer a net improvement in accuracy.

**默认关闭，务必在独立分支比较。** 在同一文库同时符合补回和移除条件
才改变过滤，不能把低分当作已证实的单细胞。17 份有哈希标签的文库中仅
7 份发生改变：少留 89 个双细胞标签，净多留 26 个单细胞标签，但仍误移除
3 个单细胞标签，并新增 3 个双细胞标签。重新建图后标签波动和未定次数均
增加。没有证据表明这套过滤普遍更好，不建议替代默认流程。
