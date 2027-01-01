# Cell support across graphs / 跨图逐细胞复核

**Update / 更新**: [Cell-first decisions and donor-held-out checks /
逐细胞判定和按供体留一核验](CELL_FIRST.md) now follow the graph-only
decision. The graph-only endpoint below is now `before_cell`; `after`
contains the final call. The replay below predates this additional step.

**Annotation → Marker scoring (clusters) → Multi-tissue, Leiden**. Open
**Partition stability**. Start with low support or a reference disagreement.
Compare the cell markers, doublet flags and independent protein or receptor
evidence by donor. A stable RNA label can still be wrong. High / moderate /
low describe evidence, not the probability of a correct label.

在**细胞注释 → 按群进行标记基因评分 → 多组织**使用 Leiden 分群，查看分群
稳定性表。先看低支持和参考分歧，再按供体核对细胞标记、双细胞风险及独立
蛋白或受体证据。高、中、低是证据等级，不是标签正确概率。稳定不等于正确。

## What changes / 范围

- After the [partition and neighborhood checks](NEIGHBORHOOD_REVIEW.md),
  `graph-consensus-v1` reuses only verified S08 PCA or Harmony coordinates
  for 500–30,000 in-memory cells with the required RNA panels. Rebuild
  exact graphs at (neighbors, seed) = (13,151), (20,157), (26,163).
  Two Leiden iterations at the original resolution per graph. Re-score
  enriched markers and lineage evidence on each without feedback or
  cluster majority broadcasting. Original graph, cells, manual labels
  and other annotation methods are not modified by this review.
- No change without tested doublet status and explicit negative primary,
  candidate, watch, recovered and RNA-review flags. No change to a
  previous partition or neighborhood correction, a partition conflict,
  an isolated or limited-panel call, or a DC label. Any DC anchor or two
  anchors of another family block intervention. Never change a known
  label to Unknown. Untested inputs can show disagreement without any edits.
- Default: require **3/3** votes, a single [RNA program](../src/scatelier/engine/shared/lineage_qc.py)
  (≥3 hits), ≥2 own anchors and no opposing anchor. Only cluster-only calls
  within T/NK or monocyte/macrophage pairs, or Unknown with the corresponding
  two positive leaders. If no positive leader, require the local RNA label,
  ≥3/5 matching original-graph votes and no competing known vote as well.
- Optional **Human immune reference check** under advanced settings
  (`graph_reference=true`): use only with confirmed human immune data.
  CellTypist Immune_All_Low, single-cell predictions, no majority vote.
  The GUI asks before downloading a missing model. The pinned SHA-256
  is checked before model loading. An explicitly requested check fails
  if unavailable, rather than silently substituting the default review.
  Only [listed fine types](../src/scatelier/engine/shared/graph_consensus.py)
  can arbitrate. Require model score ≥0.75, gap ≥0.25 and ≥2 agreeing
  graphs with all three inside the pair. The no-leader exception still
  requires all three. ILC is not mapped to NK; NKT and Mono-mac abstain.
  For ambiguous NK versus cytotoxic T calls, a T override also has an
  alternative route: 3/3 T, model agrees, ≥2 CD3 genes, ≥1 T receptor gene
  and no detected TYROBP, FCER1G, NCR1 or KLRF1. The classifier was
  trained separately but sees the **same RNA**, not independent truth.
- **High**: all graphs support the assigned label, matching exclusive RNA
  signal, passed risk checks and, if requested, matching reference.
  **Moderate**: ≥2 graphs and no recorded opposition, without all high
  requirements. **Low**: remaining calls, including Unknown, conflicts,
  unresolved lineage evidence and risk flags. Types outside the proxy
  panel cannot receive high support. Missing graph review is not a negative
  label. Counts in Methods and the assistant include these changes once.
- In `10-annotation/partition_review.csv`, compare `before_graph` to
  `before_cell` (or `after` on older runs), inspect the three graph calls, `graph_votes`, `graph_confidence`
  and optional reference columns. `votes` still counts the five original
  graph trials supporting the final label. See `lineage_rules.json` for
  settings and reference provenance. Keep cell IDs private.

仅在原分群和坐标可核对、标记覆盖足够的 500–30,000 个内存细胞中重建三张图。
原图五次分群与新图三票分开记录。默认要求三票一致和自身独有标记证据。
自动改判仅限 T/NK 与单核/巨噬细胞对；不覆盖已复核的改判，不改变 DC，
不把已分配细胞改成未注释。缺少双细胞检测、风险标记不完整或出现相反
证据时不自动调整。没有正向簇候选时，还要求邻域支持、原图至少三票且无
竞争类型。高级选项“人类免疫参考复核”默认关闭。仅适用于已确认的人类免疫
数据，使用独立训练的细分类模型，要求得分至少 0.75、差距至少 0.25、至少
两图同意且三图不跨类型对。复杂 T/NK 冲突还要核对三图全票和 CD3、受体及
先天免疫信号。模型与标记法读取同一 RNA，不能当作独立实验验证。

## Local replay / 本机回放

Baseline `40bb1aa`. Same [29 inputs and nine graph settings](REFILTER_GUARD.md)
including one constructed pool, **not** a new biological cohort. Myeloma,
T-ALL, NSCLC 5′, breast tumor, lung, lupus blood, PBMC and mouse Smart-seq2
controls. Exact IDs, fixed retained lists and seed-0 PCs per input. Replayed
the original five partitions and local review against the saved calls;
reused the three additional votes per fixed coordinate set. No reference
metadata, protein, receptor or hashtag labels in prediction. The optional
reference was scored from counts on 21 human inputs. The constructed pool
lacked marker coverage; seven inputs without droplet testing were not
eligible for automatic changes.

| Mode / 路径 | Cells | Variable | Conflicting known types | Ever Unknown | Unknown calls |
|---|---:|---:|---:|---:|---:|
| Prior, all 29 | 316,082 | 31,380 | 17,332 | 23,459 | 98,680 |
| RNA, all 29 | 316,082 | 31,297 | 17,309 | 23,399 | 98,568 |
| Prior, matched 21 | 226,445 | 23,068 | 12,682 | 19,581 | 89,128 |
| RNA, matched 21 | 226,445 | 22,985 | 12,659 | 19,521 | 89,016 |
| Reference, matched 21 | 226,445 | 23,019 | 12,660 | 19,554 | 89,072 |

Variable includes Unknown switches; conflict requires ≥2 distinct assigned types.
No newly variable or newly conflicting IDs on the nine runs. RNA changed
130 cells, reduced variation on 8 inputs and left 21 unchanged. Reference
changed 78, reduced variation on 10 and left 11 unchanged. Each mode
changed one hashtag-doublet cell. A more permissive myeloid tie rule
was rejected: 4/17 proposed assignments carried doublet tags. No change
to doublet detection, filtering or thresholds in this PR.

Among myeloma protein proxies, RNA high/moderate/low agreement was
97,134/98,217, 62,293/64,402 and 26,288/36,272. With reference arbitration:
73,924/74,038, 84,111/86,584 and 27,678/38,269. NSCLC paired receptor
positives: RNA 20,448/21,195, 1,879/2,315 and 424/1,789. These are repeated
calls in selected subsets, **not** calibrated accuracy or independent
replicates. Myeloma matching calls increased by 12 for RNA and 10 with
reference; no net gain on NK matches. Reference arbitration did not
outperform RNA alone overall; it remains optional.

- Refitting PCA at 15 neighbors for the [previous difficult capture](REFILTER_GUARD.md)
  across 37 seeds: all three modes had 224 variable cells, 20 conflicts
  and 1,242 Unknown calls. **No improvement on this stress test.**
- Four new (neighbors, seed) pairs (8,3001), (16,3011), (23,3023),
  (29,3037), refitting PCA and all three review graphs each time:
  myeloma (three captures), T-ALL, NSCLC, breast tumor, Next GEM and
  mouse pancreas. RNA (57,807 cells): variable 7,190 → 7,137, conflicts
  2,613 → 2,607, Unknown calls 8,337 → 8,241. Reference excluding mouse
  (55,999): 7,003 → 6,979; 2,426 → 2,425; 8,337 → 8,287. No new Unknown calls.
- Application spot checks from loading through annotation and H5AD
  readback: 24 annotation outputs on ten inputs, 174,220 per-cell records
  matched replay. Not nine complete application runs per input.

复用上轮数据，固定名单逐条码比较，不是新的生物学盲测。九组设置下，
默认路径波动少 83 个，已知冲突少 23 个，曾未注释少 60 个，未注释次数
少 112 次。两种路径各有一个双细胞标签被调整过注释。独立蛋白代理和
受体阳性子集可用于抽查，但同一细胞重复计数，不当作独立重复。模型仲裁
没有整体优于默认路径；NK 匹配数没有净增加。原困难文库 37 个种子持平。
另用四组新参数重算主成分和三图，两条路径的汇总均改善。不同组织和平台
存在不触发或无改善的情况，不能据此推断所有组织的准确率提高。

Compare separate branches of the same input, with identical cell IDs.
每份输入单独运行，要求细胞名单相同：

```sh
python scripts/check_partition_stability.py --graph \
  run0/partition_review.csv run31/partition_review.csv run83/partition_review.csv
```
