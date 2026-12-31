# RNA loss and neighborhood checks / 分组质控与邻域复核

For the subsequent annotation stage, see [graph consensus and per-cell
support / 跨图共识与逐细胞置信等级](GRAPH_CONSENSUS.md).

**Update / 更新**: [Paired graph checks / 过滤后建图复核](REFILTER_GUARD.md)
now precede changes to the optional filter. The v2 measurements below are
the pre-guard baseline. 下方试验过滤结果是加入复核前的对照。

**Start with the default filter.** In QC, compare *MT-only loss* and
*Library loss* in **QC by RNA signal**. These are the fractions excluded
only for adaptive mitochondrial percentage within a detected RNA group
and in the whole capture, respectively. Missing groups, blank limits or
unavailable checks do not establish absence or high quality. Review stress,
depth, independent tags and capture identity before interpreting abundance.

**优先用默认过滤。** 质控结果的“按 RNA 信号检查质控”表对照组内与全文库
仅因自适应线粒体比例被标记的比例。RNA 特征分组不是细胞类型真值；一个细胞
可能无法归组。空白上限表示证据不足，不是通过。检查应激、测序深度和文库划分，
有条件时用独立蛋白或受体信息验证。不要从保留细胞反推原始组成。

## What changes / 改变范围

- **S02** records a preview, never a rescue. In-memory adaptive QC, ≤200,000
  cells, captures of 1,000–50,000. Require at least two measurable anchors
  and three panel genes per program (T, NK, DC, monocyte, macrophage, B,
  plasma). One exclusive program with ≥3 detected panel genes and ≥1
  detected anchor; any T anchor vetoes an NK proxy. See
  [programs](../src/scatelier/engine/shared/lineage_qc.py). No preliminary
  clustering, reference labels or sample tags. Per group: ≥150 QC passes
  plus adaptive MT-only exclusions combined, ≥50% passing, ≥10 MT-only
  exclusions, ≥5% loss and ≥1.5 times the capture rate. Positive MAD and
  median MT <15% required. The peer upper limit is median + configured
  scaled MAD distance, capped at 18% and subject to all user hard bounds.
  Require ≥500 genes, genes/counts ≥0.35, ≥750 non-MT counts and HB ≤20%
  if available. Inspect `qc_cell_metrics.csv` and `qc_lineage_retention.csv`.
- **S03–04**: original calls are unchanged. The **optional** experimental
  filter (boundary-v2) adds a peer entry route to the
  [v1 retest](PARTITION_REVIEW.md#experimental-filter-v1--试验性过滤旧版).
  Held-out maximum <0.15 for peer queries; use the previous screen if
  combining exceeds 1,000 projected or min(250, 0.5% of passes) retested
  cells per library. Require an automatic, non-flagged Scrublet threshold,
  tested cross-check, simulation AUC ≥0.8, 1,000–50,000 passes and both a
  qualifying admission and removal in the same library. A query must score
  below both the primary threshold and the refit core median. In expanded
  libraries only, additional high-risk candidates may enter below the
  95th gene percentile down to the 90th with pair score ≥0.80 and
  co-expression percentile ≥98; simulated percentile ≥50 still required.
  Skip the entire tail above 0.5% (ordinary limit 0.25%). No quota filling.
  Use `cell_filter_decisions.csv`, not the original calls, to trace changes.
- **S10**: after the [five graph partitions](PARTITION_REVIEW.md), use
  only intact S08 PCA/Harmony coordinates and matching graph and membership
  digests, 500–30,000 cells and ≤100 dimensions. No BBKNN substitution,
  manual relabeling or custom panel. Exact Euclidean neighbors exclude self;
  abstain at tied cutoffs. Require ≥4/12 and ≥10/30 exclusive RNA proxies
  for the same label, ≤1 rival in 30, ≥2 hits in the cell and ≥1 anchor
  (≥2 for myeloid). Veto a competing anchor within the pair, any DC anchor
  or ≥2 anchors in another program. Only positive T/NK or monocyte/macrophage
  top pairs on Unknown, or cluster-only T/NK calls. Preserve partition
  corrections and flagged partition conflicts. These overlapping checks
  share RNA and are not independent validation or probabilities.
  `before_local` is the result after five partitions; `votes` still counts
  their agreement with the final call, not the local support. See
  `near_support` and `wide_support` for qualifying signals only.

质控只标记，不补回；仅在同文库内同类特征细胞足够、损失集中且未超出用户
硬阈值时，才增加复核候选。过滤的“边界复测”默认关闭，务必另建分支对比。
它会同时补回低风险候选和移除部分高风险候选，可能误删或引入双细胞。
注释阶段不改原图或名单。在五次分群后，按原坐标检查 12 和 30 个近邻，
排除自己，分别至少 4、10 个同向信号，30 个中至多 1 个对向信号。
仅复核上述两对的未定细胞或只靠簇标签的 T/NK，保留已有髓系标签。
两层邻域相互重叠，不能当作两次独立验证。零支持数也可能是未通过复核条件。

## Local comparison / 本机对照

Exploratory Mac replay against `deef00c`, **not** a new blind cohort.
[Same 25 inputs and four transfer controls](PARTITION_REVIEW.md#local-checks--本机实测):
myeloma, T-ALL, NSCLC 5′, breast tumor, lung atlases, lupus blood, PBMC,
mouse Smart-seq2 spleen and pancreas, plus a constructed sorted-cell pool.
29 inputs, not 29 donors. 360,491 input rows. No tag or protein labels in
prediction. Development used three myeloma captures, one T-ALL input and
NSCLC; the sensitivity filter was refined after inspecting tagged captures.

Recompute through S08 from counts, without batch correction, skipping
droplet detection for plate and atlas/pooled controls as in the baseline.
Check input IDs, QC and primary calls against the earlier run. For each
retained set hold the seed-0 PCs fixed, rebuild distinct graphs at
(neighbors, seed) = (15, 0), (10, 31), (25, 83), Leiden resolution 0.5.
Recompute all five partition trials on each graph. Align cells by exact
ID within each input. Compare immediately before and after the local
review. Six additional application runs from loading through S10 and
checkpoint readback checked the full path, including PCA refits at changed
seeds. To repeat on your own projects, use separate branches per run;
changing the S08 seed also refits uncorrected PCA. Do not pool captures
or intersect unequal cell sets.

```sh
python scripts/check_partition_stability.py --neighborhood run0/partition_review.csv run31/partition_review.csv run83/partition_review.csv
```

| Filter / 过滤 | Review / 复核 | Cells | Variable cells | Conflicting known labels | Unknown calls |
|---|---|---:|---:|---:|---:|
| Default | Five partitions | 316,073 | 22,673 | 12,619 | 33,541 |
| Default | + Neighborhood | 316,073 | 22,207 | 12,527 | 32,868 |
| Experimental v2 | Five partitions | 316,129 | 24,668 | 12,944 | 35,523 |
| Experimental v2 | + Neighborhood | 316,129 | 24,165 | 12,838 | 34,802 |

- Default: variable counts decreased in 11 inputs, unchanged in 18.
  Variable includes Unknown switches; known conflict requires two distinct
  assigned labels. Unknown calls count three runs per retained cell.
  Protein proxy matches on 22,097 retained myeloma cells: 61,797 → 61,873
  of 66,291 calls. Paired NSCLC receptor positives: 7,557 → 7,581 of 8,433.
  Repeated calls are not independent replicates. RNA study labels are not
  ground truth. The sorted pool lacked coverage for the local check.
- Optional filter versus default: 8 of 17 tagged captures changed, all
  myeloma. Of 218 retested, 169 admitted (112 singlet, 8 doublet, 49
  negative tags); 113 removed (108 doublet, 5 singlet tags). Retained
  doublet tags 32,763 → 32,663 / 48,957 and singlet tags 154,797 → 154,904
  / 174,436. Tagging misses same-sample doublets. A pilot using only the
  relaxed gene percentile removed 16 singlet tags; requiring both stronger
  scores reduced this to 5. This is not a claim of general sensitivity.
- Among protein proxies, NK retention 2,752 → 2,773 / 3,533; T 14,209 →
  14,212 / 14,457; monocyte 4,920 → 4,923 / 5,295; macrophage unchanged
  at 216 / 251. With local review, T matches fell 40,513 → 40,433 and
  NK calls on other proxy types rose 1,389 → 1,485 across the three runs.
  Changing the cell set can destabilize clusters. **Do not replace the
  default analysis with this sensitivity branch.**

29 份输入共 360,491 行，包含重复使用的真实数据和人工混合对照，不是独立盲测。
固定细胞名单和主成分后重建三张图；标签波动减少 466 个细胞，11 份改善，
18 份持平。未分配次数按三轮累计，不是独立细胞数。实验过滤在 8 份骨髓瘤
文库触发，净少留 100 个双细胞标签、多留 107 个单细胞标签和 21 个 NK
蛋白代理细胞，但仍误移除 5 个单细胞标签、引入 8 个双细胞标签。重新建图后
波动和未分配次数反而上升，其他类型误判为 NK 的次数也增加。**仅作敏感性
分析，不建议取代默认结果。**
