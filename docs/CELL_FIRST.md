# Cell-first decisions / 逐细胞判定

**Annotation → Marker scoring (clusters) → Multi-tissue → Partition stability.**
Check the Cell RNA proposal against the final label, graph support and
independent evidence. A blank proposal means abstention. A change with
few agreeing graphs deserves review. No new switch or model download is
required. The separate **Marker scoring (cells)** method still uses cluster
voting. This is a focused hybrid, not a replacement for all clustering.

在**细胞注释 → 按群进行标记基因评分 → 多组织**中查看分群稳定性表。
“自身 RNA 候选”空白表示暂不判断。先复核自身标记和图投票不一致的细胞。
不新增开关，不要求下载模型。单独的“逐细胞标记基因评分”仍采用簇投票。
本次仅在部分免疫细胞上允许自身证据优先，不是全面取消聚类。

## Policy / 规则

The [RNA proposal](../src/scatelier/engine/shared/cell_first.py) uses no cluster,
graph, study label, protein or sample tag. The [existing eligibility checks](GRAPH_CONSENSUS.md)
still apply: intact in-memory S08 basis, 500–30,000 cells, complete review,
tested with no recorded doublet or RNA-review risk. Reuse the existing
distinct-gene counts; require ≥2 measurable features per relevant context
panel, ≥1 leukocyte hit, <2 epithelial hits and no B, plasma or DC anchors.

- T/NK: no monocyte/macrophage anchors. T requires ≥2 CD3 genes, ≥1
  receptor gene and no innate hits. NK requires no T anchors or receptor
  hits, ≥1 NK anchor, ≥3 NK program genes and hits in both the NK and
  innate panels. Panels overlap; hits are not independent tests.
- Monocyte: no T/NK or macrophage anchors, ≥2 myeloid, ≥2 monocyte
  anchors, ≥2 recruitment, ≥4 monocyte genes and no resident hit.
  No reverse macrophage proposal: an exploratory rule reduced protein
  agreement. A proposal is not an assignment.
- Apply only to still unresolved cluster-only, ambiguous or unchanged
  calls after graph review. No overriding corrections, isolated calls,
  limited panels or partition conflicts. No graph may name an outside
  family. For a known T/NK pair or macrophage → monocyte, a cluster
  majority is not required. Unknown also needs ≥2/3 supporting graphs.
  If enabled, the pinned immune reference must positively agree.
  No known label becomes Unknown. No change to doublet detection or QC.
- In `10-annotation/partition_review.csv`, `before_cell` preserves the
  graph-only result, `cell_proposal` the intrinsic candidate and `after`
  the final call. Confirm changes via `decision=cell_first`. Support votes
  refer to the final call. A conflicting cell proposal prevents high or
  moderate support. See `lineage_rules.json` for the panels. Graph and
  cell-first changes are separate parts of the total, not additional cells.

仅当自身信号充分且竞争标记可测时提出候选。T/NK 之间、巨噬转单核可不依赖
图多数票，但图中不得出现其他谱系；未分配细胞仍需至少两图同意。启用参考时
须同时获参考支持。既有改判、风险细胞和缺少双细胞检测的输入不会被本步骤改写。
核对表中保留改判前后和原始投票，支持程度不代表正确概率。

## Reference checks / 参考核对

The app reports exact matches by high, moderate and low support **after**
prediction if one comparable reference column is present. Unknown counts
as a miss on a labeled cell. Harmonize names first. Missing labels do not
prove poor performance; unmatched names do not prove biological disagreement.
For an independent audit, keep the reference outside the app until prediction.

Use one prespecified run per cell for calibration, never stack seeds. Supply
`cell_id,label,donor` for exactly the retained IDs. Mark unavailable labels
`Excluded`; provide real donor assignments for all scored cells. When pooling,
use a unique capture prefix in both inputs and the same donor key across
captures. Use separate seed runs of the same cells for the stability check.

```sh
python scripts/check_support_calibration.py withheld.csv run0/partition_review.csv
python scripts/check_partition_stability.py --cell run0/partition_review.csv run31/partition_review.csv
```

The first command fits three empirical agreement estimates on other donors
only. Require ≥3 scored donors and ≥2 other donors per support level.
Report evaluated coverage, donor-averaged absolute calibration gap and
Brier score (lower is better) versus a single training-donor mean on
the same test cells. Each training donor contributes equally within level;
each evaluated donor contributes equally after cell weighting within donor.
No identifiers or fitted probabilities are exported, and estimates are
not used to change predictions. The second command compares `before_cell`
to `after`, including newly unstable IDs and known-to-Unknown events.
It cannot verify that IDs came from the same study.

校准核验每个细胞只选一次预先指定的结果，严格按标识对齐。预测结束后再核对；
同一供体的不同文库必须放在同一组。至少三位供体，每一级至少有另外两位供体
可供估计。比较按等级估计与单一均值的留出误差，不给无对照细胞套用概率。
多种子稳定性另行统计，不能把重复预测当作独立样本。

## Local validation / 本机验证

Base `4bdffc4`, Apple Silicon, Python 3.13.13. [Same 29 inputs and nine
graph settings](GRAPH_CONSENSUS.md), including one constructed pool.
Replayed per-cell RNA panels and prior votes with fixed cell lists and PCs.
All graph-only calls matched the saved baseline. Eleven inputs used to
explore rules; eighteen more used for transfer checks. Reused studies,
**not** independent biological replication or a blind test of the software.

| Mode | Cells | Variable | Known conflict | Ever Unknown | Unknown calls |
|---|---:|---:|---:|---:|---:|
| Prior | 316,082 | 31,297 | 17,309 | 23,399 | 98,568 |
| RNA | 316,082 | 31,195 | 17,242 | 23,337 | 98,333 |
| Prior with reference | 226,445 | 23,019 | 12,660 | 19,554 | 89,072 |
| With reference | 226,445 | 22,974 | 12,630 | 19,528 | 88,978 |

- RNA: 48,535 proposals; 274 distinct cells changed across nine runs.
  Variation fell on 14/29 inputs. No new variable or conflicting IDs in
  either mode. The 18 transfer inputs (201,015 cells) accounted for 60
  fewer variable and 29 fewer conflicting IDs. All additional matched
  calls there were T, not evidence for general improvements to NK or monocytes.
- [Sample-tag subsets](PROTEIN_REVIEW.md): 154,813 singlet-tagged cells,
  204 changed; 64 fewer variable and 57 fewer conflicting cells. Of 32,755
  doublet-tagged cells, 20 changed; 6 fewer variable, 5 fewer conflicting.
  Doublets remain; stability does not establish singlet status.
- Four new (neighbors, seed) pairs (9,4001), (14,4013), (21,4021),
  (28,4027) refitting PCA and review graphs: three myeloma captures,
  T-ALL, breast tumor, NSCLC, healthy receptor PBMC, Next GEM and mouse
  pancreas. RNA, 73,309 cells: variable 8,770 → 8,677, conflict 6,400 → 6,370,
  Unknown calls 13,996 → 13,905. No newly variable or conflicting IDs.
  Healthy PBMC: 5,160/5,203 paired receptor positives matched in both
  versions on each run. Mouse pancreas unchanged.
- Difficult myeloma capture at 15 neighbors over 37 seeds: 224 → 223
  variable, 20 → 19 conflicts, 1,242 Unknown calls unchanged. The one
  stabilized cell was doublet-tagged. Reference mode unchanged.
- Six load-through-annotation spot checks including saved H5AD readback,
  17 outputs (136,147 rows including reruns) agreed with replay. Adding
  external labels after prediction and rerunning did not change RNA calls.
  No claim of nine complete application runs per input.

### Protein proxies / 蛋白对照

Recomputed [GSE284727](PROTEIN_REVIEW.md) singlet protein gates, matched
hash annotations and grouped all 12 captures by five donors. At 15 neighbors,
seed 0, only 22,099 of 119,265 retained cells had comparable protein proxies.
Two cells lacked tag records and stayed unscored. RNA gained 40 exact matches
(8, 1, 20, 4, 7 across donors); reference mode gained 27. RNA agreement
was 10,826/10,946 high, 6,941/7,166 moderate, 2,887/3,987 low. Leaving each
donor out of the calibration fit, mean absolute gap was 0.0212 and Brier
score 0.0543 versus 0.0661 constant (prior stratified score 0.0552).
All 22,099 were evaluated. This measures agreement in a selected subset.
The RNA rules saw development examples from this cohort. Do not apply
these rates as probabilities to other donors or tissues.

九组回放中默认路径少 102 个波动细胞、67 个已知类型冲突、62 个曾未分配细胞。
五位供体的蛋白对照仅覆盖 22,099/119,265 个细胞；固定一次预测，默认路径
多匹配 40 个。留一法只用于校准拟合，研究数据曾参与开发，不是全新盲测。
困难文库唯一稳定下来的细胞带双细胞标签。健康血液受体匹配数持平。
不能据此推断 NK、单核或其他组织的普遍增益。
