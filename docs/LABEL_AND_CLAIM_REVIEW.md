# Cell labels and research claims / 细胞标签与研究判断

## What can I check? / 怎样核对？

1. In Setup, use the advanced **Cell Metadata Table** or an H5AD observation
   column. Use exactly one of `reference_label`, `reference_cell_type` and
   `protein_class`. For CSV, use the exact cell ID first, including any library
   prefix. Include every input cell, once. Use distinct headers. For example:

   ```csv
   cell_id,reference_label
   cell03,Unknown
   cell01,B Cells
   cell02,T Cells
   ```

2. Determine labels independently, before looking at predictions. Freeze the
   vocabulary and level of detail first. Do not use the reference for feature
   selection, batch handling, clusters, model choice or manual correction.
   A column name cannot establish independence. A separate blinded run with
   labels withheld until scoring is preferable.
3. Run annotation and read the result or Methods. Names must match exactly
   after trimming spaces. No synonyms or fitted mapping. Multiple reference
   columns, clustering on that column and manual mapping skip this check.
   The comparison is restricted to cells reaching annotation. Missing,
   Unknown, Unassigned and Excluded references are not scored. Unassigned
   predictions reduce agreement. A class with no exact hit can reflect
   naming, resolution, reference error or a real miss. No calls are changed.
4. Use the [separate ID audit](GENERALIZATION.md#repeat-the-comparison) for
   harmonized classes, retention, within-group comparisons and losses before
   annotation. For this script use explicit Unknown or Excluded rather than
   blanks. Review weak groups, not just pooled agreement. Keep identifiers,
   cell tables, donor summaries and exports local.

在数据导入页展开高级设置，提供一列独立标签。CSV 首列是精确细胞编号，
不能重复或遗漏；无参考可填 Unknown。先固定类别口径，预测时不要用这列。
注释结果和中英文 Methods 报告可核对细胞数、同名比例和完全未匹配的类别。
保留细胞中的未分配预测也计入分母。只有保留细胞的标签，不能判断哪类在
过滤前损失最多。严格盲测应分开保管参考表和预测结果，结束后再按 ID 对照。

## Mac replay / 真实数据复核

Source based on `966edae`, Apple Silicon, Python 3.13.13. Eight RNA runs,
90,394 input cells. Steps 01 through 10, adaptive QC, default multi-tissue
cluster scoring, batch correction disabled. No droplet doublet step for
Smart-seq2 or the artificial B/monocyte pool. No protein, manual, study
or reference labels in inference. Default doublet filtering elsewhere.
Exact ID alignment including excluded inputs, no positional joins.
Replayed annotation on the same retained populations and clusters with and
without the reference column: **0 changed calls among 85,640**. This only
checks the annotation readout, not independence of upstream choices.

The table uses **harmonized** broad classes, not automatic name matching.
Eligible = input with a usable reference. Agreement = matching / eligible
retained. End-to-end = matching / eligible input. An abstention is not a
match. These are descriptive comparisons, not estimates of general accuracy.

| Reference | Input | Eligible | Eligible retained | Matches | Agreement | End-to-end |
|---|---:|---:|---:|---:|---:|---:|
| 10x B / monocyte enrichment | 12,697 | 12,697 | 12,548 | 12,372 | 98.60% | 97.44% |
| 10x T / NK enrichment | 18,594 | 18,594 | 18,303 | 18,235 | 99.63% | 98.07% |
| Myeloma protein, Po2C5 | 14,918 | 2,160 | 2,054 | 1,918 | 93.38% | 88.80% |
| Myeloma protein, Po4C4 | 7,786 | 1,017 | 994 | 934 | 93.96% | 91.84% |
| Breast tumor, study labels | 3,655 | 3,655 | 3,586 | 2,731 | 76.16% | 74.72% |
| Mouse pancreas, study labels | 1,961 | 1,564 | 1,552 | 1,511 | 97.36% | 96.61% |
| Mouse spleen, study labels | 1,718 | 1,697 | 1,694 | 1,582 | 93.39% | 93.22% |
| Lupus PBMC, study singlets | 29,065 | 24,673 | 24,275 | 21,483 | 88.50% | 87.07% |

- **Enrichment, not individual certification.** 10x Genomics, Cell Ranger
  1.1.0, [CD19+ B](https://www.10xgenomics.com/datasets/cd-19-plus-b-cells-1-standard-1-1-0)
  and [CD14+ monocytes](https://www.10xgenomics.com/datasets/cd-14-plus-monocytes-1-standard-1-1-0)
  (CC BY 4.0). Stack filtered hg19 matrices in that order, permute cells
  with NumPy default RNG seed 318, replace IDs and use a single sample.
  Of retained cells, 9,951/9,953 and 2,421/2,595 matched respectively.
  Compare separately with the earlier [T/NK inputs](DECISION_REVIEW.md).
  Physical enrichment and library are confounded. No new-donor claim.
- **Same-cell protein proxy.** [GSE284727](PROTEIN_REVIEW.md), two previously
  studied CITE-seq captures. Use hash singlets only, exclude ambiguous cells
  before looking at RNA calls. For each antibody subtract its capture median
  from log2(count + 1), then subtract the within-cell median. T: CD3/CD5,
  B: CD19/CD20, monocyte: CD14/CD64. Require both scores at least 1.5, the
  larger at least 2.5 and all opposing pair scores below 1.5. Give precedence
  to the [existing DC2 protein gate](../scripts/check_protein_review.py);
  compare it to broad DC, not subtype accuracy. Just 3,177/22,704 eligible.
  Scaling positive thresholds by 0.9, 1 and 1.1 (including the DC gate's
  scale argument) gave 3,360/3,592, 2,852/3,048 and 2,273/2,422 matches
  after filtering. This is a selected subset. Only 11 retained B references
  and 36 DC references. Captures are not independent patients.
- **Study comparisons, not truth.** [Sources and subsets](DECISION_REVIEW.md):
  Wu CID3921 and CID3941, Tabula Muris Smart-seq2 spleen and pancreas,
  Kang GSE96583. [Class definitions](GENERALIZATION.md#repeat-the-comparison):
  collapse myeloid in Wu, do not equate generic epithelium with malignancy.
  Map pancreatic immune calls to leukocyte and stromal calls to one class.
  Count broad DC together and collapse T and monocyte subtypes. In spleen
  all 48 retained author macrophages were called NK in one cluster; macro F1
  was only 0.655. Investigate via independent data, not relabeling to fit.
  Do not compare differently mapped rates as if from the same task.

八组复跑中，加入或隐藏参考列不改变固定分群后的任何预测。分选数据中类别
和原始文库重合，骨髓瘤蛋白门控只覆盖输入的 13.99%，作者标签也可能依赖
同一 RNA 信号。结果不等于全样本准确率或新供体泛化性能。小鼠脾脏作者标为
巨噬细胞的 48 个细胞都被标为 NK，说明整体一致率会掩盖整类分歧。

## Experimental assistant / 实验性助手

Ask “Can I validate my annotation with the same markers?” or “这次过滤
是否导致稀有亚群消失？”. Supported project questions cover cell identity,
selection, relative abundance, replication, transfer, marker contrasts,
mechanisms, doublet errors and cluster stability. This is rule-based intent
matching, not universal language understanding. For these questions the
default is local; explicit `/ask` with a model sends the question and fixed
check descriptions only. Do not type sensitive data. Model suggestions must
include all required checks. Allowed extras can add a local follow-up, never
new measurements. The app renders its own explanation and current evidence,
not the model's free text. No action or history update on this route.
Other questions follow the [ordinary assistant rules](RESEARCH_EVIDENCE.md).

One paired trial: eight fixed prompts, shuffled order and anonymous A/B
review before revealing providers. No model saw project values; local step
summaries only, no donor table in the initial run. One probe and eight
questions per provider, no retries. Single reviewer, no training-disjoint
claim. A full mark required a relevant limit and actionable check without
overstating evidence. An extra selection failed the exact-set metric even
when relevant. Raw explanations were graded privately, not shown in the app.

| Model | Exact set | Included core check | Full / partial / failed reasoning |
|---|---:|---:|---:|
| deepseek-flash | 2/8 | 7/8 | 5 / 2 / 1 |
| kimi-k3.2-flash | 5/8 | 8/8 | 5 / 3 / 0 |

The questions covered protein coverage, random cell splits, selective loss,
absolute expansion, stimulus versus library, conflicting atlases, missed
doublets and disease contrasts. One answer suggested genotype for cell
identity. Genotypes identify origin, not a cell type. Neither model fully
resolved batch confounding. **Post-test offline replay**, not a new blind
trial: 15/16 selections passed a bounded related-check policy, one fell back
locally. The design-only replay on labeled Kang singlets found eight shared
donors but one condition per library. Pairing alone does not separate those
effects. No measurement or explanation from the provider was used as fact.

两家模型各 8 道固定问题，另各 1 次连接检查。原始解释各有 5 题完整达标。
离线回放采用相关补充项白名单，15/16 组选项可用，剩余一次回退本地。
这是同批回答的回放，不是新增盲测成绩。模型不接触项目数值，软件负责核对记录、
指出证据局限。其他问题可能进入普通模型对话，不保证所有开放问题都被识别。
