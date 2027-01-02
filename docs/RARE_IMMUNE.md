# Rare immune cell review (experimental)

**Cell Types > Human immune · Rare review**. Use only on human immune cells
with broad gene coverage. Start from a project branch to compare against the
[unmodified reference](PBMC_REFERENCE.md). This option can add false positives.
It is not a classifier for whole organs, tumors, nonhuman data or targeted panels.

**细胞注释 → 人免疫细胞 · 稀有类型复核**。仅用于人免疫细胞，默认关闭。
建议先建分析分支。表格菜单中的“稀有细胞复核”列出原判、复核结果及检出标记。
DC 和单核细胞证据冲突时保留原判；若大类变更则清空旧亚型。
模型分数只对应原预测，不能当作复核后标签的正确率。
未检出不代表不存在。请结合组织来源、独立蛋白证据和供体重复核实。

## What changes

This page describes **General**, the default. For blood, lung/airway or
intestine, see [experimental myeloid detail](MYELOID.md). Its predictions
and evidence are separate from the original subtype.

- `celltypist_label`: broad call at 0.5. Both immune models run per cell,
  with no voting. Scores, raw predictions and the runner-up remain available.
- `cell_type`: final broad call. A reassignment sets the reported subtype
  to Unknown, not a new inferred subtype. Panel names are evidence, not subtype calls.
- `rare_review.csv`: only changes and flagged conflicts, omitted when empty.
  A monocyte conflict **keeps** the DC call. The full table is
  `celltypist_evidence.csv`; `reference_model.json` records panels, missing
  genes, disabled rules, model checksums and training/runtime versions.

## Rule boundaries

On the general human immune path only, with sufficient gene coverage and no
restricted panel, review also checks [granulocyte evidence](LOW_RNA.md) for
Monocytes, Macrophages, Mono-mac or MNP without a prior rare rule or a DC
subtype veto. This check never resolves Unknown. It uses RNA evidence, not
an independent protein label. The atlas transfer path has its own guards.
See the [sorted-cell comparison](ACCEPTANCE_030.md) for new conflicts.

仅在人免疫通用复核、物种和覆盖符合要求时，新增粒细胞证据检查。
限已有单核或巨噬类标签且没有其他稀有规则或 DC 亚型冲突的细胞，
不改判未知类型，不把 RNA 复核称为独立真值。图谱迁移另有约束。

[immune-review-v1](../src/scatelier/engine/shared/rare_immune.py) uses
log1p counts per 10,000 from counts or the validated reference input.
Gene hits are nonzero values; strength is their sum. These thresholds are
local heuristics, not published clinical cutoffs. Only consider targets
suggested by a top or second broad prediction or the raw fine prediction.
Require one unambiguous program. No donor, cluster majority, known reference
label or study ID participates in these decisions.

- DC candidates need an unresolved or compatible myeloid call and at least
  two antigen presentation markers. cDC1 requires three hits including CLEC9A
  or XCR1; migratory DC requires three including LAMP3. pDC requires four
  including CLEC4C and LILRA4.
- cDC2 requires CD1C or CLEC10A, strength at least 3 and at least three hits
  (two with a DC2 fine prediction). Reject when possible hits reach six
  monocyte, three macrophage, two B or two mast markers. Count missing genes
  as possible hits for these exclusions. DC vs monocyte calls within a score
  gap below 0.25 with CD14 and at least five monocyte hits are flagged unless
  the assigned subtype is DC1 or migratory DC. They are not overturned.
- Mast recovery requires an unresolved, ILC or granulocyte call, three hits
  including TPSAB1 or TPSB2 and strength at least 9. Plasma recovery requires
  an unresolved or B-lineage call, three hits including MZB1 and either JCHAIN
  or TNFRSF17 and strength at least 6.
- Require at least 60% of the genes in each relevant panel. Skip affected
  rules if coverage or exclusion evidence is inadequate. Reject review if
  no positive rule is available. Marker absence can also reflect dropout.

Biological context: [Villani et al.](https://doi.org/10.1126/science.aah4573),
[Cytlak et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447982/),
[lung mast cells](https://doi.org/10.3389/fimmu.2023.1151754) and
[human plasma cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC10391632/).
The application uses [CellTypist](https://github.com/Teichlab/celltypist/blob/main/celltypist/classifier.py)
directly. [SingleR's pruning](https://github.com/SingleR-inc/SingleR/blob/master/R/pruneScores.R)
illustrates uncertainty handling; scAtelier does not run or reproduce that algorithm here.

## Held-out checks

35,852 cells, 35,580 evaluable for DC. Frozen rule logic and matched model
inputs. These four evaluation subsets were excluded from developing the rule
thresholds. This is not a prospective trial. Published RNA atlas labels are
not independent assays, and overlap with upstream classifier training is
not excluded. DC includes pDC. The original reference and review use the
same cells. TP/FP count calls agreeing/disagreeing with the reference.
Unknown predictions count as misses on positives. Unlabeled references are excluded.

| Data | Cells | DC reference | TP/FP before | TP/FP after | DC F1 (%) | Mast F1 (%) | Plasma F1 (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 10x v3 blood | 5,247 | 163 | 139/11 | 141/13 | 88.82 to 88.96 | n/a | n/a |
| Barbry_Leroy_2020 airway/nose | 4,044 | 624 | 373/6 | 382/6 | 74.38 to 75.49 | 98.11 to 100 | 94.03 to 94.81 |
| Teichmann_Meyer_2019 lung | 8,128 | 734 | 609/295 | 612/295 | 74.36 to 74.59 | 92.40 to 93.10 | 92.31 to 92.31 |
| Pediatric_IBD gut | 18,433 | 358 | 232/30 | 254/38 | 74.84 to 78.15 | 97.89 to 99.11 | 95.73 to 95.87 |

- [10x PBMC v3](https://www.10xgenomics.com/datasets/5-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-with-cell-surface-proteins-v-3-chemistry-3-1-standard-3-0-2):
  full filtered matrix, RNA only. Match [ADTnorm](https://doi.org/10.1038/s41467-025-61023-6)
  [protein reference](https://github.com/yezhengSTAT/ADTnorm/tree/142ac08274083a91bf27a8c437042ad2447a4f5f/data)
  by nine antibody counts and total ADT depth, unique one-to-one,
  unchanged after shuffling; 272 undefined. DC precision fell 92.67% to
  91.56%. These labels cannot establish mast or plasma performance.
- [HLCA core](https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0):
  all immune cells of each named study, raw counts. Level 3 dendritic/mast
  labels and finest-level plasma labels. Across 10 and 6 distinct donors,
  equal-weight DC F1 went from 75.55 to 76.58 and 75.57 to 75.77 respectively.
  Eight donors improved and eight tied. Lung precision remains only 67.48%.
- [Gut atlas](https://doi.org/10.1038/s41586-021-03852-1): Pediatric_IBD,
  Myeloid, T cells, B cells and Plasma cells; log1p CP10K. DC reference:
  cDC1, cDC2, pDC or Lymphoid DC; mast includes CLC+ Mast cell.
  DC precision fell 88.55% to 86.99%. One of seven sample-prefix groups
  regressed; these prefixes are not verified donors.
- No pDC F1 improvement in these three tissue subsets (18, 5 and 50 pDC
  references). Some groups are small. Do not infer general superiority.

Development and regression inputs, **not** new holdouts: [Hao PBMC](https://doi.org/10.1016/j.cell.2021.04.048),
10x Next GEM, other HLCA studies, adult/pediatric gut and
[GSE115006](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115006).
The last is a sorted-population check, not single-cell truth.
A discarded conflict veto reduced DC F1 on a blood split (74.60 to 72.87);
keeping original calls restored 74.60. Stronger macrophage exclusions
reduced extra false positives from 42 to 5 on the gut regression subset.

## Repeat the comparison

Run this mode on the same preselected cells without feeding their reference
labels into the classifier. Export the full evidence table, then independently
prepare a CSV with exact `cell_id`, `target` (DC, Mast, Plasma, Other,
unlabeled) and optionally `donor`. Include every input cell exactly once.
Use Other only for known negatives. A task requires at least one positive.
An absent or ambiguous reference must not be silently treated as negative.

```sh
python scripts/validate_rare_immune.py celltypist_evidence.csv reference.csv
```

The script checks IDs and reports aggregate paired counts, precision, recall
and F1 (fractions). Donor means include donors with a positive reference for
the task; pooled metrics also count false positives in negative-only donors.
Do not commit patient records, cell-level exports or model weights.
