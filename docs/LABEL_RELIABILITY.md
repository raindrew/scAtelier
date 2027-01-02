# Retained-label review (experimental)

In **Cell Types > Human immune · Atlas review**, use the review table to
prioritize checks, not to delete cells. Ask "Which annotations need review?"
The local assistant compares saved counts with the composition and model
fingerprints. No remote model is required. This is not a mixed-tissue classifier.
Previously saved projects without this audit are not rescored automatically.

**细胞类型 > 人免疫细胞 · 跨组织图谱复核**：仅用于已确认的人免疫细胞。
在逐细胞表看优先复核原因，或问助手“哪些注释需要复核？”。
低支持、对参考组织敏感、分选对照分歧是复核提示，不能据此删细胞或改判。
暂不评分不代表低质量；先查免疫细胞范围和测序深度。支持度不是准确率。
如有独立参考，请在相同细胞上按供体和组织核对。肾癌的两个文库中，综合
分数与蛋白代理标签的一致性偏差反而增大；不要将此分数视为通用概率。

The historical numbers below describe the original guard. See the
[sample audit](SAMPLE_REVIEW.md) for checks with the additional structural guard.

## What is scored

- After the [RNA state axis](MYELOID_STATE.md), only previously explicit,
  retained Monocytes or Macrophages with a non-DC axis position are eligible.
  This layer never changes calls, subtypes or the axis. No cluster, protein,
  phenotype, sample ID or reference metadata is a predictor.
- `scope`: withhold support if **both** leukocyte and myeloid panels in
  [immune_transfer.py](../src/scatelier/engine/shared/immune_transfer.py) have
  fewer than two detected genes, or if a complete structural panel dominates
  (see [sample review](SAMPLE_REVIEW.md) for the rule and updated stress tests).
  Weak or missing signals may reflect depth.
  Do not assume that passing this check confirms immune identity.
- `label_support`: estimated agreement with development cohort labels.
  Predictors: oriented clipped logit of axis position, oriented vote fraction,
  signed fine subtype score and matching broad score (0.5 otherwise).
  `cohort_spread` is the range over six leave-one-cancer-out fits, not a CI.
- `pooled_support`: only when the original broad call equals the retained call.
  Average the model logit and the logit of the original score clipped to
  [0.0001, 0.9999], then apply the sigmoid. This is a heuristic to limit
  either model's influence, not independent evidence. It does not suppress flags.
- `gate_contrast`: cosine similarity difference to positive vs negative
  sorted RNA, averaged over pairs. Require all 30 panel genes in the feature
  list and at least three detected per cell. Positive is closer to the double
  positive gate. **Both gates are macrophages.** This is neither a measurement
  of the query's proteins nor a monocyte classifier.
- `label_check` is exclusive: scope first, then `gate` for a monocyte call
  opposed by a macrophage axis proposal and contrast >=0.05, then `low`
  for reference support <0.70, then `shift` for spread >=0.10. These are
  inspection thresholds. No flag does not certify a label. Axis disagreements,
  DC conflicts and insufficient coverage are reported separately.
- Supply exactly one harmonized reference column (`protein_class`,
  `reference_cell_type` or `reference_label`); leave missing values blank.
  Only after annotation, compare mean pooled support to exact name agreement
  on the **same** reference-covered, pooled cells. A gap of at least 10
  percentage points prompts review; fewer than 20 prompts caution. Neither
  is a hypothesis test. Different ontologies or dependent labels also produce
  gaps. Do not infer accuracy or generalize to unmeasured cells.

## Reference construction

[Fit script](../scripts/fit_label_reliability.py), frozen model
`myeloid-reliability-v1`, SHA-256
`5ccc1fd0282f5693303daa8dcfee73db0692ae28f9d14f5cdea308684effd778`.

1. [GSE246421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246421):
   rheumatoid arthritis, nine matched BXN tissue pairs, FACS CD206+CD163+
   and CD206-CD163- macrophages. Exclude fluid. Use first numeric column of
   the three-column deposited gene files as relative weights, normalize over
   the full library to log1p CP10K, then select the 30 symbols in
   [GENES](../src/scatelier/engine/shared/annotation_reliability.py).
   Map Ensembl IDs via the GSM9137113 feature dictionary only, not query
   expression. Do not assume the column is TPM. Inputs: pair, gate
   (positive/negative), gene columns. Subtract within-pair unit vectors.
   This is a bulk contrast, not per-cell protein truth.
2. [GSE154763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154763):
   reuse six previous axis evaluation cohorts as **development** data.
   ESCA, kidney, UCEC, OV, THCA and PAAD: 37,280 retained scored calls,
   40 sample groups. Use the S10 cell evidence columns plus unique cell_id,
   cohort, sample and harmonized target (Monocytes, Macrophages, DC, pDC,
   Mast cells). Fit agreement by logistic regression with equal total
   weight per cancer and equal weight per sample within cancer (C=0.05).
   Withhold each cancer in turn. On 36,411 same-broad calls, mean of six
   held-out ten-bin ECEs: original 0.1218, reference 0.0631, pooled 0.1023.
   The sorted contrast was kept separate, not fitted as a predictor.

## New study checks

RNA only, S10 with a single placeholder cluster, frozen model and cell-ID
joins. No QC or clustering selection in this test. Compare every original
evidence column against main at `3f613fb`. Freeze predictions before reading
comparison labels. The first six inputs informed pooling. HCC and RCC C
tested that change and informed the scope safeguard; those eight inputs
were then replayed with the safeguard. **Only RCC D** was held out through
that revision. Libraries in the same study may share donors. No guarantee
of disjointness from third-party pretraining. Changes to assistant reporting
were tested separately after unblinding.

| Input | All | Scope withheld | Assessed | Review | Compared scores | ECE broad / pooled | Brier broad / pooled |
|---|---:|---:|---:|---:|---:|---|---|
| Lung | 24000 | 91 | 4108 | 512 | 3694 | .0218 / .0126 | .0378 / .0352 |
| CRC | 16000 | 68 | 1466 | 366 | 0 | n/a | n/a |
| RA | 14086 | 0 | 2 | 0 | 0 | n/a | n/a |
| IBD | 4382 | 1 | 124 | 44 | 61 | .0970 / .0637 | .1303 / .1193 |
| RCC A | 5555 | 13 | 288 | 27 | 57 | .0241 / .0206 | .0223 / .0197 |
| RCC B | 8813 | 84 | 1644 | 178 | 182 | .0110 / .0081 | .0068 / .0050 |
| HCC | 16000 | 730 | 3582 | 290 | 0 | n/a | n/a |
| RCC C | 25494 | 78 | 7447 | 1427 | 371 | .2494 / .2579 | .2722 / .2818 |
| RCC D | 25170 | 84 | 7519 | 1501 | 337 | .2198 / .2413 | .2628 / .2661 |

All 139,500 original cell calls retained. These are **conditional**, cell-weighted
agreement diagnostics, not accuracy on the whole input. The target is an author
label or protein proxy, not verified identity. Never pool these ECEs as a universal
error rate. For RNA-only mixed tissues, select the lowest SHA-256 cell IDs
(UTF-8, no salt) and restore matrix order. Use all cells in the other inputs.

- [Lung adenocarcinoma GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907):
  24k of 208,506. After freezing predictions corrected the field name to
  Cell_subtype and mapped the author's abbreviations: Monocytes vs mo-Mac,
  Alveolar Mac and Pleural Mac. Whole endpoint matches: 404/476 and 3190/3518.
  Among assessed endpoints 95/455 flagged vs 78/3286 unflagged disagreed.
  A broader sensitivity analysis includes other named types as mismatches,
  excluding Undetermined and Microglia/Mac: n=3775, ECE .0356 to .0299.
- [CRC GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465)
  16k of 63,689; [HCC GSE149614](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614)
  16k of 71,915. Broad myeloid labels only. In HCC the safeguard withheld
  728/1384 non-myeloid and 2/2928 myeloid calls. **656 non-myeloid remained
  scored**. In CRC the respective counts were 59/79 and 9/1455. Stress
  tests only; never substitute this method for whole-tissue annotation.
- [RA GSE303539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303539):
  15 baseline synovial libraries, scope only. No paired truth.
- [IBD GSE284775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284775):
  BD Rhapsody, mesenteric lymph nodes. Use singlet SampleTags. For this and
  RCC, median-center log2(ADT+1) within cell, percentile rank within sample
  tag (RCC: library, removing hash columns). Require CD14 and CD64 >=.60,
  CD1c <.85. Compare CD206 and CD163 both >=.70 vs both <.50. Only 66 cells
  reached scoring with these gates, including six double positives. The
  negative gate is **not** monocyte truth.
- [RCC GSE303868](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303868):
  treated ex vivo renal tumor fragments, 10x CITE-seq, GSM9137113, GSM9137143,
  GSM9137109, GSM9137111 respectively. Additionally require CD3, CD19, CD56
  each <.85, CD11b >=.50 and CCR2 >=.65 on the double-negative side.
  A and B had only one scored negative each. C and D showed substantial
  overconfidence. On D, agreement with the two proxy gates was 74/317 and
  184/295 across all gated cells. Among comparable pooled cells mean support
  91.0% vs agreement 231/337 (68.5%). Disagreements in assessed cells were
  25/70 flagged and 89/290 unflagged. This revision **does not resolve**
  that domain shift. Rerunning D with reference labels attached produced
  the identical prediction table.

For reproducible aggregate comparisons use
`python scripts/check_label_reliability.py celltypist_evidence.csv reference.csv`.
Provide exactly one row per cell_id with target Monocytes, Macrophages,
other (known mismatch), or unlabeled (excluded). It preserves string IDs,
rejects incomplete joins and reports ten equal-width bin ECE and binary
Brier on identical cells. The local audit used the same gates and no
external language-model API. No individual records are distributed.
