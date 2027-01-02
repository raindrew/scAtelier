# Sample review (experimental)

In **Cell Types > Human immune · Atlas review**, open **Sample review** or
ask "How reliable are my labels across donors?" Start with confirmed human
immune subsets. A warning prompts inspection of cell selection, RNA depth and
reference labels; it does not identify the tissue or remove cells.

**细胞类型 > 人免疫细胞 · 跨组织图谱复核 > 分样本复核**。先看哪些样本可能混有
非免疫细胞，再看两类参考各覆盖多少细胞。支持度与同名一致率相差较大时，
核对命名、测序深度和独立蛋白证据。只覆盖一类时，不能评估区分两类的准确率。
可问本地助手“我的髓系注释跨供体校准怎么样？”候选分数仅作比较，不替换原分或标签。
Brier 误差越低，分数越接近该对照的实际一致情况；这并不证明对照本身正确。

## Inputs and safeguards

- After prediction, one row in `sample_review.csv` per nonmissing `sample`
  or `sample_id`. Conflicting aliases or no group information suppress this
  table. Ungrouped cells still contribute to global counts. Keep the CSV
  private: it contains sample names. Assistant summaries use aggregates.
- Check the [RNA panels](../src/scatelier/engine/shared/immune_transfer.py).
  Require complete leukocyte and myeloid panels. A complete epithelial,
  stromal or vascular panel must have at least two detected genes and a
  strictly greater sum of log1p counts per 10k than both immune panels
  combined. Skip incomplete panels. Withhold [support](LABEL_RELIABILITY.md)
  for such cells; do not change calls. Flag a possible mixture at 20 or more
  such cells **and** at least 10% of that sample. Neither a negative result nor
  a high support score establishes immune identity.
- Supply one independent, harmonized reference column: `protein_class`,
  `reference_cell_type` or `reference_label`. Only cells with pooled support
  and usable labels enter this comparison. Use exact `Monocytes` and
  `Macrophages` names. Leave unavailable entries blank. Other named classes
  count as mismatches but never train the two-class diagnostic. A gap flag
  requires at least 20 comparisons and an absolute difference of at least
  ten percentage points between mean support and exact agreement.
- For donor evaluation, supply complete, consistent donor metadata
  (`donor`, `donor_id`, `patient`, `patient_id`, `individual`, `subject`
  or `subject_id`). A library is **not** assumed to be a donor. Require
  at least four donors with at least 20 comparable two-class cells each.
  Keep all libraries of the same individual together. Do not mix unrelated
  tissues or protocols just to reach the minimum.

## What the candidate means

The [diagnostic](../src/scatelier/engine/shared/sample_reliability.py) holds
out one whole donor at a time. On the remaining donors, compare pooled,
reference-only and broad scores against the binary event "retained label
matches reference". Brier loss is the mean squared difference from this event.
Give each donor equal weight. Switch to the lowest qualifying loss only with
at least 0.005 mean improvement over pooled and a win on at least two thirds
of training donors. If at least two thirds show signed mean residual above
0.05 in the same direction, add half the mean residual (bounded by ±0.15)
and clip to [0, 1]. These are inspection heuristics, not fitted universal cutoffs.
Require 20 references of **each** class in training, otherwise retain pooled.
Omit the trial if no fold qualifies. Report improvements and regressions
including unchanged folds in the denominator. Table errors are per sample;
overall errors are donor means. No selected score is applied to new cells.

## Checks on public data

Local comparison against `aa86650`, using the same models, human counts,
and a single constant cluster. Predictions and scoring rules were frozen
before opening the evaluation labels. Kidney was a second lock after adding
out-of-vocabulary reporting. All **68,816** cell IDs and calls matched the
baseline. The guard withheld support on 17 additional cells. This tests
annotation and reporting, not the entire preprocessing pipeline.

| Input | Cells | Possible mixture / groups | Comparable references (mono / macro) | Same name | Mean support |
| --- | ---: | ---: | ---: | ---: | ---: |
| Respiratory failure, lavage | 26,736 | 0/4 | 230 / 186 | 232/416 (55.8%) | 90.7% |
| Breast cancer | 18,008 | 0/10 | unavailable | n/a | n/a |
| Liver | 5,007 | 3/3 | 532 / 1,293 | 1,664/1,825 (91.2%) | 93.6% |
| Skin | 9,424 | 3/3 | 0 / 582 | 565/582 (97.1%) | 95.3% |
| Kidney | 9,641 | 2/2 | 0 / 223 | 36/223 (16.1%) | 92.6% |

- [GSE234918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234918),
  10x CITE-seq: first lavage samples GSM7476471, GSM7476472, GSM7476476,
  GSM7476480. RNA only for inference. Per library, median-center log2(ADT+1)
  within cell, percentile rank each antibody. Require CD14 and CD64 >=0.60,
  CD11b >=0.50 and CD1c, CD3, CD19 and CD56 each <0.85. Macrophage-like:
  CD206 and CD163 both >=0.70. Monocyte-like: both <0.50, CD62L >=0.65
  and CD169 <0.65. Only 416 of 488 proxy-labeled cells had pooled support.
  Adding the labels back to the run produced byte-identical cell evidence.
  All four donors showed large gaps. Mean Brier loss decreased from 0.3235
  to 0.1593 in four-donor cross-validation. Selecting and adjusting only on
  the previous four development donors (GSM7476470, GSM7476473, GSM7476474,
  GSM7476478) gave 0.1629 on these new donors, lower for each donor.
  Across **all** proxies, including unscored and unassigned cells, only
  68/290 monocyte-like cells had the same label (187 were called macrophages
  and 35 were unassigned), versus 188/198 macrophage-like cells.
  **Same study, not independent replication across studies.** Antibody gates
  are proxies, not sorted truth. One of four development donors worsened in
  the earlier cross-validation. Do not infer an accuracy gain.
- [GSE192935](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE192935):
  human breast cancer cohort, grouped by orig.ident. The Tissue column
  distinguishes blood (1,461 cells, one group), lymph node (13,142, five)
  and tumor (3,405, four). No paired target used.
- [Tabula Sapiens](https://doi.org/10.1126/science.abl4896),
  [files v5](https://doi.org/10.6084/m9.figshare.14267219.v5): full raw_counts
  layers of TS_Liver, TS_Skin and TS_Kidney. Group by donor and platform
  (10x, Smart-seq2); 2, 2 and 1 donors respectively. Use explicit monocyte and
  macrophage ontology labels only for the table. Author labels are not
  independent protein measurements. Including all remaining labels as
  outside-family references adds 292, 50 and 5 comparisons, respectively.
  Counting all author macrophage labels, not just those with pooled support,
  exact matches were 1,258/1,381 in liver, 644/846 in skin and only 55/321
  in kidney (188 called monocytes). Liver monocytes matched in 459/612 cells.
  **Skin and kidney cover one reference class only.** Despite the mixture
  warnings, 260 author nonimmune liver cells, 5 skin and 5 kidney still
  received reference support. Never use this screen to purify a tissue.

The assistant checks saved count consistency locally. No external model
requests or individual study records are required for the regression tests.
