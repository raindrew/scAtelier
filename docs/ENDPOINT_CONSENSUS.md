# Cross-tissue endpoint review (experimental)

**人免疫细胞 · 跨组织图谱复核**。默认注释方法不变。逐细胞表中 `consensus`
表示在单核、巨噬之间改判，`recovered` 表示由未分配变为暂定标签。
对照 `axis_before`、最终标签和独立蛋白；不能把模型一致当成实测准确率。
肺气肿与肾癌样本的同名召回仅小幅提高，部分供体退步。固定组织肺癌中
单核细胞仍大面积漏判。不要用来删细胞、诊断或直接估计组织细胞比例。

Only in [human immune atlas review](IMMUNE_TRANSFER.md), after the
[axis](MYELOID_STATE.md) and [retained-label audit](LABEL_RELIABILITY.md).
Use selected human immune subsets. Whole-tissue inputs below are stress
tests. No new model downloads. No query tissue, donor, reference labels,
proteins, cluster votes or neighboring cells enter these four fits.
They **share RNA** with the upstream models; they are not independent assays.

## Inspect a decision

- Keep the upstream call if any scope marker is missing or less than 90%
  of the 119 axis genes are available. Require 15 detected genes per cell,
  no explicit rare rule, no structural flag and a retained transfer decision.
- Switch a named endpoint only on a direct axis disagreement with existing
  label support. For a previously unassigned candidate, require an untouched
  Unknown, broad endpoint score in [0.10, 0.50), at least two myeloid hits,
  fewer than three hits each in stromal, vascular, epithelial, B and TCR
  panels, matching axis winner, support >=0.60 and >=3 cohort votes.
  Do not undo an explicit rejection.
- Require corroboration by the fine or lung reference. For the proposed
  endpoint, four logistic scores must average >=0.65 with minimum >=0.40.
  This allows one model to lean against the call. Neither statistic is a
  calibrated probability. Missing values are not zero.
- In `celltypist_evidence.csv`, inspect `axis_before`, `axis_prediction`,
  `endpoint_mean`, `endpoint_min`, `axis_review`, `cell_type`.
  `consensus` switches endpoints; `recovered` is a **provisional** assignment
  from Unknown. Other `revised` rows are earlier axis refinements. Prior
  subtype and retained-label support no longer apply to changed rows.
  Original prediction scores describe their own models, not the final call.
  Failed Unknown proposals are not exposed as accepted evidence.

## Fitting

Fit each study separately. Counts below are monocyte / macrophage after
the detection filter. Groups are sample or library identifiers, not
necessarily unique donors. Earlier project evaluations of these sources
are now development evidence, **not** tests of this revision.

| Study | Groups | Counts | Source of development labels |
|---|---:|---:|---|
| bal | 4 | 348 / 416 | [GSE234918](SAMPLE_REVIEW.md), lavage ADT proxies, GSM7476470/73/74/78 |
| esca | 7 | 1,357 / 4,818 | [GSE154763](MYELOID_STATE.md), ESCA MajorCluster Mono/Macro |
| lu | 52 | 472 / 3,515 | [GSE131907](LABEL_RELIABILITY.md), original 24k subset, author labels |
| rcc | 2 | 628 / 590 | [GSE303868](LABEL_RELIABILITY.md), renal tumor ADT proxies, GSM9137109 and GSM9137111 |

Fit panels are distinct from axis fitting cohorts, but not from all prior
audits. ESCA also contributed to the label-support work. Proxy gates may
be wrong. The included JSON contains aggregate counts and coefficients,
not individual observations. To refit from harmonized panels, provide a
CSV with `study,group,target` (study keys above; Monocytes or Macrophages),
plus all columns in `myeloid_state.GENES` as log1p counts per 10k (library
size before gene selection). Normalize each row to unit L2 norm. Weight
cells by inverse square root of group-by-class count, rescale each class
to half the included cell count, logistic regression C=2. Expect numerical
variation with solver versions. The shipped reference is checksum pinned.

```sh
PYTHONPATH=src python scripts/fit_myeloid_consensus.py panel.csv new-reference.json
PYTHONPATH=src python scripts/check_myeloid_state.py celltypist_evidence.csv reference.csv
```

Match one unique `cell_id` per row in both files; `target` is Monocytes,
Macrophages, other or unlabeled. Use unlabeled for unassessed cells.
The evaluator's before column is pre-axis. For the comparison below use
two S10 exports keyed by cell ID, baseline commit `2840458` vs candidate.
Only `consensus` and `recovered` should differ across the axis step. With
[SCimilarity](EMBEDDING_ATLAS.md) enabled, its input `deep_before` is the
output of that step. Audit the separate atlas step against `cell_type`.

## Paired Mac results

Annotation only, identical RNA and placeholder cluster, all rows retained.
Comparisons use **exact endpoint names**, not proof of cell identity.
For CELLxGENE, map ontology labels ending in monocyte or macrophage;
denominator includes all such reference cells even if unassigned.
Other names may hide related subtypes. Do not pool across tissues.
No prior local development use of the new comparison panels was identified;
overlap with upstream third-party pretraining cannot be excluded.

For a second holdout, freeze rules, RNA inputs and then predictions before
scoring. Use CELLxGENE raw counts (X if raw absent), gene symbols, and
all cells except renal cancer: take the lowest 48,000 SHA-256 hex digests
of the 270,855 UTF-8 cell IDs, then restore input order. The disease and
tissue breakdowns are descriptive subsets, not extra independent tests.

| Panel | Matched rows | Monocytes before to after / reference | Macrophages before to after / reference |
|---|---:|---:|---:|
| [Alveolar, 3' v3](https://doi.org/10.1016/j.immuni.2023.01.032) | 35,699 | 7270 to 7284 / 8823 | 3404 to 3427 / 3662 |
| Pulmonary emphysema only | 22,789 | 3735 to 3741 / 4248 | 1184 to 1191 / 1367 |
| [Renal cancer study, 5'](https://doi.org/10.1016/j.ccell.2022.11.001), all sites | 48,000 | 3548 to 3553 / 3817 | 2011 to 2031 / 4214 |
| Kidney only | 34,166 | 282 to 282 / 484 | 1866 to 1882 / 3898 |
| Nonpapillary RCC, kidney only | 29,874 | 220 to 220 / 417 | 1821 to 1836 / 3350 |
| [Archived lung cancer, Flex v1](https://doi.org/10.1101/2024.11.01.621259), initial blind run | 35,954 | 14 to 10 / 1343 | 4037 to 4037 / 4611 |

- Alveolar: 20 switches corrected, 17 harmed. Of 46 provisional calls,
  34 matched. Monocyte matches rose in four donors and fell in two.
- Renal study: two switches corrected and two harmed; 25 of 36 provisional
  calls matched. Kidney macrophage precision was 1866/2221 to 1882/2239;
  matches rose in six donors, fell in one and tied in five. Kidney monocyte
  precision was poor and fell slightly (about 19.8% to 19.6%).
- Flex: none of nine switches matched. Four lost a prior match. A **post hoc**
  missing-scope-panel safeguard now skips this review (KRT18 absent).
  Replay restores 14/1343; it does not solve this failure. Do not count
  the corrected replay as a fresh blind test.

### Paired protein checks

RNA predictions and gate rules were frozen before comparison. Protein
gates are proxies, not curated lineage truth. Unselected cells are not
automatic negatives.

- [GSE316782](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316782):
  78,635 RNA/ADT rows, lung and lymph node. Verify unique ordered IDs
  after normalizing the terminal metadata suffix -1 to .1. Rank supplied
  protein values by patient. Require CD14 and FCGR1A >=.80, ITGAM >=.60,
  CD3/CD19/NCAM1 <.80 and CD1C <.85. Mono-like: SELL and CLEC12A >=.60,
  SIGLEC1 <.60 and CD163 <.70. Macro-like: SIGLEC1 and CD163 >=.70,
  SELL and CLEC12A <.60. Both versions: 10/19 and 274/302. Ranking
  within patient and site instead gives 20/67 and 197/223. No primary
  positives among initial changes; missing scope markers now block changes.
- [GSE207438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207438):
  GSM6287635, 1,928 kidney/blood rows. **No eligible paired positives**
  under the fixed gate. Excluded, not evidence of kidney accuracy.
- [GSE183716](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183716):
  13,259 PBMC rows, four files. Median-center log2(1+ADT) per cell,
  rank by library. CD14 >.85, CD11c >.75, CD3/CD19 <.60, CD56 <.70:
  1379 to 1380 / 1435. Either endpoint called in 0/1282 lymphoid controls
  in both versions (any CD3/CD19/CD56 >.90, CD14 and CD11c <.50).
  These checks do **not** demonstrate improved protein-level identity
  in diseased lung or kidney.

### Earlier panels

The first RNA-only comparison preceded provisional assignment. The
following are **development replays**, not fresh tests of the final rule:
[mature kidney](https://doi.org/10.1126/science.aat5031), 7,803 cells,
monocytes 778 to 782/930 and macrophages 66 to 67/87;
[renal cancers and adjacent tissue](https://doi.org/10.1073/pnas.2103240118),
29,129 cells, clear-cell macrophages 2851 to 2898/4186. No change in
[Smart-seq2 lung study](https://doi.org/10.1038/s41586-020-2922-4)
(9,409 rows) or [MARS-seq myeloma](https://doi.org/10.1038/s41591-018-0269-2)
(54,753 rows): coverage below 90%. Counting unchanged ineligible inputs
as successful generalization would be misleading.

CELLxGENE Discover H5AD version IDs, in source order:

| Input | Version |
|---|---|
| Alveolar | `798eff30-642d-438d-8df7-9db4ced968ed` |
| Renal cancer | `8784de63-bec2-49ae-b147-8f16108cecce` |
| Flex | `4ca422ae-e4ad-4884-9073-7c3799cd9143` |
| Mature kidney | `281f6735-10c8-492e-be93-ccdc5b3d0170` |
| Clear-cell | `f77a9049-7cbe-477d-8d3f-b417bba03147` |
| Adjacent | `7230d258-d920-4b9c-82ce-792736b5cc01` |
| Chromophobe | `36f72651-4bac-4dd3-9a9b-9a0c5d55fcf1` |
| Smart-seq2 | `c0ee0004-7bd1-4986-9b66-8a9d3593c0e6` |
| MARS-seq | `1b8f0df0-483f-48c7-8d5e-f6becd47b680` |
