# Atlas mapping and co-expression

**使用范围**：图谱只用于人免疫细胞的组织或跨组织复核。通用模式不补注。
双细胞共表达分位不是概率，不单独触发过滤。联合判定默认参与过滤，可在
过滤步骤关闭；仅提示的细胞不会因此被删除。下列结果是本机逐细胞比较，
不同来源的标签不能当作独立金标准，尤其不能将所列数据合并成临床准确率。

## Human atlas (atlas-v1)

A local comparison with a separately derived reference, not a remote service
or an independent experimental modality. Select a matching tissue or
cross-tissue review in the experimental human rare immune mode. General is
unchanged. Incomplete tissue panels stop before either model is loaded;
a missing atlas gene disables only this mapping if tissue review can proceed.
Filtering out low-detection genes can cause this. Keep the original data and
check the gene symbols before changing filtering.

- [Joseph et al.](https://doi.org/10.1002/path.5751), human prostate leukocytes,
  [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/collections/4b54248f-2165-477c-a027-dd55082e8818),
  [versioned input](https://datasets.cellxgene.cziscience.com/e2921723-50a9-4b84-a8b5-96cf178c6f1e.h5ad).
  Training only, not a benchmark. Follow [attribution](../THIRD_PARTY_NOTICES.md).
  Run `python scripts/fit_dc2_atlas.py leukocytes.h5ad refit.json` on the pinned
  input. The script checks SHA-256 before reading. Compare with
  [atlas_v1.json](../src/scatelier/engine/shared/atlas_v1.json).
- Ten author populations including DC1, DC2, pDC, two monocyte populations,
  B, mast and three other myeloid populations. The 118 shared features
  use the existing panels without MRC1. Rank each donor's average log1p
  CP10K within population (at least five cells), rerank the median ranks
  across donors (3 to 9 per population, 9 for DC2). Only aggregate ranks,
  gene names, class names and donor counts are shipped.
- [Mapping](../src/scatelier/engine/shared/dc2_atlas.py) uses the same genes
  on eligible cells with at least eight detected. Require a unique top
  Spearman correlation of at least 0.25. `atlas_margin` is DC2 minus the
  nearest other correlation, not a probability. `atlas_label` is a match,
  not a reassignment. Inspect `pre_atlas_label`, `atlas_applied` and
  `rare_rule` in the evidence CSV.
- [Refinement](../src/scatelier/engine/shared/myeloid.py) follows the
  [existing tissue and sorted rules](PAIRED_VALIDATION.md). Only unresolved
  DC, Unknown, DC precursor, MNP and Mono-mac with no prior rule or
  reassignment qualify. Require DC-like or unresolved myeloid fine prediction,
  DC2 atlas and tissue support, sorted margin >0.05, two APC and two myeloid
  genes, two core genes including CD1C or CD1E, fewer than three resident
  hits and no competing marker. With three macrophage hits require a DC2
  fine prediction or sorted margin >0.35; above three require >0.35.
  Do not change resolved monocytes, macrophages or prior DC2. The separate
  [boosted-tree check](DC2_AUDIT.md) runs afterwards and never votes.

## Paired annotation checks

Mac, compared with 2b8621f. S10 used RNA without author labels as predictors.
Joined by unique cell ID and checked all pre-atlas labels, revision flags
and retained review states. After the first pass, gates were tightened, not
expanded; reran changed cohorts. These are internal checks against source
labels, not validation against protein or pathology. Multiple rows below
are subsets; do not add them. TP means called and labeled DC2, FP means
called DC2 but labeled otherwise.

| Input | Cells | Labeled DC2 | TP before / after | FP before / after |
|---|---:|---:|---:|---:|
| [JIA](https://doi.org/10.64898/2026.05.01.716870), synovial fluid | 13,200 | 4,700 | 2,803 / 2,877 | 21 / 21 |
| JIA blood | 1,863 | 1,253 | 983 / 985 | 1 / 1 |
| [Pan-GI](https://doi.org/10.1038/s41586-024-07571-1), all | 50,570 | 8,860 | 5,479 / 5,508 | 1,201 / 1,205 |
| Pan-GI disease only | 17,357 | 2,479 | 1,467 / 1,480 | 273 / 273 |
| Pan-GI Crohn | 4,081 | 941 | 563 / 570 | 87 / 87 |
| [Kong](https://doi.org/10.1016/j.immuni.2023.01.002), Crohn | 20,818 | 460 | 146 / 147 | 38 / 38 |
| [Breast](DC2_AUDIT.md), cross-tissue | 9,675 | 337 | 244 / 247 | 257 / 261 |
| [Liver](https://doi.org/10.1016/j.cell.2021.12.018), disputed labels | 40,821 | 3,849 | 2,195 / 2,371 | 157 / 158 |
| [Immune Health Atlas](https://doi.org/10.1038/s41586-025-09686-5), blood | 23,287 | 14,235 | 12,861 / 12,861 | 205 / 205 |

- JIA (preprint, 12 donors, enriched DCs; celltype_l4) and liver
  (author_cell_type) informed development, as did the prior 16 inputs.
  All 3,849 liver cDC2s have a conflicting standardized plasmacytoid label.
  Do not treat the liver improvement as verified identity. Among the prior
  352,785 scoring rows there were eight additional matches and four extra
  mismatches, all four in breast. Lung regression sets did not improve.
- Pan-GI (level_3_annot, DC_cDC2) combines studies and was inspected before
  the final restriction. Excluding Elmentaite2021 to reduce overlap with
  earlier tissue data leaves 15,889 disease cells, 2,250 labeled DC2:
  1,385 to 1,398 matches and 261 mismatches both times. Gains occurred
  across 11 donor IDs: seven cells in Crohn, five in gastric cancer, one in
  colorectal cancer. No gain in ulcerative colitis. There are 192/314
  missed Kong Crohn cells without any of the four core hits at baseline.
  A separate [gut cohort](https://doi.org/10.1038/s41467-023-40156-6)
  lacked fine labels: 177 DC2 calls unchanged among 46,700 cells, including
  two epithelial disagreements. Not scored as a DC2 truth set.
- After freezing the rule, the 108-donor blood set (AIFI_L2) showed no
  change, including the CMV-labeled subset (5,434/6,011). CD14+ cDC2
  remained difficult (4,582/5,646); 201/522 ASDC were called DC2.
  [Smart-seq2 lung/blood](https://doi.org/10.1038/s41586-020-2922-4)
  lacked key HLA genes: tissue mode correctly stopped and explicit General
  completed on 9,409 cells. This is an abstention, not platform accuracy.
  No claim that pre-trained CellTypist models are donor-disjoint.

## Unexpected co-detection (coex-v1)

The [score](../src/scatelier/engine/shared/coexpression.py) uses observed
counts alone, not artificial pairs or neighbors. Inspired by
[scds/cxds](https://github.com/kostkalab/scds), not a port. Within a
QC-passing library, binarize counts >1, select up to 512 genes by
variance/mean among those present in at least 15 cells and 1% but below 75%.
For frequencies p and q, E = npq, O = observed pair count, weight =
max(0, (E - O) / sqrt(E(1-p)(1-q)) - 2)^2 / max(1,E).
Sum weights over co-detections per cell, normalize by its expected burden
(floor 1) and detected panel size (floor 10). Rank with average ties, using
100(rank - 0.5)/n. Skip small or uninformative panels. Scores are relative
within library, not comparable probabilities. See the per-library status,
`doublet_coex_pct` and `doublet_coex_call` (additional calls only).

Only consider existing [joint candidates](PAIRED_VALIDATION.md) with
nonconstant scores, at least 1,000 observations and simulations each,
simulation AUC ≥0.80, automatic primary threshold, no fallback. If <10%
of simulations exceed the threshold, require simulated midrank ≥75,
pair score ≥0.90 and co-expression percentile ≥98. Below 1%, alternatively
allow ≥50, ≥0.70 and ≥99.75. Skip the whole additional block above 0.25%
or combined recovery above 1%. Manual cutoffs bypass this path. Watch-only
flags are never filtered; turn off **Remove joint calls** for primary only.

Mac S03 paired against the old source on identical inputs:

| Input | Rows | Tagged doublets | Matched before / after | Tagged singlets called before / after |
|---|---:|---:|---:|---:|
| [16 benchmark matrices](https://zenodo.org/records/4062232) | 168,239 | 25,780 | 3,446 / 3,454 | 1,056 / 1,056 |
| [Kang](GENERALIZATION.md), QC-passing control | 14,526 | 1,592 | 694 / 694 | 277 / 277 |
| Kang, QC-passing stimulated | 14,345 | 1,564 | 43 / 57 | 10 / 10 |

Kang and benchmark PBMC data may overlap. The 18 input runs are not 18
independent studies. Co-expression scored 182,697 rows. Gains outside
Kang: nuc-MULTI +6, pbmc-1C-dm +1, pbmc-ch +1. No gain in mouse kidney.
Three matrices held back from co-expression development (HEK-HMEC-MULTI,
HMEC-orig-MULTI and hm-12k, 49,887 rows) had no call changes. No new
tagged-singlet calls does not guarantee zero extra removals elsewhere.
Most tagged doublets are still missed. Tags miss some same-donor pairs.
The two inDrop pancreas projects (human and mouse) checked the general
workflow through export and reload, not human DC2 accuracy in mice.
