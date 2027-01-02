# Paired protein and sample-tag checks

The original comparison below is for `7b39dd6` (pair-trees-v2). For
the updated model, two additional captures and exclusion audit see the
[cross-platform follow-up](CROSS_PLATFORM_REVIEW.md).

**Research use.** On the last eight captures DC2 agreement improved by one
protein-positive cell. No new doublets were detected there. Do not infer
a general sensitivity gain, clinical performance or an optimal removal rate.

最后 8 个留出文库与前 9 个文库分开统计，并非全新供体。DC2 蛋白阳性中多命中
1 个，收紧蛋白门控后差异消失。双细胞只在前期文库有新增命中，混合拟合新增判定
默认保留。蛋白分组和样本标签不是逐细胞确证结果。

## Scope and inputs

Mac, Python 3.13, compared with `64d4abb`. Two public studies, 248,453
barcodes. No disease, patient, protein, HTO or truth features in inference.

- [GSE284727](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284727):
  multiple myeloma, marrow, breakout lesions and blood. Twelve 10x captures
  (135,432 cells), five patients. Pool and tag mapping from the accompanying
  hashing information. Repeated specimens and captures are not independent donors.
- [GSE234610](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234610):
  T-cell acute lymphoblastic leukemia, TALL5 through TALL9. Sample-tag
  comparison only: the required protein panel was unavailable.
- First nine captures: development, including seven checked before revising
  the precursor rule and retention policy. Last eight (first eight rows
  below): held apart until the revised rules and RNA predictions were fixed.
  Same studies, overlapping patients. No further adjustment to these rules.
- These are **module tests**, not 17 full pipelines. Per capture, all supplied
  barcodes, raw Gene Expression counts (float32, feature IDs and gene_symbols),
  one sample, one placeholder cluster. S03 defaults; separately S10
  `rare_immune`, `cross_tissue`, `state_mapping=True` before exclusions.
  See [model requirements and version warnings](BLIND_MAPPING.md).
  Filtering replayed the saved S03 decisions with all cells passing QC,
  checking exact retained IDs and order for defaults, mixture removal
  and primary-only filtering.

## What changed

Cross-tissue review checks unresolved labels before optional blood mapping.
It requires compatible fine and tissue predictions, at least two tissue
votes, myeloid and antigen presentation evidence, negative lineage checks
and supporting sorted or atlas evidence. See [the rule](../src/scatelier/engine/shared/myeloid.py)
and `pre_bridge_label`, `bridge_applied`. Optional [precursor review](../src/scatelier/engine/shared/state_mapping.py)
requires FLT3 plus additional evidence including eight stable family checks,
margin >=2 and support >=0.90. `precursor_applied` is part of `state_applied`.
A new rule may agree with a later rule in the old version. Compare final
labels, not counts of rules applied. No new model weights.

[Two-profile review](../src/scatelier/engine/shared/profile_mixture.py)
compares cosine similarity to one expression centroid vs a normalized pair.
It uses square-root relative expression, variable genes and within-capture
K-means. No synthetic training examples in this score. It is not an
independent assay. In automatic mode with <1% simulated coverage, AUC >=0.80
and at least 1,000 cells and 1,000 simulations, a residual candidate needs
simulated rank >=P75, co-expression and mixture gain >=P95, and three pair
fits >=0.75. Repeated seeds are not separate algorithms. Skip the entire
addition above 0.25% extra or 1% combined. Untested values are missing.

`doublet_mix_call` is part of `doublet_recovered` and `predicted_doublet`,
**not removed by default**. Only when applicable, Filter > Advanced can
remove these calls along with the other joint calls. Candidate removal
does not select them. Do not treat predicted totals as exclusions.
Other policies can still exclude a cell, e.g. QC.

## Reference construction

With `HTO_classification.global` in aligned metadata, filtering writes
`01-qc/doublet_tag_audit.csv` by library and tag. Compare `not_called` to
`tested` within Doublet, and `excluded_doublets` to tested Singlet under
the default policy. For custom policies inspect the actual retention and
both exclusion columns separately. `retained_priority` is a subset of
`retained_not_called`, not another group to add. Untested is not negative.
These labels never train the detector or decide exclusions. Always record
the CLR margin; the [two margins give different references](ACCEPTANCE_030.md).

按细胞编号提供上述标签后，过滤步骤会按文库和标签生成交叉表。
先看实际检测分母，再区分未检出、未检测、质控排除和双细胞排除；
优先复核是未命中且保留的子集。标签不参与过滤，不能把单标签冲突当作确认误删。

1. Separate antibody counts from RNA. Use HTO features (Hashtag in TALL)
   and only mapped tags for each myeloma pool. Drop zero-total tag rows
   from demultiplexing and restore as Unassigned. HTO-only assay, Seurat
   5.5.0 `NormalizeData(..., normalization.method = "CLR", margin = 1)`
   (mapped tags in the pool metadata order for the myeloma comparison)
   and [HTODemux](https://satijalab.org/seurat/reference/htodemux)
   per capture with seed 42 and positive.quantile 0.99. Score Doublet vs
   Singlet; exclude Negative and Unassigned. Same-tag multiplets can look
   like singlets; ambient signal can produce spurious multiple tags.
2. Myeloma only: in the full 192-antibody panel excluding HTO, take
   log2(count+1), subtract each antibody median, then each cell median.
   Among tag singlets require raw CD1c >=15, centered CD1c >=3,
   HLA-DR and CD11c >=2.5, CD19/CD20/CD3/CD56/CD303/CD14/CD64/CD88/CD163
   and CD141 all <2. Contrast against centered CD1c <1.5 with one of
   those exclusion markers >=2.5 (>=3 for CD141). Abstain elsewhere.
   [CD1c heterogeneity](https://pmc.ncbi.nlm.nih.gov/articles/PMC7445430/)
   is a reason for caution. These are project-defined protein contrasts,
   not author-provided DC2 labels. They favor conventional phenotypes.
3. Run from the repository root with baseline and new per-cell CSVs.
   Each file must have a unique `cell_id` column and identical cell set.
   Tags: `cell_id,hash`. ADT: cell_id followed by all raw antibody counts
   with stripped antibody IDs. The comparison aligns rows by ID.

```sh
python scripts/check_protein_review.py before/doublet_cell_scores.csv after/doublet_cell_scores.csv tags.csv
python scripts/check_protein_review.py before/celltypist_evidence.csv after/celltypist_evidence.csv tags.csv --adt proteins.csv
```

## Paired results

DC2: old to new hits / positives and unchanged conflicts / negatives.
HTO: Scrublet hits alone; baseline joint pipeline hits / multi-tag cells
and conflicts / singlets; **additional** mixture hits, conflicts. First
eight rows held out, remaining rows development.

| Capture | Cells | DC2 hits | DC2 conflicts | Scrublet | Baseline hits | Baseline conflicts | Added |
|---|---:|---:|---:|---:|---:|---:|---:|
| Po2C5 | 14918 | 18 to 18 / 20 | 3 / 2548 | 1 | 20 / 2552 | 2 / 11816 | 0, 0 |
| Po2C6 | 14991 | 11 to 11 / 13 | 5 / 2809 | 566 | 566 / 2479 | 171 / 11496 | 0, 0 |
| Po3C2 | 5504 | 10 to 10 / 10 | 1 / 389 | 99 | 99 / 2145 | 7 / 3325 | 0, 0 |
| Po3C3 | 4735 | 8 to 8 / 8 | 0 / 408 | 3 | 11 / 1699 | 0 / 2912 | 0, 0 |
| Po4C5 | 11703 | 18 to 18 / 22 | 2 / 730 | 491 | 491 / 4394 | 34 / 7019 | 0, 0 |
| Po4C6 | 11027 | 18 to 19 / 22 | 2 / 652 | 479 | 479 / 2930 | 96 / 7598 | 0, 0 |
| TALL8 | 27732 | NA | NA | 2543 | 2543 / 4767 | 2394 / 17674 | 0, 0 |
| TALL9 | 22870 | NA | NA | 2601 | 2601 / 4527 | 834 / 17537 | 0, 0 |
| Po1C1 | 10698 | 27 to 27 / 33 | 0 / 3308 | 3 | 14 / 2539 | 2 / 7774 | 24, 1 |
| Po1C2 | 12318 | 27 to 29 / 36 | 2 / 3950 | 204 | 204 / 2525 | 51 / 9175 | 0, 0 |
| Po1C3 | 11984 | 36 to 36 / 38 | 2 / 3793 | 3 | 13 / 2691 | 0 / 8808 | 0, 0 |
| Po2C4 | 20879 | 20 to 20 / 22 | 8 / 3503 | 0 | 10 / 2447 | 6 / 12871 | 7, 3 |
| Po3C1 | 8889 | 17 to 17 / 20 | 2 / 578 | 1 | 30 / 2671 | 3 / 6090 | 0, 0 |
| Po4C4 | 7786 | 13 to 13 / 17 | 3 / 708 | 304 | 304 / 1733 | 45 / 5898 | 0, 0 |
| TALL5 | 18991 | NA | NA | 888 | 888 / 2086 | 351 / 13997 | 0, 0 |
| TALL6 | 19288 | NA | NA | 1297 | 1297 / 2907 | 511 / 14265 | 0, 0 |
| TALL7 | 24140 | NA | NA | 1730 | 1730 / 3865 | 814 / 16181 | 0, 0 |

- Held out: 113,480 cells. DC2 83 to 84 of 95; 13 conflicts in 7,536
  contrasts. Breakout lesions 64 to 65 of 74, marrow 14/16 and blood
  5/5 unchanged. Five net new DC2 labels; four outside the contrasts.
  424 final DC2 calls unscored. Scaling the three centered positive
  cutoffs by 0.9 gave 103 to 104 of 116; by 1.1, 71/79 both ways.
- HTO: 6,810/25,493 multi-tag hits (26.7% recall), 3,538/79,377 singlet
  conflicts (65.8% apparent precision among scored calls), unchanged.
  **18,683 multi-tag cells missed.** Po2C5 exceeded the addition cap;
  no other holdout triggered a mixture addition. Do not loosen thresholds
  on these data. Mean per-capture average precision on continuous scores:
  synthetic-pair trees 0.588, Scrublet 0.543, co-expression 0.436,
  two-profile gain 0.357. Offline mixture ranks computed even if skipped
  in the app. Ranking metrics do not describe a removal threshold.
- Development: 134,973 cells. DC2 140 to 142 of 166, 17/15,840 conflicts.
  HTO 4,490 to 4,521 of 23,464; singlet conflicts 1,783 to 1,787 of
  95,059. Of 35 additions, 25 came from the initial development capture
  Po1C1. Default exclusions unchanged across all 17 captures. No claim
  that all singlet conflicts are false positives or all hits true doublets.
