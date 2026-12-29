# Sensitivity checks · 灵敏度与误删复核

Historical comparison. See [paired validation](PAIRED_VALIDATION.md) for
current matched-tissue DC2, zero-MT capture and joint recovery rules.

**质控 → 保守保护** 仅作为对照，默认仍是自适应。**双细胞 → 表格** 中联合判定默认随原始阳性一起过滤，复核候选默认保留，仅提示不参与删除。可在细胞过滤高级选项关闭联合判定移除。**稀有类型复核 → 组织参考** 优先选匹配的人免疫组织；没有合适参考才考虑跨组织复核。请在分析分支比较，尤其注意单核、巨噬细胞与 DC2 的混淆。

Paired Mac checks against [the previous workflow](CROSS_CHECKS.md), not
clinical validation. Input counts and reference IDs were matched one-to-one
before scoring; reference labels were not classifier inputs. Rules are project
heuristics, not published cutoffs. Development and regression sets are not
blind estimates. Studies, donors and evaluation tasks can overlap; do not
sum across rows or presume independence from third-party model training.

## DC2

Use human immune subsets, not whole-organ mixtures. General is unchanged.
For each cell compare `dc2_before_consensus` with `myeloid_label` in
`celltypist_evidence.csv`. Only the latter contains updated DC2 detail. The
broad label is DC. The RNA models are correlated; votes are not independent
experimental confirmation. See [models and training](MYELOID.md).

- After marker, tissue and sorted-cell review, dc2-consensus-v1 only considers
  unresolved DC, MNP, Mono-mac, DC precursor or Unknown labels. It does not
  reverse decided monocyte/macrophage calls or existing DC2. Require two
  antigen-presentation and two myeloid hits, fewer than four monocyte and
  three resident hits, limited competing markers and no exclusion hit.
  Missing required panel genes disable the supplement.
- At least two of blood, lung and gut must predict DC2. A matched tissue must
  vote for DC2. Require a core marker or FLT3 plus fine-model support or a
  strong (≥0.85) core-backed prediction. Below 0.85 require unanimity.
  Strong unanimous matched calls may lack an anchor. Check sorted conflicts.
- **Cross-tissue** has no primary tissue reassignment. Require CD1C and
  sorted DC2 cosine margin >0.05. Unless unanimous, also require the fine
  model and median DC2 support ≥0.85 (dissent counts as zero).
  This mode has only been checked on a small range of tissue sources.

| Comparator, reference | Cells | Reference DC2 | TP before → after | FP before → after |
|---|---:|---:|---:|---:|
| Lung, 7 HLCA studies | 129,881 | 5,161 | 2,460 → 2,536 | 367 → 367 |
| Gut, developmental and IBD subsets | 30,807 | 1,406 | 647 → 670 | 159 → 162 |
| Gut, colon cancer and normal samples | 42,114 | 2,187 | 1,463 → 1,480 | 728 → 737 |
| Gut applied to mesenteric nodes, out of domain | 17,482 | 123 | 85 → 86 | 28 → 28 |
| Blood, antibody proxy | 6,262 | 92 | 89 → 89 | 2 → 2 |
| General → cross-tissue, breast cancer | 9,675 | 337 | 226 → 244 | 246 → 257 |
| Additional lung cells, rule frozen | 37,454 | 1,344 | 705 → 710 | 96 → 96 |

In the seven lung studies 27/45 donors gained hits. Lung recall is still
49.14%. The last row excludes local fit cells and the previous 22,000-cell
check but shares all 40 donors with training. Five extra matches were in
Banovich/Kropski and none in Meyer. Authors' labels are imperfect proxies.

[Pelka et al.](https://doi.org/10.1016/j.cell.2021.08.003),
[myeloid data](https://cellxgene.cziscience.com/e/1e517707-295a-408d-809c-5b1ed4dbeda4.cxg/):
62 donors, 10x 3' v2/v3. cM04 hits 912 → 925/1,106; C1Q+ cM05
551 → 555/1,081. An earlier relaxed rule added 34 hits but 112 false
positives. [Wu et al.](https://doi.org/10.1038/s41588-021-00911-1),
[myeloid data](https://cellxgene.cziscience.com/e/11a3244a-6b2f-43ca-95a5-d2cd95c482d2.cxg/):
26 donors, 10x 5' v1 and 3' v2/v3, reference Myeloid_c11_cDC2_CD1C.
Initial +30/+37 led to stronger corroboration. Precision is still only
244/501; do not accept these labels without review. Both sets informed
development. No extrapolation of DC2 performance to other species.

## Doublets

Automatic scoring only, per capture. Preserve the nullable `scrublet_call`
and the [pair-trees-v1](CROSS_CHECKS.md#doublets) score. Manual cutoffs bypass
the second detector. AUC here separates simulations from observed scores,
not experimental singlets from doublets. Scores are not probabilities.

- **Joint call** (`doublet_recovered`): with <1% simulated scores above
  cutoff, require ≥1,000 cells, AUC ≥0.75, nonconstant scores, pair score
  ≥0.90 and Scrublet score ≥ both observed P98 and simulated P75. Abstain
  if >1% would be added. Never fill a quota.
- With no cutoff **and** no primary labels, require ≥1,000 observed and
  simulated scores each, nonconstant scores, AUC ≥0.80, simulated P75 and
  pair score ≥0.85. Accept a nonempty set up to 5%; otherwise stop that
  library. Raw calls stay missing. A plotted floor is not a Scrublet cutoff.
- **Review candidates** are remaining joint hits at simulated median and
  pair ≥0.50 (AUC ≥0.70). **Watch only** requires AUC ≥0.70, simulated
  P25, above observed median and pair ≥0.70 outside the previous sets.
  Neither counts toward default detection. Filtering records the decision
  in `cell_filter_decisions.csv`; disabling joint removal leaves captures
  without a primary cutoff unfiltered for doublets.

[Xi data](https://zenodo.org/records/4062232), one capture per matrix,
no prefilter. Outcomes relative to experimental tags, not proof of errors.
The eight new paired files were HMEC-orig-MULTI, HMEC-rep-MULTI, J293t-dm,
hm-12k, nuc-MULTI, pbmc-1B-dm, pbmc-1C-dm and pbmc-2stim-dm.

| Matched inputs | Cells | Tagged doublets | TP before → after | FP before → after |
|---|---:|---:|---:|---:|
| Eight new paired matrices | 78,880 | 10,174 | 1,891 → 1,907 | 645 → 645 |
| Seven prior matrices, replayed scores | 75,446 | 14,008 | 1,417 → 1,453 | 389 → 391 |

The new gain came entirely from HMEC-rep-MULTI. Recall remains low.
Filtering the other candidates would remove 403 more tagged singlets in
the eight matrices. Separate no-cutoff case pbmc-2ctrl-dm: 78 tagged
doublets and 19 singlet tags among 97 calls (1,598 positives in 13,913);
no primary comparison. After guarded QC, Kang stimulated PBMC gained
29 doublet, 8 singlet and 3 ambiguous tags. Kang and benchmark captures
may overlap. Do not report zero overall false-positive cost.

## QC

**Guarded QC** (`low_rna`, opt-in) starts with scaled adaptive bounds.
Require ≥100 cells, both log-scale lower estimates, measured MT ≤10%,
HB ≤20% if measured, genes/counts ≥0.12, no high-RNA flag and only
one failing metric. Labels are never used to decide retention.

- Allow 300–499 counts or 150–199 genes only at the respective default
  floor, never for a library-specific override. Record `qc_floor_reason`.
- An MT distribution with ≥25% zeros and upper-half median deviation
  >2 times the nonzero MAD may use the upper-half deviation instead for
  review. Keep the MAD multiplier, cap at both 10% and the user's limit,
  and record `qc_mt_kept`. The underlying threshold counts are before
  protection. Above-cap counts can overlap other exclusions.
- Use pre-QC reference labels and inspect `qc_reference_retention.csv`.
  The fixed-only comparator ignores protection. Gap = greatest within-
  sample pass-rate range among types with ≥20 cells (percentage points).
  Smaller gaps are not proof of better data quality.

| Input | Cells | Adaptive → guarded | Gap before → after |
|---|---:|---:|---:|
| Breast, two captures | 3,655 | 3,587 → 3,607 | 27.03 → 5.90 |
| Wu breast subset | 8,531 | 8,442 → 8,469 | 7.01 → 6.37 |
| Pelka myeloid | 42,114 | 39,097 → 39,141 | 61.16 → 42.24 |
| Kang PBMC | 29,065 | 28,871 → 28,872 | 22.89 → 22.89 |
| Lung checks | 16,853 / 9,000 | unchanged | 7.41 / 30.77 unchanged |
| Mouse kidney / lung, Smart-seq2 | 865 / 1,923 | unchanged | 0 / 0 unchanged |

Of 112,006 input rows, 50 were retained at RNA floors and 42 by MT review
(two Pelka captures, 20 monocytes). The latter rule is exploratory and
needs independent replication. Recheck stress and low complexity. In Kang,
38 control megakaryocyte labels failed the gene floor (median 59.5 genes,
95.7% HB); the guard did not override these. No MT-based protection for
the mouse matrices with missing MT features; no droplet detection on plates.
These are QC pass counts, not final yields: changing the QC input can change
the fitted doublet detector. Compare doublet methods on identical inputs.
