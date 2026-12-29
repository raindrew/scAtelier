# Blood reference, uncertainty and repeat doublet checks

Research software. These are RNA comparisons, not clinical classifications.
Neither a high model score nor agreement under perturbation is a calibrated
probability. No reference labels, disease, donor or assay fields are needed
by the rules. A blood model may transfer poorly to diseased tissue.

## Optional human mapping

In Annotation choose rare immune review and a matched human tissue (or
Cross tissue); enable **Blood state mapping** in Advanced. Off by default.
General and other methods do not use it. A missing model requires a
separate CellTypist download; inference is local. Use only trusted models.
This option requires the [CellTypist](https://www.celltypist.org/models)
`COVID19_HumanChallenge_Blood.pkl` reference from
[Lindeboom et al.](https://doi.org/10.1038/s41586-024-07575-x).
The expected SHA-256 is pinned [in code](../src/scatelier/engine/shared/state_mapping.py)
and checked before model loading. No weights bundled. The check does not
authenticate the two other CellTypist models. On this Mac, CellTypist 1.7.1
and scikit-learn 1.9.0 loaded older estimators with version warnings (blood
states: 1.2.2; immune models: 0.24.1). The run records versions and hashes;
compatibility across runtimes is not guaranteed.

- The 83-state reference uses 4,310 genes. Score cDC2, cDC2 CD14+ and
  cDC2 IFN stim as a family. Match at least 80% of features in the panel,
  with at least 20 detected in the cell. Compare the largest family
  decision value to the strongest nonfamily class; use the logistic
  transform of the former for support, not a multiclass posterior.
- Leave out each of eight groups of standardized gene contributions
  (model column index modulo eight). Stability is the fraction preserving
  the sign of the family margin, **not** exact-state agreement. A tie,
  poor coverage or unstable result cannot add a label. These perturbations
  are correlated and do not measure donor or sampling uncertainty.
- After [rank mapping](ATLAS_COEX.md), additions require an unresolved
  myeloid label, no prior rule change, tissue DC2 prediction, compatible
  fine prediction plus either fine DC2 or sorted margin >0.05, at least
  one core hit, two APC and two myeloid genes and exclusion checks. The
  family must win with support ≥0.75, margin ≥1 and stability ≥7/8.
  A disagreement never reverses a call. The separate
  [colon check](DC2_AUDIT.md) does not vote.
- See `reference_model.json`, `celltypist_evidence.csv` and the DC2 table.
  `pre_state_label` preserves the prior detail. Inspect `state_applied`,
  `state_match`, `state_margin`, `state_support`, `state_stability` and
  `state_review` (supported, revised, uncertain, discordant, insufficient;
  blank outside DC2). Review by donor and experimental context.

To compare two otherwise identical runs, give the existing checker a
reference CSV with exact unique cell_id and target (DC2, Other, unlabeled):

```sh
python scripts/check_dc2_audit.py mapped/celltypist_evidence.csv truth.csv --before-mapping original/celltypist_evidence.csv
```

The stricter original `--baseline` comparison still requires unchanged
labels. The new option verifies prior labels, change flags and stability
and reports strata without exposing individual cell IDs.

## Paired masked evaluation

Baseline d1d41dc vs state-map-v1. S10 on integer RNA counts, no QC
subsetting, one dummy cluster, no voting. Selected studies using catalog
metadata; withheld observation columns apart from IDs until predictions
and hashes were recorded. Compared identical IDs, including abstentions.
No changes to decision rules after unmasking. These are new study checks,
not external replication or proof of no overlap with all pretrained data.
No protein ground truth. TP = matching DC2 labels; FP = calls labeled
otherwise. Do not pool these different references.

| Input (endpoint) | Cells | Reference | TP before / after | FP before / after |
|---|---:|---:|---:|---:|
| [HIV and controls](https://doi.org/10.1038/s42003-024-06225-2), blood, CD1c+ | 17,308 | 46 | 42 / 42 | 5 / 5 |
| [Lung allograft](https://doi.org/10.1016/j.healun.2026.02.1666), lung, CD1c+ | 56,676 | 262 | 41 / 41 | 608 / 608 |
| [Ovarian cancer](https://doi.org/10.1038/s41586-022-05496-1), cross tissue, cluster_label cDC2 | 24,025 | 14,748 | 4,425 / 4,801 | 172 / 176 |
| [Lupus](https://doi.org/10.1038/s41591-026-04572-7), blood, CD1c+ | 30,000 | 458 | 263 / 263 | 13 / 13 |
| [Heart](https://doi.org/10.1038/s44161-025-00612-6), cross tissue, author_cell_type cDC2 | 10,363 | 895 | 59 / 64 | 3 / 3 |

**Contradictory reference fields.** Lung authors' Myeloid Dendritic Type 2
maps to CD141+, Type 1 to CD1c+. Retained the prespecified CD1c+ endpoint.
Post hoc Type 2 agreement: 507/832 with 142 other calls, unchanged. This
mixed biopsy includes nonimmune cells outside the intended scope.
In ovarian cancer 14,667/14,748 cDC2 cluster cells also carry a broad
monocyte label. Cluster agreement rose across 39/41 donors (macro recall
33.69% to 36.33%); 379 of the 380 additions are broad monocytes. This is
**not** evidence of 376 confirmed new DC2 cells. Do not automatically
replace one annotation scheme with the other.

The final two studies were selected after those conflicts were seen;
the same frozen model was used before viewing their cell labels. In
myocarditis alone 57/786 became 61/786 (three other calls both times).
Five additions across five donors in heart, all 10x 3' v3; no gain on v2.
Sensitivity remains poor. In lupus 186/187 supported calls matched the
reference but so did 71/81 uncertain and 6/8 discordant calls. Never use
uncertainty as a deletion filter.

CZ CELLxGENE Discover dataset version IDs in table order:

- 829fdf60-add0-4ca3-9b2f-dd86b3083885 (10x 5' v1)
- af6e81be-e65c-4821-987e-e0eb6c8acd59 (10x 3' v3, 5' v1/v2)
- 7106ee6e-02fd-476f-b56d-a6eb5494f6da (10x 3' v3)
- 5713a9d0-622c-40f5-8f44-08ddb7834c39 (10x 5' v2; sorted indices from
  NumPy default_rng(20261229).choice(167156, 30000, replace=False))
- b794afca-13fc-46ce-98fd-316d8207ed17 (10x 3' v2/v3)

**Species and platform controls**, not DC2 evaluation: the human tissue
method stopped for mouse before inference. S02 default QC on one pooled
input per matrix gave identical per-cell decisions: [ovary](https://doi.org/10.1038/s43587-023-00552-5)
10x v3 1,926/2,029, [liver and spleen](https://doi.org/10.1038/s41586-020-2496-1)
10x v2 7,292/7,294 and Smart-seq2 3,832/3,834. Versions respectively
5ddeab15-06ff-40fa-9d8c-440126ffa087, 7d2b585b-81bb-4520-a4ba-0eeeeee3bb8d
and 316846d0-600b-4adb-a906-cbfc130ce57d. Not an assessment of QC bias.

**Development only:** replay on [previous studies](ATLAS_COEX.md) using
stored marker matrices and predictions: JIA synovial fluid +428 matches
and +1 mismatch, blood +67/+0, Pan-GI +24/+5 (disease +9/+0), immune
blood +6/+0, Kong Crohn unchanged. Not held-out performance.

## Doublets

For residual joint candidates only, repeat the held-out synthetic pair
classifier with new splits and pairings (seeds 42, 73, 109 including the
original). These are correlated fits, not three independent algorithms.
Automatic cutoff with <10% simulated coverage, simulation AUC ≥0.75,
at least 1,000 observations and simulations each, simulated midrank ≥60,
[co-expression](ATLAS_COEX.md) percentile ≥95, minimum pair score ≥0.85.
Skip the entire addition if >0.25% of the library or >1% combined recovery.
Manual and no-cutoff branches bypass this check. Failures leave the prior
decision intact. See refit_status in doublet_sample_summary.csv and
doublet_refit_min / doublet_refit_call (blank when untested). These count
as joint calls; turn off joint filtering to keep them. Scores are not
doublet probabilities.

- **Development:** full S03 replay of eight [Xi matrices](https://zenodo.org/records/4062232)
  (HMEC-rep-MULTI, mkidney-ch, nuc-MULTI, pbmc-1A/B/C-dm, pbmc-ch,
  pdx-MULTI) and two QC-passing Kang captures. Among 104,134 cells
  (1,153 not tagged either way), tagged doublets detected 1,723 to
  1,758/19,242, tagged singlets called 609 to 610/83,739. Additional
  matches: 8 HMEC-rep, 2 and 6 PBMC-1B/C, 13 pbmc-ch and 6 PDX.
  One extra singlet call in pbmc-ch. Most tagged doublets still missed.
- **Masked controls:** 10x Genomics mixed human/mouse v3
  [1k](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/hgmm_1k_v3/hgmm_1k_v3_filtered_feature_bc_matrix.h5)
  and [5k](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/hgmm_5k_v3/hgmm_5k_v3_filtered_feature_bc_matrix.h5),
  6,412 cells. Genome field withheld, feature IDs replaced. For ≥500 UMI,
  minority genome ≥20% as mixed and ≤5% as pure, excluding intermediate
  cells: detected 1/2 and 83/165 mixed, flagged 1 and 7 pure respectively.
  No difference at 10%, 20% or 30% cutoffs, including a separate stress
  replay with automatic threshold forced to 0.99. This proxy cannot see
  same-species pairs or establish better independent accuracy. An
  independent low-coverage capture with experimental tags is still needed.
