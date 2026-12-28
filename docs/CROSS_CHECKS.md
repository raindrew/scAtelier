# Cross-checking results · 独立参考与交叉验证

以下为早期对照。当前版本见[灵敏度复核](SENSITIVITY.md)。双细胞表区分联合判定、候选及仅提示，默认仅第一类随原始阳性一起排除。分选群、图谱注释与抗体分组都不是逐细胞绝对真值。

Historical baseline before joint-v2 and DC2 consensus. See [current rules and
paired checks](SENSITIVITY.md) for changes to default doublet filtering.

These are paired local checks, not general accuracy estimates. No sample labels
are used to set QC limits or train a per-capture doublet detector. Pre-QC
references are for reporting only. No downloaded model or network call is
required for QC or doublet review. Human immune annotation still requires the
[separately obtained reference models](PBMC_REFERENCE.md).

## QC

Adaptive uses the same fixed limits, log1p count and gene transforms,
per-sample minimum of 20 cells and zero-spread fallback as before. For lower
count and gene bounds and upper mitochondrial fraction, use the normal
consistency factor 1.4826022185 on MAD (not an assumption of normal data).
Raw MAD still flags high RNA for review. With the same inputs and settings,
`qc_boundary_review` identifies retained cells that would fail raw adaptive
QC. Compare `adaptive_raw` for the previous policy and `strict_adaptive`
for legacy upper filtering. An older project with `adaptive` uses the new
rule on rerun, not on reopening saved results. Set raw MAD explicitly before
rerunning to reproduce earlier limits.

With one pre-QC reference column, **Table** shows per-group fixed exclusions,
additional adaptive exclusions and borderline cells kept. Fixed and adaptive
exclusions are disjoint. Gaps below are the maximum within-capture pass-rate
range over reference groups of 20+ cells; the maximizing groups can change.
See [input rules](DECISION_REVIEW.md). No global rule can guarantee equal
retention across types. A smaller gap does not establish improved quality.

| Input | Raw MAD passed | Scaled MAD passed | Gap before → after (pp) |
|---|---:|---:|---:|
| Hao L1 + E2L1, eight donors | 8,089 | 8,258 | 4.57 → 0.69 |
| Mouse kidney, Smart-seq2 | 824 | 827 | 0 → 0 |
| Mouse lung, Smart-seq2 | 1,773 | 1,826 | 3.85 → 0 |
| Kang PBMC | 28,871 | 28,871 | 22.89 → 22.89 |
| Breast, two libraries | 3,448 | 3,587 | 27.03 → 27.03 |
| Wu breast subset | 8,280 | 8,442 | 13.67 → 7.01 |

[Hao antibody proxies](BENCHMARK.md): 175 → 183 of 183 DCs passed, not a
DC2 classification metric. After rerunning primary doublet filtering, 8,073 →
8,237 cells remained out of 8,268. Both arms reloaded the matrices. Other QC
comparisons replayed the saved metrics; scaled results also matched new
workflow runs except Wu, which was a metrics-only comparison. In Kang,
the large gap persisted under fixed limits: only 128/166 control megakaryocytes
passed. Check depth, gene detection and sample composition before relaxing
bounds. Mouse plate runs skipped droplet doublet detection; mitochondrial
features were unavailable in these matrices.

## Doublets

Primary Scrublet predictions are unchanged at the same inputs and parameters.
Automatic mode adds `pair-trees-v1` per eligible library. This is a project
implementation of synthetic-pair classification, not an installation or
port of [scDblFinder](https://github.com/bioconductor-source/scDblFinder).
Both algorithms use the same counts and synthetic pairs as a concept; they
are not statistically independent experiments.

- At least 200 QC-passing cells, 50 features, 30 varying features and 100
  simulated scores. Sort by cell ID; shuffle into three folds (seed 42).
  Training uses up to 6,000 real cells per fold and as many sums of distinct
  training parents. No test cell contributes to the panel or to synthetic
  parents for its fold.
- Fit 12 SVD components to up to 600 genes chosen by training expression
  variance on log1p CP10K. Include log depth and detected gene count.
  Fit 64 Extra Trees, depth 12, minimum leaf size 5. Pair scores are not
  probabilities of a real doublet. High-RNA singlets may score highly.
- Require simulated vs observed Scrublet AUC ≥ 0.70, observed score ≥
  simulated median and pair score ≥ 0.50. Only primary negatives can be
  additional candidates. No quota. Missing, manual, failed or weakly
  separated reviews have no candidate decision; no negative is imputed.
  Inspect `doublet_sample_summary.csv` and `doublet_cell_scores.csv`.
  On **Filter Cells**, advanced candidate removal is off by default and
  requires coverage of retained cells. The exclusion reason is
  `doublet_candidate`. Compare branches before using this sensitivity option.

[Xi benchmark data](https://zenodo.org/records/4062232), seven real matrices
from `real_datasets.zip`, one capture per file, original column/label order,
without prefiltering. TP and FP are **relative to the experimental tags**.
An experimental singlet label can miss same-tag doublets. The three rows
marked * were reserved for checking the candidate rule after development.

| File | Cells | Tagged doublets | Primary TP / FP | Extra TP / FP |
|---|---:|---:|---:|---:|
| pbmc-1A-dm | 3,298 | 120 | 9 / 3 | 34 / 35 |
| cline-ch | 7,954 | 1,465 | 238 / 37 | 0 / 0 |
| mkidney-ch | 21,179 | 7,901 | 866 / 305 | 375 / 155 |
| hm-6k | 6,806 | 171 | 150 / 6 | 0 / 0 |
| pbmc-ch * | 15,272 | 2,545 | 2 / 0 | 694 / 165 |
| pdx-MULTI * | 10,296 | 1,317 | 2 / 1 | 349 / 403 |
| HEK-HMEC-MULTI * | 10,641 | 489 | 150 / 37 | 0 / 0 |

Pooled primary recall 1,417/14,008 (10.1%); the union **for review** covers
2,869 (20.5%). Another 758 experimentally labeled singlets were flagged,
on top of 389 primary positives among singlet labels. Most doublets are
still missed; do not present the union as default recall. In a separate
Kang run, the stimulated capture had just one primary call matching a
doublet tag; its extra candidates included 610 doublet, 241 singlet and
34 ambiguous tags. These datasets need not represent distinct experiments
across benchmark collections.

## DC2

Select a matching human tissue in [rare immune review](MYELOID.md).
The embedded `sorted-v1` model is a 30-gene nearest-centroid comparison,
fitted separately from the tissue logistic model. Cosine margin is DC2
similarity minus the larger of monocyte and macrophage similarities.
At least 90% of genes and all four core markers must be represented.
A zero vector or tied nearest profiles do not supply a class. A margin below
−0.05 on an existing DC2 prompts review, never a veto. A new DC2 call needs:

- Eligibility under the original rules and no existing tissue reassignment.
- Tissue DC2 score ≥ 0.85, margin > 0.05, at least one detected core marker
  and two antigen-presentation markers. In lung, three or more resident
  markers require at least three core markers. This alternate path does
  not require the primary myeloid hit count.
- Review `myeloid_initial`, `sorted_prediction`, `sorted_margin` and
  `sorted_review` alongside original scores. These are correlated RNA
  signals. Macrophage similarity is a comparator, not a new blood label.

Rebuild with `scripts/fit_sorted_reference.py dc.csv mono.csv mac.csv output.json`.
Each CSV has unique cell IDs first, then gene columns named as in the script.
Use full-profile log1p CP10K before selecting the panel. DC2 proxy:
[Villani discovery](https://doi.org/10.1126/science.aah4573), GSE94820 CD1C
gate (192, aggregate TPM by gene). Monocytes and macrophages:
[GSE115006 aggregate](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115006),
`GSE115006_mono_mac_dc_a_dc_am.csv.gz`, barcode suffixes 1+2 (856 monocytes)
and 3 (3,196 ascites macrophages) per the supplied README. Means rounded to
seven decimal places. Neither sorted dataset is a held-out test here.
Class, assay and source are confounded; no universal classifier is implied.

S10 matched RNA-only inputs by unique cell IDs before joining reference
labels. Seven HLCA studies (Jain, Krasnow, Misharin 2021, Misharin/Budinger,
Lafyatis/Rojas, Nawijn and Barbry/Leroy) had 45 donors outside local lung
training. These were regression cohorts, **not** blind to development or
guaranteed separate from third-party model training. Of 129,881 immune cells,
5,161 were atlas DC2. Compared with tissue review alone:

| DC2 metric | Before | After |
|---|---:|---:|
| TP / FP | 2,372 / 358 | 2,460 / 367 |
| Precision | 86.89% | 87.02% |
| Recall | 45.96% | 47.67% |
| F1 | 60.12% | 61.59% |

Donor F1 rose for 22, tied for 21 and fell for 2. Krasnow study F1 fell
0.7671 → 0.7667. Misharin 2021 still had 221 false positives for 313 hits.
A further 22,000 randomly sampled held-out cells from Banovich/Kropski and
Meyer (shared donors, seed 2026) improved from 0.6561 to 0.6630.
No DC2 gains on the blood ADT proxy or gut/IBD subsets. Adult and second
trimester mesenteric lymph node samples from the Elmentaite atlas had
17/39 and 68/84 hits, with 5 and 23 false positives respectively. A
discarded lower-confidence rule added two false positives in the latter,
so these are development checks. Lymph nodes are outside the fitted gut
tissue domain. No human DC2 claims are made for mouse data.
