# DC2 second opinion

**人免疫细胞 → 稀有类型复核 → 匹配的组织参考 → 结果表**。先看分歧与漏注候选，再核对标记、样本和供体。分歧不是误注，候选不计入 DC2 数量。两列尾部排名不是细胞属于 DC2 的概率。缺少必要基因时不强行打分。普通注释和原有标签不变。

## How to read the table

With a human immune tissue reference (not General), run annotation on
an immune subset. Inspect `dc2_review.csv` when there are reviewed cells.
Use `celltypist_evidence.csv` for the full denominator. The second opinion
does not change `cell_type`, `myeloid_label`, QC or doublet removal.

- **Supported**: DC2 with positive lower-tail rank >0.10 and other-cell
  upper-tail rank <=0.01. **Conflict**: DC2 with positive rank <=0.05.
  **Ambiguous**: remaining scored DC2. **Insufficient**: missing any panel
  gene or fewer than five detected. Check coverage before comparing runs.
- **Candidate**: a possible miss, not a new DC2 call. Requires unresolved
  myeloid detail, DC2 tissue prediction, no prior rare rule, no competing
  fine DC subtype, a core marker, two presentation hits, no exclusion hit,
  sorted margin >0.05 and both support criteria. Blank means no review flag.
- The thresholds are heuristics. Do not filter out conflicts or automatically
  promote candidates. This measures agreement between correlated RNA models,
  not independent experimental confirmation.

## Model and calibration

The separate classifier uses the [Pelka et al.](https://doi.org/10.1016/j.cell.2021.08.003)
[myeloid matrix](https://datasets.cellxgene.cziscience.com/dcd32c8a-a83d-4e5d-9997-f0c0a23db4c7.h5ad).
Use raw counts, log1p after scaling to 10,000 across all genes, and the
[68-gene panel](../src/scatelier/engine/shared/dc2_audit.py).
Positive ClusterFull labels are `cM04 (DC2)` and `cM05 (DC2 C1Q+)`.
Assign sorted donor IDs to folds by zero-based index modulo five.
Train on folds 0-2 (38 donors, 24,821 cells), calibrate on fold 3
(12 donors, 11,124 cells) and check on fold 4 (12 donors, 6,169 cells).
The cohort was used in earlier regression checks, not a blind external test.

Run `python scripts/fit_dc2_audit.py pelka.h5ad new-model.json` in the
installed environment. It checks the source hash and compares all calibration
bins with scikit-learn. The bundled JSON stores numeric trees, feature names,
a source digest and pooled score histograms, not per-cell records.

The score is the logit from 100 depth-two boosted trees, rounded to hundredths.
For score s, `dc2_tail` = (1 + number of calibration DC2 scores <= s) / 458;
`non_dc2_tail` = (1 + number of calibration other scores >= s) / 10,668.
These are inclusive empirical ranks, not posterior probabilities, p-values
for a discovery test or a coverage guarantee under tissue or donor shift.

## Paired checks

These baseline numbers are for db42032d. See [paired validation](PAIRED_VALIDATION.md)
for the subsequent matched-tissue consensus, QC and doublet changes.

Exact-ID comparisons, author labels or the specified proxy. Each fraction is
reference matches / cells in that column. Supported and conflict are subsets
of all calls, candidates are separate. See [cohorts and modes](SENSITIVITY.md).
Fifteen regression inputs retained identical broad and myeloid labels. These
inputs can overlap in provenance and are not 15 independent clinical studies.

| Input | Scored cells | Reference DC2 | All calls | Supported | Conflict | Candidate |
|---|---:|---:|---:|---:|---:|---:|
| Colon, held-out Pelka donors | 6,169 | 464 | 316/448 | 285/320 | 2/57 | 2/2 |
| Breast, cross-tissue | 9,675 | 337 | 244/501 | 202/336 | 13/56 | 11/27 |
| Lung, 7 HLCA studies | 129,881 | 5,161 | 2,536/2,903 | 1,657/1,747 | 218/363 | 6/6 |
| Developmental and IBD gut | 30,807 | 1,406 | 670/832 | 371/428 | 86/108 | 1/5 |
| Mesenteric nodes, out of domain | 17,482 | 123 | 86/114 | 51/68 | 12/14 | 0/0 |
| Blood, antibody proxy | 6,262 | 92 | 89/91 | 84/85 | 0/0 | 0/0 |
| Additional Crohn study, all samples | 152,509 | 3,559 | 1,863/2,290 | 1,308/1,455 | 154/235 | 20/27 |

The [additional study](https://pubmed.ncbi.nlm.nih.gov/36720220/) was
checked after freezing the model and rules. No claim of independence from
third-party training sets. Use [colon immune](https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7),
asset `1ddca82d-2948-4dbe-8bba-be9de7115bb7`, SHA-256
`1393277112c6e2d3f58796cca6898b7b7423aceb2b6fb86db068fd62dcafab25`.
Run S10 only with raw/X, raw/var, preserved cell IDs and only a constant
leiden column, rare_immune + gut. After prediction, use Celltype values
`DC2 CD1D` and `DC2 CD1D-` as DC2, all others as Other.

Precision was 81.35% overall and 89.90% among supported calls, **but recall
would fall from 52.35% to 36.75%** if only supported calls were kept.
All-call recall was 143/460 in Crohn samples vs 1,720/3,099 in normal
samples (5 and 33 donors respectively, 34 unique). Recall by 10x 3' v1,
v2 and v3 was 464/711, 794/1,539 and 605/1,309. These are confounded
comparisons, not platform or disease effects. In one lung study 38/40
conflicts matched the reference, another reason not to discard them.

To rerun the audit, supply CSV files with unique `cell_id`; reference
`target` must be DC2, Other or unlabeled. No cells may be silently dropped.
An optional prior evidence file checks that the two primary labels agree.

```sh
python scripts/check_dc2_audit.py celltypist_evidence.csv truth.csv --baseline old.csv
```

## QC and doublets

On [the same QC inputs](SENSITIVITY.md#qc), 112,006 rows across eight inputs
retained the prior pass decisions. The 1,820 sample-by-type retention
intervals use Wilson 95% bounds with pre-QC labels. Cells within donors are
correlated: these intervals describe group counts, not biological replicates.

For Kang and breast, 32,479 tested cells have within-capture percentiles
relative to simulated doublet scores (half credit for ties). Untested cells
or inadequate simulations (fewer than 100 or constant) have no estimate.
This is not a doublet probability or a new cutoff. Calls and filtering were
unchanged. This check does not establish a reduction in missed doublets.
