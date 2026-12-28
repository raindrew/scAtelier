# Tissue-specific myeloid review · 髓系细分

**细胞注释 → 人免疫细胞 · 稀有类型复核 → 组织参考**。来源不明确或混合时保留“通用”。
仅适用于人免疫细胞。外周血、肺与气道、肠道分别使用不同参考；血液模型不预测巨噬细胞。
在“髓系细分”中查看 DC2，在“稀有细胞复核”表核对原标签和标记。
加入[分选参考](CROSS_CHECKS.md#dc2)后，一组肺数据中 534 个 DC2 预测只有 313 个与图谱一致。巨噬细胞标记共表达仅提示复核，不能直接否定 DC2。
该选项为实验性研究工具，不是诊断或自动判定真值的方法。
没有匹配组织的人免疫细胞可选[跨组织复核](SENSITIVITY.md)，仅补充 DC2。下列组织模型直接判定规则与历史结果不含新增一致性复核。

In **Cell Types > Human immune · Rare review**, General keeps the
[original behavior](RARE_IMMUNE.md). Select the matching tissue only for
human immune subsets with broad gene coverage. Use a project branch. Do not
apply to a whole organ, ambiguous tissue mixture, tumor cells or marker-only
panels. This does not resolve DC3, DC precursors or monocyte-derived DCs.
The distinction is not binary; see [Dutertre et al.](https://pubmed.ncbi.nlm.nih.gov/31474513/)
and [Cytlak et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447982/).
Our panels, thresholds and coefficients are project choices, not published cutoffs.

## Reading results

- `cell_type` is the final broad label. `myeloid_label` retains that label
  except for DC2 within DC. Use the latter for the embedding and subclustering.
  A pre-existing broad DC with a DC2 subtype or a cDC2 review call already
  counts as DC2 in **both** arms. No cluster majority voting.
- See [consensus](SENSITIVITY.md) for supplementary calls. In cross-tissue
  mode the score is median DC2 support (zero for dissenting models).
  For a matched tissue, `myeloid_prediction` and `myeloid_score` are the candidate class and
  maximum softmax score on eligible cells, **not** a calibrated probability
  or the confidence of the final label. Other is never applied.
  `myeloid_applied` indicates a change from general review. First-stage
  predictions are retained; superseded subtypes are withheld. A general review
  conflict keeps the prior call. Blood may retain a pre-existing macrophage.
- Full evidence: `celltypist_evidence.csv`. The shorter `rare_review.csv`
  includes changes, conflicts and lung DC2 calls with three or more of
  C1QA, C1QB, C1QC, FOLR2, LYVE1, MARCO, FABP4 and MERTK. The latter appear
  in `resident_markers`, even if no label changed. Inspect co-expression
  and independent evidence, not just one marker or a model score.
- `reference_model.json` records coverage, model identities and thresholds.
  Methods drafts include version and coefficient digest. Use trusted
  [CellTypist models](PBMC_REFERENCE.md) only. Our runs used CellTypist
  1.7.1 and scikit-learn 1.9.0; original immune estimators report 0.24.1.
  The version mismatch remains a warning. Those models are not redistributed.

## Model and inputs

[myeloid-v1](../src/scatelier/engine/shared/myeloid.py) consumes log1p
counts per 10,000. Six marker sets each contribute a sum and detection
count, plus 16 individual genes. Per tissue: class-balanced multinomial
logistic regression, L2, C=0.12, population SD scaling without centering.
The intercept and original-scale slopes are rounded to five decimals.
Only numeric coefficients and class names are bundled, not expression,
identifiers, external model weights or executable serialization.
SHA-256 of [the JSON](../src/scatelier/engine/shared/myeloid_v1.json):
`aa039235fe8a717f722718f849051a05f613f82a02ab2ae8029a92dfd735f1e1`.

Only compatible myeloid, DC and unresolved calls without another protected
rule or assigned DC1, migratory DC or pDC subtype are eligible. DC2 needs
score >=0.85, one of CD1C/CLEC10A/CD1E/FCER1A, two antigen presentation
and two shared myeloid hits. Monocyte and macrophage changes need >=0.95
and three hits in the corresponding panel. Lung non-DC to DC2 requires
three core hits, or two if fewer than three resident hits and the prior
label is not monocyte. Lung macrophage to monocyte changes are blocked.
Missing genes count as zero; more than a quarter missing in any panel or
more than two missing single features stops tissue review.

Training split, in concatenation order. For subsampling use pandas
`sample(n=..., random_state=19).sort_index()` in source row order.
Keep labels outside the expression matrix.

- [Hao PBMC](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378),
  RNA GSM5008737 and ADT GSM5008738. Join unique identical cell IDs.
  [ADTnorm metadata](https://github.com/yezhengSTAT/ADTnorm/tree/142ac08274083a91bf27a8c437042ad2447a4f5f/data)
  for donor grouping. L2, four donors: 13,209 cells, 8,112 selected by
  study-specific antibody gates (96 DC2-like, 2,463 classical monocyte-like,
  5,553 clear lymphoid negatives). See `protein_targets` below for exact gates.
  Only RNA is an input at prediction time.
- [HLCA core](https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0),
  584,944-cell edition, Immune at level 1, raw counts, `ann_finest_level`.
  Banovich_Kropski_2020 (22,500), Meyer_2019 (9,500), Teichmann_Meyer_2019
  (all 8,128). 46 donors, 1,832 DC2, 6,981 monocytes and 16,947 macrophages.
- [Elmentaite gut](https://doi.org/10.1038/s41586-021-03852-1), Adult and
  Pediatric, categories Myeloid, B cells, T cells and Plasma cells,
  `Integrated_05`, provided log1p CP10K. Sample 35,000: 418 cDC2, 170 monocytes
  and 1,234 macrophages. Exact atlas labels only: e.g. Lymphoid DC must
  **not** match the substring Mph. Remaining labels are background for fitting.

## Paired validation

Historical results for the tissue classifier before the additional sorted
comparison. See [current rules, sources and paired results](CROSS_CHECKS.md#dc2)
for the alternate DC2 path, including the additional output columns.

Mac, Python 3.13, S10 only. Same cells and underlying model calls before
(general review at `d3a05c3`) and after. Expression only, no reference,
donor or study labels used for prediction. Pooled F1 in percent (before to
after), not overall accuracy. Unknown predictions count as misses for
reference positives. Splits are separate from local fitting; prior exposure
in CellTypist training or atlas integration cannot be excluded.

| Evaluation subset | Scored / input | DC2 | Monocytes | Macrophages |
| --- | ---: | ---: | ---: | ---: |
| HLCA Misharin_2021, 2 held-out donors | 35,116 / 35,116 | 9.41 to 51.11 | 85.41 to 86.44 | 95.03 to 95.05 |
| Gut First trim, 11 sample labels | 2,845 / 2,845 | 57.69 to 61.89 | 62.50 to 73.79 | 53.02 to 67.09 |
| Gut Second trim, 5 sample groups | 9,529 / 9,529 | 50.04 to 56.11 | 53.28 to 73.65 | 79.42 to 80.87 |
| Hao E2L2, four separate donors, selective ADT proxies | 6,262 / 12,084 | 96.70 to 97.27 | 99.73 to 99.75 | not tested |

- Lung was first scored after the lung guard was fixed. Of 685 DC2,
  true positives rose 34 to 310, false positives 4 to 218. Recall rose
  4.96% to 45.26% but precision fell 89.47% to 58.71%. Of 218 disagreements,
  210 were atlas macrophages. Both donor DC2 F1 scores improved (15.12 to
  39.25 and 4.22 to 58.86). Broad DC F1 rose 49.36 to 52.90, but one donor
  declined. Equal-donor macrophage F1 fell slightly (93.400 to 93.387).
  Of 382 DC2 calls flagged for resident markers, 206 matched DC2 and 175
  matched macrophages. The post-audit flag does not change predictions.
- First trimester uses the complete `Sample name` field; lower-case
  `sample name` contains 1,871 literal missing values. Regrouping did not
  change the pooled cell counts. Sample labels are not verified donor IDs.
  First-trimester monocyte
  precision fell 86.67% to 76.31%. In post-audit reruns, three second-trimester
  and one sorted cell no longer inherited an incompatible DC2 subtype after
  a cDC1 or migratory reassignment. RNA atlas labels are comparator labels,
  not independent protein measurements or lineage proof.
- E2L2 has 92 DC2-like positives (88 to 89 hits, two false positives),
  2,393 monocyte-like positives and 3,777 negatives. 5,822 ambiguous cells
  are explicitly unscored. Gates on antibody counts normalized to 10,000
  enrich clear phenotypes; this is not general PBMC accuracy. Other captures
  of these donors were used in earlier benchmarks.
- Separate [Villani et al.](https://doi.org/10.1126/science.aah4573)
  [GSE94820](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94820):
  exact GEO sample title to sorting gate, TPM summed by gene then log1p
  CP10K. Discovery: DC2 calls in CD1C gate 134 to 176 of 192; in monocyte
  gates 1 to 3 of 372. Monocyte agreement 314 to 323 of 372. Another
  125 CD1C-sorted cells: DC2 calls in CD32B 42/47, CD36CD163 18/47,
  CD163 19/31. Positive-only gates cannot establish specificity. CD1C
  sorting is not pure DC2 truth; no donor independence claimed here.
- Other regression inputs: HLCA Krasnow_2020, Jain_Misharin_2021,
  Misharin_Budinger_2018, Lafyatis_Rojas_2019, Nawijn_2021,
  Barbry_Leroy_2020, gut Pediatric_IBD and the **training** control
  Teichmann_Meyer_2019. Do not pool these with held-out results. Evaluation
  included 14 inputs, 181,589 cells including the control and unscored cells.
  These figures do not assess preprocessing losses or imply a clinical use.

## Run locally

Use an installed development environment. Keep all manifests, H5ADs,
reference files and results outside the repository. No automatic data downloads.
Paths are relative to the manifest. Matrices must have unique cell IDs,
human gene symbols, counts in X for blood/lung training and normalized
`layers["lognorm"]` for gut. The [fit script](../scripts/fit_myeloid.py)
takes three arrays of training cohorts, in the order above:

```json
{
  "blood": [{"matrix":"L2.h5ad","reference":"L2-adt.csv"}],
  "lung": [{"matrix":"lung.h5ad","reference":"lung.csv"}],
  "gut": [{"matrix":"gut.h5ad","reference":"gut.csv"}]
}
```

Training CSV: `cell_id` plus all 228 named ADT count columns for blood;
`cell_id,fine` for each atlas. The fit reproduces the v1 CSV intermediate
in memory. Compare parsed coefficients, not JSON whitespace. Solver and
library versions can affect the final digits. The tool never updates the app.

[Regression manifest](../scripts/check_myeloid.py), one entry per cohort:

```json
{
  "study": {"tissue":"lung","matrix":"heldout.h5ad","reference":"truth.csv",
            "baseline":"general/celltypist_evidence.csv",
            "candidate":"lung/celltypist_evidence.csv"}
}
```

Truth CSV: `cell_id,target`, optionally `donor`. Include **every** cell once.
Use DC2, Monocytes, Macrophages, OtherDC, Other or unlabeled. Map remaining
DCs (including pDC) to OtherDC for broad DC checks. Never treat ambiguous
labels as negatives. Keep reference and donors out of annotation inputs.
Inspect the paired results before accepting a new baseline.

```sh
python scripts/fit_myeloid.py fit.json refitted.json
python scripts/check_myeloid.py suite.json --record frozen.json
python scripts/check_myeloid.py suite.json --check frozen.json --rerun --exact
```

Without `--rerun` the checker reads existing CSVs. With it, both trusted
immune models must be installed locally. It checks input hashes, one-to-one
IDs, original broad calls, consistency of broad/detail labels and drops in
pooled F1, precision, recall, mean and individual group F1 versus the saved
candidate. Group F1 includes groups with reference positives only.
`--exact` also checks every final detail label including unscored cells.
A pass means reproducibility against a reviewed baseline, not that every
metric improved over General. Positive-only tasks measure recovery only.
