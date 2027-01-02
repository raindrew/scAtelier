# Myeloid state reference (experimental)

**细胞类型 > 人免疫细胞 · 跨组织图谱复核**。在逐细胞表看髓系复核前标签、
参考倾向、单核至巨噬位置和支持度。位置接近 0 偏单核、接近 1 偏巨噬，
不是时间、分化方向或细胞来源。支持度属于参考倾向，不能解释为最终标签正确率。
状态轴本身只细化此前的 MNP 和 Mono-mac。其后的[跨组织联合复核](ENDPOINT_CONSENSUS.md)
可能改判有分歧的单核或巨噬标签，或为部分未分配细胞提供暂定标签。
证据不足或树突证据占优时不报位置。按组织和供体查看分歧，优先对照独立蛋白。
不适合全组织普查、自动删细胞或临床判断。默认注释方法不变。

**Cell Types > Human immune · Atlas review**. This axis supplements
[the existing review](IMMUNE_TRANSFER.md); it does not replace the three
CellTypist references. No new controls, downloads or uploads. Use confirmed
human immune subsets. A whole-tumor input is a stress test, not intended use.

## Reading a cell

- In `celltypist_evidence.csv`, compare `axis_before` (after earlier review)
  to `cell_type`. `transfer_before` is an earlier baseline. The axis may
  refine **only** MNP and Mono-mac, not flip Monocytes or Macrophages.
  No cells are filtered. The axis itself leaves rare decisions and Unknown untouched.
  The subsequent [endpoint review](ENDPOINT_CONSENSUS.md) can change labels:
  distinguish `consensus` and `recovered` from the axis-only `revised` below.
- `axis_position`: 0 monocyte-like to 1 macrophage-like, from the relative
  endpoint logits. This is RNA similarity, **not** pseudotime, an ontogeny
  claim or a posterior probability. `axis_program` is the leading unmerged
  program; `axis_prediction` is the leading class after combining the two
  macrophage programs. They need not have the same name.
- `axis_support` is the largest temperature-scaled three-class score for the
  reference proposal. It is **not** confidence in the final label. The five
  cohort classifiers use the same RNA and overlap with pooled fitting;
  `axis_votes` counts agreement, not independent experiments.
- The model needs at least 90% of the 119 symbols and ten detected panel
  genes per cell. Insufficient coverage gives `insufficient`; a DC winner
  gives `dc_conflict`. Both omit position and support. Blank review means
  out of scope. No missing value is treated as an endpoint.
- A refinement requires support >=0.85 and agreement from >=4 of 5 cohorts.
  `revised` records a refinement. `disagreed` retains a different label,
  including unresolved cells below the cutoff. `supported` and `uncertain`
  are strong and weak agreement. Revisions and disagreements, including
  DC conflicts, appear in the review table. Inspect the underlying sample,
  independent assays and doublet evidence, not just the high scores.
  The Methods draft and `reference_model.json` identify the fitted model.

## Training and calibration

Five strata, four source studies. The atlas is fitted here, not an external
pretrained model. Use original study terms and cite the data providers.
No reference matrices or participant identifiers ship with the software.

| Stratum | Selected cells before the detection floor | Group key and source |
|---|---:|---|
| crc | 1,454 | Sample, [GSE146771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146771), colorectal cancer Smart-seq2 |
| gut | 1,944 | sample prefix, adult and pediatric [Elmentaite et al.](https://doi.org/10.1038/s41586-021-03852-1) |
| ibd | 1,263 | sample prefix, Pediatric_IBD from the same atlas |
| liver | 12,887 | Donor, [GSE140228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140228), hepatocellular carcinoma Smart-seq2 and droplet, shared groups kept together |
| lung | 15,815 | donor_id, Banovich_Kropski_2020 from [HLCA core](https://doi.org/10.1038/s41591-023-02327-2) |

Use the sorted union of the myeloid and DC2 audit genes. Normalize on
the full RNA library before selecting the panel. Use log1p CP10K from
counts, log1p(TPM/100) from inverse log2(TPM+1) for crc, and the gut
atlas log-normalized values. Absent genes are zero. Match exact cell
IDs. For lung sample 22,500 immune cells; for each gut stratum restrict
to Myeloid, B cells, T cells and Plasma cells and sample up to 35,000.
Use pandas sample, random_state=19, restoring original order before
lineage selection. Gut groups are sample names before the first hyphen,
**not verified donor identities**.

Map author subtypes: crc Sub_Cluster Mono, Macro/TAM, cDC1/2 or pDC;
liver celltype_sub Mono, macrophage (Mφ) or DC prefixes; gut Integrated_05
Monocytes, Macrophages (including LYVE1+ and MMP9+ inflammatory), cDC1/2
or pDC; HLCA finest classical/non-classical monocytes, alveolar (including
proliferating, CCL3+, MT-positive), interstitial perivascular or monocyte-derived
macrophages, DC1/2, migratory or plasmacytoid DC. Exclude other classes.
Preserve original subtypes in `state`; the four prespecified inflammatory
subtypes are listed in [the fitter](../scripts/fit_myeloid_state.py).

Prepare one CSV per stratum with columns `cell_id,donor,cohort,target,state`
and one column per symbol. Use unique cell IDs, globally distinct group keys
in `donor`, and targets `dc`, `mac`, `mono`. From an installed source tree:

```sh
python scripts/fit_myeloid_state.py crc.csv gut.csv ibd.csv liver.csv lung.csv --output local.json
python scripts/check_myeloid_state.py celltypist_evidence.csv reference.csv
```

For the second command supply separate `cell_id,target` rows for **every**
ID. Use Monocytes, Macrophages, other (known negative) or unlabeled.
Never use model predictions to define truth. Score each study separately.
A refit does not replace the checksum-pinned file.

Reserve every fourth sorted group starting with the first in each stratum.
Group separation prevents within-group leakage, not all possible overlap
with third-party pretraining. Of 33,363 cells, 137 fell below the detection
floor. Fit on 27,069 cells (56 groups), calibrate on 6,157 (22 groups).
L2-normalize rows; train logistic models (C=4), balancing pooled programs
across cohorts and weighting groups by square root of size within program.
Marginalize the two macrophage logits by log-sum-exp. Cohort models balance
lineages and groups. Minimize group-balanced log loss on held-out groups
for one temperature (1.1606961). Aggregate coefficients only, SHA-256
`482b4b8fff57e715f2172f31ce5fc299531672d092ff8ff7ee863928bb24d39a`.

## Independent checks and replays

Mac annotation only. All input cells, one placeholder cluster for summaries.
No target, protein, clinical variable or tissue supplied to the classifier.
The run used new inputs not found in earlier project development records.
Freeze predictions before matching by exact ID. RNA author labels are
agreement checks; protein gates are independent measurements, **not**
definitive lineage truth. The same paper can supply several panels.

- First blind pass: ESCA macrophage matches fell from 2,996 to 2,985 and
  melanoma from 271 to 270. Added droplet coverage and an inflammatory
  program, then locked the revised model before kidney and organ testing.
- Kidney gained three macrophages but lost one net monocyte. Preserving
  corroborated subtypes helped on replay, but UCEC subsequently lost two
  monocytes. Requiring a majority still gave two harmful flips out of
  six changes in the subsequent OV-FTC, THCA and PAAD test. The final
  axis **does not switch explicit identities** or use a tumor exception.
- Only MYE and LYM were still blinded at the final policy freeze.
  A patient-ID overlap check failed. Conservatively exclude 5,875 MYE
  and 441 LYM cells across four recurring IDs, whether or not they denote
  the same people. Three new IDs remain. Do not count these panels as
  independent studies or use earlier replays as final blind estimates.

**最终结果**：排除编号重叠后 196,470 个细胞有逐细胞核对记录，130,726 个有
状态评分。12 个混合类被细化，其中 9 个有作者标签且相符，另 3 个无对应标签。
只有最后两行是最终策略锁定后才解盲的新患者子集，均未改判。多器官单核蛋白
候选仅命中 63/378；不能宣称解决了患病组织的单核与巨噬混淆。

Final policy vs. pre-axis. Matches include **all** reference positives;
unscored and Unknown remain in the denominator. AUC ranks the continuous
coordinate only among scored two-endpoint references, not all cells.
A dash denotes missing contrast, not zero. Counts unchanged unless shown.

| Panel | Cells | Mono matches | Macro matches | AUC (scored endpoints) |
|---|---:|---:|---:|---:|
| ESCA | 7,673 | 1190/1358 | 2996 to 3001/4825 | .868 (5575) |
| Melanoma | 7,186 | - | 271/420 | - |
| Blood CITE | 62,962 | 4154/4155 | - | - |
| Kidney | 28,930 | 12162 to 12163/13128 | 6459 to 6461/8796 | .994 (18373) |
| Organ CITE | 28,288 | 63/378 | 212/227 | .880 (508) |
| UCEC | 8,808 | 1226/2194 | 2880/4194 | .799 (5381) |
| COVID blood CITE | 38,652 | 153/230 | - | - |
| OV-FTC | 3,888 | 317/418 | 3212/3278 | .957 (3648) |
| THCA | 5,312 | 429/506 | 2256/3326 | .897 (2534) |
| PAAD | 2,853 | 257/464 | 1267 to 1268/1379 | .969 (1590) |
| MYE new IDs | 1,744 | 932/1024 | 441/524 | .955 (1447) |
| LYM new ID | 174 | 3/8 | 126/143 | .693 (145) |

The last two panels contain no automatic refinements. LYM has only eight
monocyte labels. Do not infer improved classification from conditional AUC.
Three melanoma refinements lacked a mapped comparison. Only two of the
nine corroborated refinements were in tumor rows (kidney).

Evaluate the pooled three-class scorer separately on reference dc/mac/mono
(including pDC as dc), >=10 genes, regardless of upstream decision.
Equal weight per group; ten equal-width top-score bins for ECE; multiclass
Brier is the sum across classes. Before/after temperature scaling:

| Panel | n | ECE | Brier |
|---|---:|---:|---:|
| Calibration, not test | 6157 | .0285 to .0076 | .2297 to .2292 |
| ESCA | 7132 | .0338 to .0159 | .3257 to .3241 |
| Kidney | 26940 | .0058 to .0300 | .2411 to .2430 |
| UCEC | 8119 | .0725 to .0498 | .3493 to .3434 |
| OV-FTC | 3880 | .0288 to .0515 | .1206 to .1248 |
| THCA | 5262 | .1212 to .1008 | .3983 to .3876 |
| PAAD | 2259 | .0358 to .0193 | .2668 to .2652 |
| MYE new IDs | 1742 | .0302 to .0165 | .1834 to .1831 |
| LYM new ID | 174 | .1018 to .1012 | .4589 to .4514 |

Calibration worsened on kidney and OV-FTC. Do not generalize to a new
organ without testing. Single-class protein gates cannot establish
three-class calibration. See [the evaluator](../scripts/check_myeloid_state.py).

### Evaluation sources

These splits describe the **axis** alone. Six GSE154763 panels were later
used to develop [retained-label review](LABEL_RELIABILITY.md); they are
not independent tests of that second model.

- [Cheng et al., GSE154763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154763):
  eight cancer panels, 10X5; invert log1p then rescale each row to log1p
  CP10K. Match MajorCluster Mono/Macro, never pool with training cancers.
  [GSE115978](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115978)
  melanoma Smart-seq2 counts: author Macrophage label only for this contrast.
- CITE: keep RNA separate; center log2(ADT+1) by its per-cell median and
  percentile rank each antibody within donor or sample. Require CD3, CD19,
  CD56 each below .85, CD64 >=.50 and CD11b >=.40 except as noted.
- [GSE269478](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269478):
  blood monocyte-enriched matrix, ten subjects; CD14 and CCR2 >=.60,
  CD1c <.75 and CD206 <.70. Not a macrophage specificity test.
- [GSE296669](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296669):
  blood, lung, spleen and jejunum, three donors, stimulation included;
  exclude HTO. Mono-like: CD14 and CD62L >=.60, CLEC12A >=.50 and CD169
  <.65. Macro-like: CD169 >=.80, CD62L and CLEC12A <.50, HLA-DR >=.50.
  Twenty-one macro-like gates occurred even in blood. Treat these as
  contrasting phenotypes, not validated tissue macrophages.
- [GSE155222](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155222):
  six patient CITE runs, 33 sample files (17 distinct sample names).
  Match CSV barcodes within run; some metadata lists differ from the files,
  so do not infer patient counts or severity strata. Rank by sample name.
  CD14 >=.80, CD64 >=.75, CD11b >=.70, CD1c and CD206 <.85. Of 230
  proxy positives, 57 were called T and 11 NK upstream. This is a warning
  about gate specificity and/or upstream classification, not proof of either.
