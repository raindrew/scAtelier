# Local SCimilarity review (experimental)

**细胞类型 > 人免疫细胞 · 跨组织图谱复核 > SCimilarity**，默认关闭。
仅建议用于确认是人的免疫细胞子集。首次使用需同意下载模型；细胞数据不上传。
先看匹配数和未匹配原因，再逐细胞对照图谱前标签、候选和最终标签。
低覆盖、跨供体不一致、标记冲突时保留原判。匹配不等于正确，未匹配不等于低质量。
不要据此删细胞。尤其在固定组织和肿瘤中，请分样本核对标记与独立蛋白。

In Cell types, choose human immune atlas review and opt in to SCimilarity.
This does not replace the default annotator or filter any cells. Use human
immune subsets with gene symbols, preferably counts. It is not a tumor
classifier, clinical test or automatic validation of the current labels.

## What runs

- Architecture: [Heimberg et al.](https://doi.org/10.1038/s41586-024-08411-y),
  [upstream implementation](https://github.com/Genentech/scimilarity).
  We use the [SAIL retraining](https://huggingface.co/sail-mskcc/scimilarity_expanded_model/tree/3c98677160b297eedc017e9ba2762352690aaf24),
  not the original weights. The model card reports 39.5 million human
  non-cancer 10x training cells. Disease, tumor, fixation and non-10x
  transfer are experimental. Overlap with pretraining cannot be ruled out.
- GUI: consent before downloading missing references. Scripted runs:
  `method="immune_transfer", deep_reference=True` permits downloading.
  For offline use, supply the usual [CellTypist models](IMMUNE_TRANSFER.md)
  plus `gene_order.tsv` and `encoder.ckpt` (together <125 MB) under
  `~/.scatelier/models/sail/3c98677160b297eedc017e9ba2762352690aaf24/`.
  Set `SCATELIER_MODELS` to replace the models root. HTTPS requests contain
  no expression data. On integrity failure replace the damaged file with
  the pinned revision. Bytes and SHA-256 are checked even on a cache hit.
- No remote code or checkpoint pickle loading. The local NumPy/SciPy
  implementation reads only the required fixed-shape numeric buffers.
  Align to 28,231 symbols before log1p CP10K; invert supplied log1p CP10K
  first. Three dense, batch-normalized PReLU layers, 128-D unit output.
  Local comparison with a PyTorch 2.12.1 evaluation on 256 development
  cells: max absolute component difference 5.82e-7 or less.
- This is a **compact local atlas**, not the upstream search index.
  Fit is computed without cluster, sample, phenotype, current prediction
  or protein columns. It uses the same RNA, not independent biological truth.

## Reading celltypist_evidence.csv

`deep_genes` and `deep_fraction` measure detected genes and fraction of RNA
retained. `deep_fit` separates five cases. All gates are heuristics,
not calibrated probabilities or a test that a tissue is in distribution.

| Fit | Meaning |
|---|---|
| panel | Fewer than 10,000 shared genes in the input panel |
| shallow | Fewer than 400 detected or less than 70% RNA retained |
| distant | Top cosine below 0.93 |
| ambiguous | Gap below 0.015 to the best other class, or another donor of the same class fails to reach 0.90 and beat every competing class |
| matched | Passed all checks, including the distinct donor requirement |

Read `deep_label`, `deep_similarity`, `deep_gap`, `deep_other` (second donor)
together. The GUI warns when less than half the input matches. This is a
review cue, not a pass mark. The table summary and local assistant also
flag low coverage separately for predicted monocytes and macrophages
(at least 20 predictions, fewer than half passing fit). This includes
matched conflicts: fit is not label agreement. Structural is a competing class, never a label
assigned by this step. Do not generalize from just the matched cells.

`axis_before` precedes [axis and consensus](ENDPOINT_CONSENSUS.md);
`deep_before` follows them and precedes the final `cell_type`. Only
`deep_review=switch` or `provisional` changes this last step. A conflict
retains the original label. A blank means no accepted match. This step:

1. Never undoes a rejection, a rare rule, a structural flag, or an earlier
   axis change. Only consider retained, assessed monocyte/macrophage
   endpoints or unchanged Unknown with a broad myeloid endpoint proposal
   and no axis review. No subtype or prior label support transfers to a change.
2. Require at least two myeloid markers. For monocytes require at least two
   monocyte hits, more than possible resident hits. For macrophages require
   at least two resident hits, more than possible recruitment hits, at least
   one phagocytic hit, and at most one possible monocyte hit (none for a switch).
   Possible hits include unmeasured probes. Panels: `immune_transfer.PANELS`.
3. Keep both results for review. Check the original RNA and matched
   protein, particularly if samples differ in detection depth. A provisional
   recovery can still be wrong. An earlier score is not final-label accuracy.

## Reference construction

All four sources are **development** data. CELLxGENE dataset version IDs:

| Panel | RNA rows used as input | Version |
|---|---:|---|
| [Kidney](https://doi.org/10.1126/science.aat5031) | 7,803 | 281f6735-10c8-492e-be93-ccdc5b3d0170 |
| [Alveolar](https://doi.org/10.1016/j.immuni.2023.01.032) | 35,699 | 798eff30-642d-438d-8df7-9db4ced968ed |
| [Renal cancer](https://doi.org/10.1016/j.ccell.2022.11.001) | 48,000 | 8784de63-bec2-49ae-b147-8f16108cecce |
| [Archival lung cancer](https://doi.org/10.1101/2024.11.01.621259) | 35,954 | 4ca422ae-e4ad-4884-9073-7c3799cd9143 |

Keep cells with at least 400 detected features and 70% counts retained.
Harmonize original subtypes to monocytes, macrophages (including Kupffer),
B, T, NK, plasma, mast, granulocytes, DC, pDC or structural; skip unmapped
types. Group unit vectors by study, donor and original subtype. Average
groups of at least 20, normalize to unit length and round to six decimals.
The 356 centers summarize 109,399 cells across 32 study-specific donor
groups. No individual vectors, barcodes or original donor IDs are shipped.

To rebuild from aligned panels, supply `study,donor,subtype,label,e0,...,e127`.
The shipped JSON is checksum pinned. For comparison, supply all IDs in a
separate `cell_id,target` CSV with Monocytes, Macrophages, other or unlabeled.

```sh
PYTHONPATH=src python scripts/build_embedding_atlas.py panel.csv local-centers.json
PYTHONPATH=src python scripts/check_myeloid_state.py celltypist_evidence.csv truth.csv
```

## Local paired checks

Annotation only versus main `f3d29ef`, option off versus on. Same cells,
raw counts and a single placeholder cluster; no phenotype column used.
Lock RNA inputs and predictions before scoring. CELLxGENE: use raw (X
if raw absent) and feature names. For renal cancer development, Crohn,
endometrium and marrow CITE, use the lowest 48,000 SHA-256 hex digests of
UTF-8 cell IDs, restoring input order. Other panels use all cells.

Count exact names against author labels ending in monocyte or macrophage
(plus Kupffer cell). Include all target cells, even if unresolved or not
matched. These are recall counts, not overall accuracies. Missing classes
may reflect annotation granularity. Whole tissues stress-test scope; they
are not the recommended input. Do not pool across studies.

**Initial holdouts and subsequent replay.** The initial frozen rule allowed
one recruitment/monocyte hit. It lost 15 existing macrophage matches in
endometrium and seven in lymphoma, despite net gains elsewhere. The stricter
program checks above were designed after opening these labels. The last
column of each comparison is a **replay**, not a second blind evaluation.
The two archival FFPE tissues share a study with development lung, not cells
known to be shared. Independence at the study level is not claimed there.

| Dataset (RNA cells) | Monocytes: base / first / replay of target | Macrophages: base / first / replay of target |
|---|---:|---:|
| [Fixed PBMC](https://doi.org/10.1093/nar/gkae1186) (7,750) | 5933 / 5933 / 5933 of 6042 | n/a |
| [Breast FFPE](https://doi.org/10.1101/2024.11.01.621259) (10,689) | 2 / 12 / 2 of 429 | 153 / 153 / 153 of 237 |
| [Liver](https://doi.org/10.1038/s41467-026-71537-2) (32,900) | 7448 / 7620 / 7606 of 8533 | 798 / 826 / 822 of 1529 |
| [Crohn ileum](https://doi.org/10.7554/eLife.91792) (48,000) | 414 / 513 / 455 of 1247 | 1723 / 1716 / 1729 of 2021 |
| [Endometrium Flex](https://doi.org/10.1172/jci.insight.202443) (48,000) | n/a | 884 / 869 / 884 of 1573 |
| [Lymphoma FFPE](https://doi.org/10.1101/2024.11.01.621259) (39,713) | n/a | 716 / 758 / 758 of 3075 |

In replay, the liver, Crohn, endometrial and lymphoma panels gained 84, 29,
1 and 43 provisional calls respectively. Of these, 76, 26, 0 and 42 agreed;
one liver call had no mapped target. Only 7,400/39,713 lymphoma cells
matched the atlas; 42 added matches do not establish high recall. Breast
FFPE monocytes remain poorly resolved. A different probe panel or disease
state may produce different errors.

**Protein proxies.** Score only after locking predictions. No ADT was used
for mapping. Per library, take log2(1+ADT count), subtract each cell's
median across antibodies and rank each feature as a percentile. These gates
are sensitivity checks, not validated sorting labels.

- [GSE194122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122)
  marrow CITE, 48,000 paired cells from 12 batches, 9 donors. CD14 >=85th,
  CD64 >=80th, CD11b >=65th, CD3/CD19/CD56 <75th and CD1c <85th:
  2,804 / 2,806 / 2,804 matches of 2,853. No final improvement.
- [GSE199219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199219)
  breast tumors CID4040 and CID4513: 14,888 nonempty ADT matches among
  15,406 RNA profiles, within-library barcode join after removing the RNA
  suffix. Exclude control features. CD14/CD64 >=60th, CD11b >=50th,
  CD1C/CD3/CD19/CD56 <85th; CD206/CD163 both >=70th for macrophage-like,
  both <50th with CCR2 >=65th for monocyte-like. Same 23/31 and 0/4 before
  and after. None of 18 changes had a gate label. These two libraries are
  supplementary, not evidence of benefit. Excluded a previously seen sample
  from this study. Donor overlap with earlier breast studies is uncertain.

**中文解读**：首轮盲测发现驻留与单核信号共存时容易误改。收紧条件后，原数据回放中
子宫内膜不再丢失原先匹配的 15 个巨噬细胞，但仍有 1 个暂定补注与作者标签不符。
淋巴瘤新增 42 个匹配，乳腺癌固定组织单核细胞仍只有 2/429。配对蛋白没有显示净提升。
上述回放不能当作新盲测，蛋白门也不能当作所有细胞的真值。

## Additional frozen-rule checks

No prior local use was identified for these three CELLxGENE studies.
The two target classes were merged in one source, so a skin cohort was
added to examine separate endpoints. The rules were held fixed throughout.
After scoring, a per-label **warning only** was added and replayed against
the locked predictions. It does not change the calls.

- [Healthy marrow, BD Rhapsody WTA](https://doi.org/10.1038/s41590-021-01059-0),
  13,165 cells: monocyte agreement unchanged at 251/260.
  One provisional call had no harmonized target.
- [Metastatic colorectal cancer study, BD Rhapsody WTA](https://doi.org/10.1186/s12943-025-02430-7),
  75,104 cells. The 11,122 mononuclear phagocytes cannot validate
  monocyte vs macrophage identity. Counting either call: 10,116 to
  10,259 matches, but **16,412 to 16,417 calls outside that class**.
  Of 148 provisional calls, 143 agreed at this broad level; two were
  neutrophils and three conventional DCs. None of 185 switches between
  endpoints can be adjudicated. In metastatic samples alone: 4,178 to
  4,247 of 4,674, with 5,700 to 5,705 outside. Of 15,710 neutrophils
  called monocyte or macrophage, 15,671 were distant. Only 2,728/19,512
  predicted monocytes passed fit despite 41,551/75,104 matches overall.
  Do not use these calls to estimate composition.
- [Skin, 10x 3' v3](https://doi.org/10.1038/s41419-021-03724-6), 24,126 cells:
  six of seven provisional assignments agreed. Psoriasis: monocytes
  27 to 28 of 187, macrophages 75 to 75 of 117. Controls: monocytes
  4 to 4 of 26, macrophages 188 to 193 of 238. Most gains were in controls.

**新增盲测**：健康骨髓单核细胞无变化。银屑病组只多匹配 1 个单核细胞，
不能据此推断在患病组织普遍有效。肝转移研究里作者合并了单核与巨噬细胞，
无法核验两者互换；大量中性粒细胞被误判。软件提示分类型覆盖不足，
不会自动删除或强行重命名这些细胞。低覆盖本身不等于错误。

CELLxGENE evaluation versions (H5AD):

| Panel | Dataset version |
|---|---|
| Fixed PBMC | d589c7d3-04e0-4ab2-b42b-218cbfe1bb7c |
| Breast FFPE | 5466ce85-7f19-49e2-9a1b-54646bb84708 |
| Liver | 8e0fcb64-735c-4fcb-a74b-12a3518683d1 |
| Crohn | 1c50a768-ad69-4aa8-9f68-5891c1c9c4be |
| Endometrium | cf7d5037-4cda-42ef-8375-19f1f3f9deea |
| Lymphoma | e9b97c4b-5000-488d-b2e4-505bfb327671 |
| BD marrow | a58b36e0-fafe-40d6-a4ca-a659cfe9a1f8 |
| BD liver | a3bcb68b-a36d-460f-bdde-da4fc0771c8c |
| Skin | 75eae05f-4f07-4518-a434-ea0a0d7ac616 |
