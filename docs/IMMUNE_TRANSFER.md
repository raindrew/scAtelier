# Human immune atlas review (experimental)

**Cell Types > Human immune · Atlas review** is an alternative to, not a
replacement for, [rare review](RARE_IMMUNE.md). Select confirmed human
immune data. Check the individual table and the review table before using
revised labels. Unknown is an abstention, not a reason to delete a cell.
Use another annotation method for a mixed tissue census.
The [retained-label audit](LABEL_RELIABILITY.md) flags possible scope and
confidence issues without revising calls. Review scores are not accuracy.
See [lineage and probe coverage](LINEAGE_SCOPE.md) for additional reasons to
withhold immune labels, granulocyte changes and limits on transfer in mixed libraries.

**细胞类型 > 人免疫细胞 · 跨组织图谱复核**：仅用于已确认物种的人免疫细胞。
不会删除细胞，也不需要另选组织。逐细胞表保留原判、图谱预测及复核理由。
未知不等于低质量或发现新细胞。[髓系状态复核](MYELOID_STATE.md)新增连续评分，
只细化混合类。其后的[跨组织联合复核](ENDPOINT_CONSENSUS.md)可能改判单核与巨噬细胞或暂定补注。
还可选用 [SCimilarity](EMBEDDING_ATLAS.md) 在本机独立核对图谱适用性。默认关闭。
详见[谱系与探针覆盖](LINEAGE_SCOPE.md)：哪些标签暂缓采用、哪些只提示复核，以及混合文库的限制。
请按样本核对分歧和蛋白证据，不要只用分数决定最终标签。
在[标签可靠性复核](LABEL_RELIABILITY.md)中查看原因及范围限制，或问助手“哪些注释需要复核？”。

## Interpretation

- [CellTypist](https://www.celltypist.org/models) Immune_All_High and
  Immune_All_Low give broad and fine predictions. Human_Lung_Atlas
  ([Sikkema et al.](https://doi.org/10.1038/s41591-023-02327-2)) adds
  a tissue-specific check, not an independent assay or a universal atlas.
  No CellTypist weights are bundled. The three SHA-256
  pins in [the rules](../src/scatelier/engine/shared/immune_transfer.py)
  are checked before loading. This option uses the existing model download
  prompt and local inference. No project data go to the model service.
- All models see the same per-cell RNA. No cluster votes. CellTypist scores are not
  calibrated probabilities. The label cutoff is 0.5. Strong atlas support
  requires score ≥0.75 and gap ≥0.2. Missing panels limit the rules;
  fewer than 40% of transfer markers or inadequate leukocyte coverage
  blocks this method. Inspect missing genes and model hashes in
  `reference_model.json`.
- NK is not all ILC. Preserve explicit NK subtypes within ILC, or look
  for concordant atlas and innate evidence. Do not convert a T label
  directly to NK. Compare recruitment versus resident and phagocyte
  programs before moving between monocytes and macrophages. An additional
  high-depth rule needs six resident/phagocyte detections, paired anchors
  and dominance over recruitment and DC signals. Explicit DC1/DC2 calls
  require anchor and atlas support. Missing DC controls can disable these
  refinements without discarding the original subtype.
- In `celltypist_evidence.csv`, compare `transfer_before` with `cell_type`.
  `transfer_prediction` is the raw atlas prediction, even when rejected.
  Original model scores and raw subtypes are retained, not transferred
  to a new label. The review table includes changed labels. A reason
  of `outside_scope` covers predicted structural lineages or corroborated
  structural markers with little immune evidence. `weak_support` is a
  close, weak broad call without accepted fine or strong atlas support.
  These are selective heuristics, not a general novelty detector.

The [myeloid state review](MYELOID_STATE.md) adds project-fitted
coefficients, a continuous coordinate and calibrated reference support.
Compare `axis_before` to `cell_type` and inspect `axis_review` to distinguish
axis refinements from [endpoint switches and provisional calls](ENDPOINT_CONSENSUS.md). Earlier
`transfer_reason` describes only the preceding lung/marker decision.

The optional [SCimilarity step](EMBEDDING_ATLAS.md) runs last. Its fit
assessment is independent of the current annotation, but uses the same RNA.
Inspect `deep_before`, `deep_fit` and `deep_review` separately from the axis.

## Historical paired Mac checks (before myeloid state review)

The colorectal and liver studies below subsequently contributed to fitting
the axis. Do **not** count those comparisons as independent tests of the new model.

Annotation only. All input cells; a single placeholder cluster for the
summary. Labels, proteins and receptor records were not supplied to the
classifier. Each round used public inputs not found in prior project
development records. Rules and predictions were locked before per-cell
comparisons. Third-party pretraining overlap cannot be ruled out.
Neither reference agreement nor enrichment establishes cell identity.

The baseline is general rare review, **including** existing accepted NK
subtypes (NK cells, CD16+ or CD16- NK cells, Cycling NK cells) under ILC
and DC1/DC2 under DC when the broad call was retained.
Apply the same expansion after review. Report agreement over all eligible
cells, including unassigned. Do not interpret subtype expansion as a new
broad-label hit. No doublet filtering, reclustering or donor adjustment.

### Second blind panel (after changes)

[Colorectal cancer GSE146771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146771),
Smart-seq2, 10,468 cells across 10 samples. Use the Smart-seq2 TPM and
Metadata files. Inverting log2(TPM+1) gave totals within one of one million
for every cell. Normalize to log1p CP10K. Align by CellName, not Barcode.
Compare Sub_Cluster names: NK, Mono, Macro/TAM, CD4/CD8, cDC1/2, pDC, Mast,
FollicularB/GCBCell and PlasmaB. These are author RNA labels, not protein truth.

| Target | Eligible | Baseline matches | Reviewed matches |
| --- | ---: | ---: | ---: |
| NK | 903 | 518 | 580 |
| Monocyte | 764 | 654 | 654 |
| Macrophage | 528 | 458 | 458 |
| DC1 / DC2 / pDC | 46 / 89 / 27 | 13 / 39 / 16 | 13 / 39 / 16 |
| All mapped immune | 8,588 | 7,780 | 7,841 |

NK gains in six of nine samples with NK; no losses. Tumor NK 130 to
152/368. Other mapped labels called NK: 17 to 18. One previously matched
B cell became Unknown. Missing CLEC9A limited DC and myeloid revision.
Unknown across all cells: 502 to 1,021, including 262 to 522 of 785 author
CAF/Myofib/Endothelium/Enterocyte/Goblet/Stemlike cells. Only seven newly
withheld calls were in the mapped immune subset; other cells are not
automatically validated rejections.

[10x enriched CD56+ cells](https://www.10xgenomics.com/cn/datasets/cd-56-plus-natural-killer-cells-1-standard-1-1-0),
3′ v1, 8,385 cells: NK calls 7,751 to 8,095; Unknown 23 both times.
Reported FACS purity is 92%; **more calls is not higher accuracy**.
No cell-specific truth. A separate sc_mixology 10x matrix with only
20 matched transfer genes was ineligible, not counted as a successful refusal.

### First blind panel and subsequent replay

| Evidence | Original | First blind | Final replay |
| --- | ---: | ---: | ---: |
| PBMC CD56 gate | 791/1,053 | 824 | 827 |
| PBMC CD14 gate | 1,469/1,504 | 1,474 | 1,474 |
| Melanoma paired T / B | 1,267/1,280; 4,775/4,818 | 1,267; 4,774 | 1,267; 4,775 |
| Liver NK | 888/1,100 | 887 | 921 |
| Liver macrophage | 282/1,175 | 289 | 326 |
| Liver monocyte | 623/636 | 623 | 623 |
| Liver DC2 | 245/335 | 249 | 249 |
| Lung cancer lines: Unknown | 73/274 | 244 | 231 |

These inputs informed the stronger immune safeguards and relative
expression checks. **Final replay is not a second blind test.**

- [PBMC 10k v3](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_protein_v3/pbmc_10k_protein_v3_filtered_feature_bc_matrix.h5):
  7,865 RNA cells. For validation only, take log2(ADT+1), subtract each
  antibody median then each cell median across 17 features. Require one
  of CD56/CD14/CD19/CD3 ≥2, other three <1; for CD3 also require CD4
  or CD8a ≥1. These are proxies; 3,583 eligible. With CD16 ≥1 as well,
  NK matches rose from 779 to 812 of 929. No new NK or monocyte calls
  on other gated classes. Unknown 78 to 70 overall.
- [10x melanoma 5′](https://www.10xgenomics.com/datasets/melanoma-tumor-derived-cells-v-2-2-standard-4-0-0):
  8,499 RNA cells. Exact barcodes; retain productive full-length,
  high-confidence cell contigs. TRA + TRB or IGH + IGK/IGL, excluding
  any opposite-lineage contig passing the same filters. Unknown 89 to
  131 overall, including six additional paired B cells previously
  mislabeled. These pairs cannot establish NK or macrophage truth.
- [Hepatocellular carcinoma GSE140228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140228):
  Smart-seq2 read counts, 7,074 cells, six donors, five sites. Join
  cell_info by Barcode. Map NK, Mono, macrophage, CD4/8, mast and B/plasma
  prefixes, DC-C1/C2 to DC2 and DC-C3 to DC1; omit ILCs and migratory
  DCs (7,038 scored). Unknown 46 to 92. Other mapped labels called
  monocyte: 543 to 514. Macrophage matches rose in three donors and fell
  in one; tumor 179 to 205/546. No independent macrophage protein truth.
- [sc_mixology](https://github.com/LuyiTian/sc_mixology) CEL-seq2 single
  cell lines, sc_celseq2.count.csv.gz. Match Ensembl IDs against the PBMC
  matrix feature dictionary without imputing missing genes. Of 274
  nonimmune cells, 43 still received labels after review, including
  26 macrophage calls. Of the original 73 Unknown and 147 explicit
  structural calls, none was an immune prediction; count these separately
  from false immune assignments. The stricter protection loses some
  rejections to avoid withholding supported immune calls.

## Recheck

Use an installed source checkout. Prepare one row per exact ID in a
separate CSV with `cell_id,target`. Use the canonical label spelling
(e.g. `NK cells`, `Monocytes`, `Macrophages`, `DC2`), `Unknown` for a known
out-of-scope control and `unlabeled` for excluded cells. Freeze predictions
before joining; never use the target to choose a cluster or a threshold.

```sh
python scripts/check_immune_transfer.py celltypist_evidence.csv targets.csv
```

The output contains aggregate counts only. Other-label calls are measured
only among eligible labels, not all cells. Never pool assays into one
accuracy figure. Check minority types, unmatched records, rejection and
per-donor changes separately.
