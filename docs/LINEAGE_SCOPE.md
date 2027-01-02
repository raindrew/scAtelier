# Lineage and probe coverage / 谱系与探针覆盖

In **Human immune · Atlas review** (experimental), inspect **Lineage signal**,
**Marker coverage** and the original prediction together. This is not a
whole-tissue classifier. No cells are deleted. No extra model download.
The standard cluster method is unchanged.

**人免疫细胞 · 跨组织图谱复核**仅适用于人免疫细胞。请对照原判、谱系信号和标记覆盖。
不同探针面板请分文库导入，已合并且没有原面板信息的文件不能从零表达还原探针清单。
结构细胞信号占优时，可能暂缓采用免疫标签（Unknown），不删除细胞，也不鉴定具体组织类型。
出现“待核对粒细胞”或“髓系证据稀少”时，请对照配对蛋白、文库深度与标记清单，
不要凭提示改判。标记覆盖只代表输入中有这些特征，不代表表达、捕获效率或注释准确率。

## Reading the evidence

- `lineage-scope-v1` compares per-cell RNA programs before myeloid transfer.
  The original rule to change a mononuclear or unresolved call to Granulocytes requires at
  least two of FCGR3B, CXCR1, CXCR2 and CEACAM8 plus corroboration, limited
  competing evidence and a supported panel. FCN1 plus VCAN, strong antigen
  presentation or a competing rare call can block the change. S100A8/A9
  alone cannot trigger it. The checks are neutrophil-oriented, not a
  classifier for every granulocyte subtype.
- The [supplemental reference](LOW_RNA.md) provides a second, constrained
  route and additional non-immune checks. The historical benchmark below
  predates it. 低 RNA 补充模型和扩展拒识规则的验证单列，以下为旧版基线。
- `granulocyte_review` reports a signal without making that change.
  `sparse_myeloid` flags a final monocyte/macrophage call with no detected
  RNA in the receptor, mononuclear, CD14 and recruitment sets. Neither flag
  forces a label. Other annotation steps still run. Compare CD66b/CD15 and
  CD14/HLA-DR if independently measured; shallow protein counts are uncertain.
- `structural_evidence` withholds an immune call; `scope_hold` keeps Unknown
  from being recovered on strong structural evidence. A single ambient
  transcript is insufficient. A signal can coexist with a protected immune
  label. Check doublets and mixed samples. See [thresholds](../src/scatelier/engine/shared/lineage_scope.py)
  and [decision order](../src/scatelier/engine/shared/immune_transfer.py).
- `panel_status` describes listed features, not cell-level detection.
  Missing receptor, presentation or competing markers can disable a
  change. The tissue screen checks core epithelial, vascular, matrix and
  immune coverage, not every possible tissue. Neither check corrects probe
  efficiency, dropout, feature aliases or all effects of fixation.
- Import libraries separately. The loader records distinct input panels
  across outer joins using `scatelier_assay_panel` in obs and varm. Boolean
  `feature_is_filtered` exclusions are honored. A contradictory matrix is
  rejected, not silently masked. Other filters can further reduce coverage.
  Existing pre-merged files without a mask are assessed as one panel.
  Atlas review scores each available panel separately, including optional
  [SCimilarity](EMBEDDING_ATLAS.md), then restores cell order. Inspect
  `rare_review.assays` in the reference metadata and the per-cell CSV.
  Summary coverage is conservative. It is not an average over libraries.

## Evaluation

Mac, baseline `567235c`, opt-in immune transfer with SCimilarity, RNA counts
only, human species and a single placeholder cluster. No label voting.
This tests annotation, **not** end-to-end filtering. Compare final labels from
both versions by unique cell ID within each library. No donor labels, assay
labels, protein or outcome information entered prediction. No earlier project
development use of the following validation files was identified. Overlap
with external model training data cannot be excluded.

First pass: freeze prediction digests before scoring nine inputs (163,493
cells). This exposed 588 new granulocyte calls in olfactory tissue without
corresponding reference labels and 33 monocyte-to-granulocyte disagreements
in Seq-Well. Tighten the competing-marker and missing-probe checks. Results
below compare baseline to **post-adjustment replay**, not a second blind test.
Do not average author annotations, protein gates and sample enrichment into
an accuracy score.

| Study / assay | Cells | Reference comparison: baseline to replay |
| --- | ---: | --- |
| [Blood, COVID-19 and controls](https://doi.org/10.1038/s41591-020-0944-y), Seq-Well | 44,721 | Granulocyte agreement 18 to 173 of 831; called mono/mac 333 to 185. Monocyte agreement 10,553 of 11,687 both; none switched to granulocytes. |
| [Small cell lung cancer](https://doi.org/10.1016/j.ccell.2026.08.015), CEL-Seq2 | 3,640 | No granulocyte agreement in 196 on either version; includes thoracic lymph nodes. |
| [Pediatric lavage](https://doi.org/10.1016/j.mucimm.2026.03.012), cystic fibrosis and controls, 10x 3' v3 | 13,687 | Still 0 of 653 granulocytes; 453 called mono/mac. Structural cells with labels 235 to 84 of 1,847. |
| [Breast cancer liver metastasis](https://doi.org/10.1038/s41591-024-03215-z), 10x 3' v3 | 12,494 | Structural cells with labels 49 to 10 of 906. |
| [Adult right colon](https://doi.org/10.1016/j.jcmgh.2025.101665), 10x 3' v3 | 25,641 | Structural cells with labels 762 to 432 of 15,267. One matching plasma call lost. |
| [Cutaneous lymphoma](https://doi.org/10.1182/blood.2025032507), GEM-X Flex v1 | 18,000 | 69 of 2,593 structural cells labeled on both versions. No label changes. |
| [Olfactory tissue](https://doi.org/10.64898/2026.06.10.731272), preprint, Flex Apex and GEM-X Flex v1 | 31,500 | Structural cells with labels 1,543 to 554 of 19,846. No new granulocyte calls. One matching T call lost. |
| [Melanoma blood](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335494), 10x 5' + protein, S002/S003 | 13,810 | No agreement in 53 granulocyte candidates. Monocyte agreement 561 of 698 on both. |

Structural means a predefined subset of author labels (epithelial, stromal,
vascular and related tissue terms). Count any non-Unknown prediction among
these as retained, not necessarily wrong. Retained calls fell from 2,658 to
1,149 of 40,459. This is **abstention**, not correct tissue typing. Across
all nine inputs Unknown increased from 60,316 to 62,111; 14 mapped immune
cells newly abstained, including the two matching calls above. Changes in
293 cells outside the prespecified label groups were not graded. The
Seq-Well gain was seen in ten of thirteen donor IDs (three unchanged);
author labels are not independent protein measurements. The two Flex
studies lack HLA-DRA/DRB1/DPA1/DPB1 in the input. There is no positive
granulocyte reference in these slices to assess sensitivity.

## Protein and enrichment checks

- Protein is a **proxy**, not sorted truth. On the melanoma libraries,
  log2(1 + ADT) was centered by the cell median, then percentile ranked
  by marker within library. Require CD11b >=60th, CD3/CD19 <70th and
  CD56 <80th. Granulocyte candidates require CD66b >=95th and centered
  value >=1, CD16 >=65th, CD14 <65th, HLA-DR <70th; monocyte candidates
  require CD14 >=85th, CD33 >=70th, CD66b <80th, HLA-DR >=60th.
- [Sepsis whole blood](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252331),
  10x 5', P0657/P0658 (intermediate check) and P0660/P0661 (two further
  donors held out through final rule selection). Sum the three RNA count
  blocks by gene, retain >=200 genes and >=400 counts, join to nonempty
  ADT by exact barcode within library. Freeze code, gates and predictions
  before scoring each pair. Of 12,706 and 15,080 RNA profiles, 6,776 and
  9,773 respectively paired. Same transform; require CD11b >=50th, CD3
  <80th. Granulocyte: CD66b >=75th, CD15 >=70th, both centered >0, CD14
  <60th, HLA-DR <70th. Monocyte: CD14 >=75th and centered >0, CD66b
  <60th, CD15 <70th, HLA-DR >=50th. **No improvement**: 0/60 and 0/77
  granulocyte agreement, 52 and 29 called mono/mac; 53/59 and 118/131
  monocyte agreement, unchanged. Low counts, missing pairs and RNA
  inclusion thresholds may bias these estimates. No other cells scored
  against these gates. The last two are new donors, not a new study.
- [Neutrophil-enriched blood](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188288),
  GSM5676979 and GSM5676981, 10x 3'. Locked before comparing calls.
  Raw barcodes with >=100 detected genes, no independent per-cell truth:
  8 to 20,495 granulocyte labels and 32,371 to 12,241 mono/mac labels
  among 37,464 barcodes. Only 451/5,171 with 100 to 199 genes received
  granulocyte labels versus 11,282/15,419 with >=400. This is a directional
  check, **not sensitivity**. Low-RNA profiles remain difficult.
- Separate development replay is not independent. For example, 8 of
  8,533 liver monocytes switched to granulocytes, losing 7 previously
  matching calls. A real mixed-library check (900 cells per panel, 14,059
  and 35,476 input features) matched separate runs on all 1,800 final
  labels and panel/atlas decisions after row shuffle, sample renaming
  and H5AD reload.

**结论与边界**：第一轮结果用于调整，之后的回放不能再称独立盲测。结构细胞上减少的是免疫标签，
并非正确识别了组织类型；血液样本有改善，肺部未见同样改善。最后两名留出供体的蛋白候选中，
粒细胞 0/77、单核细胞 118/131，均未改善。低计数蛋白门控和富集样本都不能替代逐细胞分选真值。
在陌生组织、低 RNA 或探针覆盖不足时，请结合独立证据复核，不要直接据此估计细胞比例。

## Input versions

CELLxGENE H5AD IDs (raw counts when available), in table order:

- `8d7fad46-2f37-4aa0-ac9d-babbc36efb6f`, `f3437caa-158d-4d2e-936b-de5dd0a2acfb`,
  `19d50d93-ffdd-4122-bfbd-25e0c6dd6531`, `ec51b9a3-ab71-4aba-86ff-1d04aae7f7cc`,
  `517c552c-48ff-4f15-9f23-55a70f3f054b` (all rows).
- `5bd6f625-142d-4367-aabc-e60dfbd37686`: 4,500 rows each from zero-based
  starts 693557, 735022, 1006601, 1037647.
- `1ff1c9c1-c51a-41ad-a980-f6502ecbe949`: 4,500 rows each from zero-based
  starts 614731, 1848694, 2814720, 3512810, 3899039, 3973409, 4018309.
  Blocks were selected by assay and position, not phenotype. These
  convenience slices are not whole cohorts or random donor samples.
