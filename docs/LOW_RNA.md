# Low-RNA granulocyte reference / 低 RNA 粒细胞参考

In **Cell types > Human immune · Atlas review**, inspect the original call,
lineage signal, granulocyte support and markers together. This experimental
supplement runs locally. No new download, sample name, tissue setting or
cluster threshold. It changes neither default clustering nor QC. A refusal
is an Unknown label, not a cell deletion or a diagnosis of tissue identity.

在**细胞注释 > 人免疫细胞 · 跨组织图谱复核**中，对照原标签、谱系信号、粒细胞支持度和标记。
这是人免疫细胞子集的实验性功能，不建议直接用于全组织定型。拒识只暂缓标注，不删除细胞。
它主要参考中性粒细胞，不区分所有粒细胞亚型。支持度不是置信概率，也不是准确率。
分选结果、富集比例、作者注释分开看，不能相互替代。

## Decision and scope / 决策边界

- The [original checks](LINEAGE_SCOPE.md) run first. The
  [supplement](../src/scatelier/engine/shared/granulocyte_reference.py)
  scores 88 binary detections with a frozen logistic model trained with
  count thinning. This is **not** a low-gene-count filter. All RNA models
  share the input. They do not independently confirm one another.
- `granulocyte_support` is blank for inadequate coverage. At most three
  missing features are allowed; critical countermarkers, FCGR3B and at
  least three receptors must be assayed. For each missing binary term take
  the smaller of zero and its coefficient, giving a lower bound on model
  support, not on correctness. Scores alone never relabel cells.
- The supplementary route requires support >=0.90, multiple detections,
  limited competing programs and a compatible starting label. Limited
  receptor coverage also requires leukocyte support and excludes competing
  tissue RNA. A second check only revisits disputed calls on a supported
  panel: support >=0.99, strong receptor, activation and granule signals,
  dominance over mononuclear signal and bounded adaptive and DC evidence.
  See [order and exclusions](../src/scatelier/engine/shared/immune_transfer.py).
  `granulocyte_reference` identifies an applied supplemental change.
  With competing evidence and fewer than two receptor/effector detections,
  an existing named phagocyte call is flagged for review instead of being
  changed by this reference. Other annotation stages still apply.
- Coherent neuronal, glial, contractile or erythroid RNA can withhold a
  conflicting immune label, or preserve Unknown against later recovery.
  A matching erythroid call is not withheld on erythroid evidence. Weak RNA
  alone never triggers these new refusals. Ambient RNA, doublets, incomplete
  panels and unrepresented states remain risks.
- 模型以检出与否评分，少量缺测取最保守贡献，关键标记不足则不评分。分数高也可能保留原判。
  兼有多种信号时核对原标签、分选记录、配对蛋白和文库深度。神经、胶质、收缩或红系信号
  不等于组织真值。结果摘要和 Methods 中补充改判、扩展拒识是总数的子集，不要重复相加。

## Development / 训练数据

Project fit, not external model weights. Inputs were de-identified RNA,
not the later sort or tissue tests. From CELLxGENE use raw counts with
feature names in source order (first duplicate), original row order and
donor IDs for weighting only. Use `dataset_version_id` below. Select
author neutrophils as positive, mononuclear phagocytes or mapped monocytes
and macrophages as a negative stratum, and B, T, NK, plasma, mast, DC and
structural cells as a second negative stratum. Omit ambiguous labels,
including generic granulocytes. Study order and counts (positive / phagocyte
/ other):

1. [Metastatic colorectal study](https://doi.org/10.1186/s12943-025-02430-7),
   `a3bcb68b-a36d-460f-bdde-da4fc0771c8c`: 16,769 / 11,122 / 43,162.
2. [Seq-Well blood](https://doi.org/10.1038/s41591-020-0944-y),
   `8d7fad46-2f37-4aa0-ac9d-babbc36efb6f`: 301 / 11,687 / 28,176.
3. [Liver](https://doi.org/10.1038/s41467-026-71537-2),
   `8e0fcb64-735c-4fcb-a74b-12a3518683d1`: 0 / 10,062 / 22,372.
4. [GSM5676979](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5676979):
   19,592 raw barcodes with >=100 genes, one positive stratum.
   Enrichment is a noisy training proxy, not cell-level truth.

For refitting, provide a CSV with the 88 count columns in the model,
`positive` (0/1), `donor` and `stratum` (distinct study/class groups above).
Use each original row once. The [fit script](../scripts/fit_granulocyte_reference.py)
weights classes equally, then strata equally within class and donors
equally within stratum. Add 35% and 10% binomial thinnings (seed 31).
Python 3.13, NumPy 2.4.6, scikit-learn 1.9.0. Input order and numerical
libraries can affect refits. The shipped coefficients are checksum pinned.

```sh
python scripts/fit_granulocyte_reference.py counts.csv.gz local-refit.json
python scripts/check_granulocyte_sorts.py baseline.csv candidate.csv sorts.csv
```

The second command takes two S10 evidence CSVs and a separate
`cell_id,group,sort` file covering **all** IDs. Use the GSE149938 sample
lists (B/NK/T/Mo/Neu/Ery) and sort prefix before the first underscore.
Set both fields to `unlabeled` for unmatched IDs. Use the same pseudonyms
in all three files. No positional joins. Keep files private.

## Validation / 逐细胞验证

Compare final S10 labels to `6609b7d`, RNA only, human immune transfer
with the same pinned CellTypist models and optional SCimilarity enabled.
Use one placeholder cluster. No tuning from donor, disease, sorting label
or cluster. Compare all nonempty input rows by ID, never only assigned
cells. This tests annotation, not end-to-end filtering. Input, code,
baseline and prediction hashes checked before scoring. Independent means
no prior development use found locally, not proof of absence from external
pretraining. Cell counts are not biological replicates.

### Protein sorts / 蛋白分选

[GSE149938](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149938)
Smart-seq2 UMI table: sum duplicate gene columns, pseudonymize cell IDs
before prediction. Exact barcode intersection with GSM4793029 through
GSM4793034: 5,714 of 7,643 cells. This uses sorting records, not a
per-cell antibody intensity measurement. Mature neutrophils are the
primary positive stratum, not the precursor sorts.

- **Initial blind test**: matureN 51/103 both. The model scored highly
  but competing detections blocked changes. The dominance check was
  introduced after this result.
- **Development replay**, not a new blind gain: matureN 51 to 79/103,
  called monocyte 51 to 23, one abstention both. Non-neutrophil sorts:
  23/5,229 conflicting calls both (22 NK and one erythroid). Within that
  subset, 461/471 mature monocytes matched both, none switched to
  granulocytes. Precursors separately: proN 74 to 75/152, myeN 61 to
  76/126, metaN 52 to 87/104. Exclude these 382 precursors and 1,929
  unmatched cells from the mature contrast. Do not generalize precision
  from this selected class mixture.
- 首次盲测成熟中性粒细胞 51/103，未改善。调整冲突复核后回放为 79/103；
  其他分选组仍有 23 个冲突，未新增。缺乏新的独立分选队列来确认此提升。
  此处不能声称已解决不同组织的粒细胞识别。

### Sample proxies / 样本级参照

These are **replays**, not per-cell sensitivity. Sorted or enriched
libraries do not guarantee purity.

- [Glioblastoma](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271618),
  10x, CD45+ CD66b+ CD16-high sorts, GSM8380727/8: granulocyte calls
  in blood 3,314 to 6,845/10,000; tumor 254 to 2,909/15,000. Below 200
  detected genes: 40 to 599/2,067 and 12 to 213/1,165. Most tumor cells
  were still not called granulocytes.
- [CD66b enrichment](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293018),
  BD Rhapsody WTA, RSEC, GSM8873811/2. Healthy donors: 758 to 1,391/1,654
  and 1,183 to 1,629/1,756. Lung cancer: 1,199 to 1,653/2,815 and
  590 to 744/1,942.
- [CD14+ controls](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103544),
  GSM2773408/9, 10x v2. Match Ensembl IDs using the GSM8380727 feature
  table, retain unmapped IDs. 829/856 monocyte calls both, no granulocyte
  calls. 富集样本中标签占比变化不能解释成逐细胞准确率。

### Tissue replay / 组织回放

Author labels are secondary references. Baseline to final counts:

- [Palate](https://doi.org/10.1016/j.cpblue.2026.100007): neutrophils
  132 to 139/209. [Left atrium](https://doi.org/10.1126/science.abq3061):
  0 to 24/419. [COVID airway](https://doi.org/10.1016/j.immuni.2021.03.005):
  0/4 both. [Fetal marrow, Down syndrome](https://doi.org/10.1038/s41586-021-03929-x):
  1/273 both. The last cohort also gained a granulocyte label for an
  eosinophil. Monocyte-like profiles remain difficult.
- [Multiple sclerosis study](https://doi.org/10.1038/s41586-019-0903-2):
  Unknown among 15,986 mapped structural profiles 12,191 to 15,033;
  no final changes among 428 microglia. [Retinal neurons](https://doi.org/10.1038/s41598-020-66092-9):
  25 to 1 non-Unknown calls in 11,404. [Microglial study](https://doi.org/10.1038/s41467-020-19737-2):
  one neural cell withheld, no changes in 16,099 microglia. The latter
  two were held out until the first round of fixes; these refusal results
  were unchanged by the subsequent dominance check.
- Brain, heart and marrow helped tune the gates. These reductions in forced
  labels are not correct tissue assignments. 脑、心脏和骨髓参与规则修订；
  拒识改善不等于识别出具体组织。胎儿骨髓和气道的低召回仍未解决。

### Final held-out studies / 最后独立盲测

Six additional RNA datasets, 112,135 profiles. The table reports the frozen
predictions **before** a subsequent conflict safeguard. Target = author
neutrophil or mature neutrophil, excluding
immature cells and precursors. Count Granulocytes or Neutrophils as a match.
Conflicts below are additional calls among author monocytes or macrophages.
These are not independent protein measurements.

| Tissue and platform | Profiles | Matched, before to after / author positives | Added conflicts |
| --- | ---: | ---: | ---: |
| [Skeletal muscle](https://doi.org/10.1038/s43587-024-00613-3), 10x 3' v2 | 20,321 | 295 to 701 / 906 | 7 |
| [Adipose](https://doi.org/10.1038/s41586-022-04518-2), 10x 3' v3 | 34,268 | 4 to 20 / 146 | 3 |
| [Thymus](https://doi.org/10.1038/s41586-024-07944-6), 10x 3' v2 | 843 | 24 to 28 / 76 | 5 |
| [Milk](https://doi.org/10.1073/pnas.2121720119), Seq-Well | 48,478 | 0 to 0 / 835 | 0 |
| [Glioblastoma](https://doi.org/10.1016/j.celrep.2017.10.030), Smart-seq2 | 3,589 | No target | 0 |
| [Wilms tumor](https://doi.org/10.1038/s41467-021-23949-5), 10x 3' v3 | 4,636 | No target | 0 |

Gains span 4/5 muscle, 10/12 adipose and 2/8 thymus donor IDs with targets.
The pooled result (323 to 749 of 1,963) is driven by muscle. Thymus lost
five matching monocyte calls and gained four granulocyte calls on myelocytes.
The milk matrix lacked multiple critical features, including HLA genes.
The supplemental model did not score it. No target in this last set had
<200 detected genes, so this does **not** independently establish performance
at extreme sparsity. The GBM study was unchanged and the three new refusals
in Wilms tumor had unknown source labels; neither validates better tumor
recognition. The thymus, muscle and adipose downloads were secondary
atlas subsets. Do not pool their rows with other releases of those studies.

六组独立数据中，作者标为中性粒细胞的 1,963 个细胞匹配数从 323 增至 749，
主要来自骨骼肌。新增 15 个单核/巨噬细胞冲突，胸腺的代价高于找回数。
乳汁面板缺失关键反证，未评分；两项肿瘤研究没有目标阳性，无法证明召回提升。
极低 RNA 的改善目前只来自富集样本回放。仍需独立的患病组织逐细胞分选和跨平台验证。

### Follow-up replay / 追加保护后的回放

The previous [protein proxy checks](LINEAGE_SCOPE.md#protein-and-enrichment-checks)
found one new disagreement with a sepsis monocyte gate. We therefore added
the single-marker safeguard above. Replaying the six datasets retained all
426 additional mature matches and reduced the 15 additional monocyte or
macrophage conflicts to 14 (one muscle monocyte restored). These are not
fresh blind results. The mature sort contrast was unchanged by this safeguard.
The tradeoff included 213 fewer granulocyte calls in the GBM tumor sort.
On the six previously used paired RNA/protein libraries, the final change
restored that monocyte call. No final label changed among the protein-gated
subsets vs baseline. Granulocyte matches remained **0/137** in sepsis and
**0/53** in melanoma. These uncertain protein gates are not sorted truth.
Two exploratory thinnings of the plate matrix to 1% of counts (seeds 19
and 71, before the safeguard) also showed no gain: 12/103 and 11/103
mature matches respectively, at median 91 and 93 detected genes.

原有配对蛋白数据回放发现一例新增冲突。增加单标记保护后，六组盲测数据回放仍保留
426 个新增匹配，新增单核或巨噬冲突从 15 减至 14。肿瘤分选样本相应减少 213 个改判。
已恢复脓毒症单核细胞原判，但蛋白门控粒细胞候选仍为脓毒症 0/137、黑色素瘤 0/53，
不能认为极低 RNA 识别已解决。这些数据已经用于回放，不再是新盲测。

### CELLxGENE version IDs

Use the corresponding public H5AD, raw counts and feature names.
Keep cell IDs as strings, including numeric-looking IDs. Never infer a
tissue label from a refusal.

| Study | Dataset version |
| --- | --- |
| Palate | `23e6da1c-c3ef-483b-b962-98b4702cbedf` |
| Left atrium | `8f01b8fa-d7ba-4417-9429-7a3a05e805f8` |
| Airway | `d459ceb2-d44f-4693-9a42-68426b685e5d` |
| Fetal marrow | `2d598393-8d5d-4dbc-8973-24a5e57d5d5a` |
| MS | `8bbea7c5-c742-4c27-a597-0f1e1383bb48` |
| Retina | `9bfd4a8d-b880-4b6d-a82a-7f8858e4fb65` |
| Microglia | `dddc40f4-4969-4eb6-b5e9-b30f03ddd672` |
| Muscle | `1f3bc340-1105-4b22-ac9a-705084ae4719` |
| Adipose | `d34cb071-d048-4e5a-b8e9-4417d89474ab` |
| Thymus | `a28cc1b6-eb42-4635-9a1e-0945149d3d13` |
| Milk | `7965ced3-d4cd-4c0c-9f76-3a724f9cd2fb` |
| GBM | `2e357b12-781b-4c90-9321-30206529cc4a` |
| Wilms | `1e6690fa-f74a-4e75-951c-745b6564b666` |
