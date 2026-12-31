# Local review and validation · 本地审查与真实数据验证

Use **/review** or ask “实验设计和结果可靠吗？” in the assistant. It reads
current metadata and recorded results locally; it does not call a model,
change settings or run analyses. Donor counts are candidates, not a fitted
design: confirm the biological unit, repeated measures, covariates and cells
remaining in each contrast. If each batch contains only one condition, compare
an uncorrected analysis. The review adds aggregate evidence only. Project
exports still contain cell metadata and must be checked before sharing.

助手会区分文库、供体、配对和实验条件，提示失败重跑、质控遗漏和相互冲突的标记。
这是本地检查，不代替对实验设计和模型的确认。比较组别前还要核对过滤后的供体和协变量。
默认跨组织标记集用于探索；未分配不等于不存在，冲突时保留原判也不表示已证实。

## QC and doublets

Current defaults and paired results: [scaled MAD and secondary review](CROSS_CHECKS.md).
The comparison below used the earlier raw-MAD adaptive policy (`adaptive_raw`).

- Adaptive previews retain cells flagged only by the high RNA tail for
  separate doublet review. Positive RNA maxima remain hard limits unless
  the upper controls are off. Zero means automatic; manual and strict
  adaptive use 50,000 counts and 8,100 genes when maxima are automatic.
  Use strict adaptive to replay legacy upper-tail exclusion. A saved positive
  maximum is still explicit. Check both review and exclusion bounds in
  `qc_thresholds.csv`. Low counts, low complexity and MT% checks still apply.
- Exactly one input column named `reference_cell_type`, `protein_class` or
  `reference_label` enables `qc_reference_retention.csv`. Supply independently
  determined labels before QC. Missing, unknown and excluded labels do not
  enter the table. No labels influence filtering. The banner reports the
  largest within-sample range of pass rates among types with at least 20 cells
  each, not a significance test or an estimate of biological bias.
- Review per-library doublet scores if fewer than 1% of simulated scores
  exceed the cutoff or over 30% of observed cells are called. These are
  diagnostic prompts, not calibrated thresholds. They never force a quota.
  Negative calls do not establish singlets. Consult the distribution and
  `doublet_sample_summary.csv`, especially when a library was not tested.

在[双文库 CITE-seq 对照](BENCHMARK.md#4-joint-analysis--多文库联合分析)中，
8 位供体共 8,268 个细胞。严格模式和未缩放自适应分别通过质控 8,047、8,089 个；
重跑 Scrublet 后分别保留 8,030、8,073 个。逐细胞核对：新增 43，原来通过的未丢失。
参考类型最大通过率差距却从 4.35 增至 4.57 个百分点。不能据此宣称消除了偏倚。

| Protein proxy | Input | Strict, after filtering | Adaptive, after filtering |
|---|---:|---:|---:|
| B | 604 | 586 | 589 |
| DC | 183 | 175 | 175 |
| Monocyte | 2,332 | 2,275 | 2,287 |
| NK | 651 | 636 | 637 |
| T | 3,358 | 3,313 | 3,318 |
| No proxy | 1,140 | 1,045 | 1,067 |

The eight excluded DCs triggered low counts plus low genes (4), MT% (3) or
both counts and MT% (1). Without independent pre-QC labels, the retained
population alone cannot measure type-specific losses.

## Per-cell annotation

See [lineage-v2 and optional MT review](LINEAGE_CONTEXT.md) for the newer
paired checks, including adverse downstream changes. 下表为历史结果，
新版规则、蛋白和受体对照，以及线粒体复核风险见上述链接。

Default multi-tissue **cluster scoring only**. No automatic revision of
manual, custom or reference-model calls. Initial calls are preserved in
`cluster_annotation_labels.csv`; `lineage_review.csv` contains before/after
calls, decision and hit counts, sorted for review. Join by cell ID, not row
position. `lineage_rules.json` includes panels and matched features. A strict
majority summarizes a cluster; use the individual calls for composition.
A retained initial call can lack cell-level support. These are exploratory
co-detection rules, not probabilities or an orthology model. The
[HLCA reference explorer](https://azimuth.hubmapconsortium.org/references/human_lung_v2/)
informed cross-lineage checks. Atlas agreement is not independent biological
ground truth.

Local macOS, Python 3.13; 10 projects, 110,437 input, 105,880 retained.
Import, adaptive QC per sample, applicable doublet assessment, filtering,
normalization, cycle scoring, skip batch correction, Leiden/UMAP, markers,
annotation, bilingual Methods, archive checks and reopen. Keep reference
labels outside analysis; join on exact cell IDs after annotation. Compare
initial and reviewed labels **on identical retained cells and clusters**,
not two end-to-end versions. Count unassigned as wrong. Eligible excludes
absent reference labels. Last column counts correct calls changed to wrong
ones. Development rows are not held-out performance.

| Cohort | Eligible input | Scored retained | Initial matches | Reviewed matches | Correct lost |
|---|---:|---:|---:|---:|---:|
| Jain/Misharin, held out | 2,620 | 2,452 | 2,048 | 2,060 | 3 |
| Lafyatis/Rojas | 18,440 | 17,484 | 11,855 | 13,631 | 97 |
| Misharin/Budinger | 16,853 | 16,277 | 9,887 | 13,302 | 40 |
| Krasnow, immune subset scored | 4,704 | 4,527 | 4,249 | 4,305 | 13 |
| Kang, labeled singlets | 24,673 | 24,285 | 20,815 | 21,346 | 24 |
| Wu, first two specimens | 8,531 | 8,279 | 6,795 | 7,542 | 0 |
| Wu, next two specimens | 3,655 | 3,447 | 2,869 | 3,161 | 0 |
| Tabula Muris spleen | 1,697 | 1,678 | 1,570 | 1,570 | 0 |
| Tabula Muris pancreas | 1,564 | 1,522 | 1,486 | 1,486 | 0 |
| 10x sorted T/NK, gate proxy | 18,594 | 17,946 | 17,893 | 17,893 | 0 |

**Held out after rule selection:** [HLCA core](https://doi.org/10.1038/s41591-023-02327-2),
Jain_Misharin_2021, immune cells only, seven donors, nine samples. Agreement
83.52% to 84.01%; 15 fixes and three regressions. Net gains came from just
one donor. Including exclusions, 2,060/2,620 (78.63%) matched. Of 883 DC2,
828 survived and 549 matched **broad DC**, not a DC2 subtype prediction.
Of 1,058 retained DCs, 188 matched macrophage and 65 monocyte predictions.
One 19-cell library lacked doublet calls. No threshold or panel retuning on
this study. This is a separate study from the same atlas, not a new platform.

最后留出的肺免疫数据中，DC2 识别为 DC 大类的比例仅 549/828，不能当作亚型准确率。
其余组织、疾病、平台是开发或回归对照。不要将汇总一致率外推至新患者。

## Controls and limitations

- Other HLCA studies: Lafyatis_Rojas_2019 and Misharin_Budinger_2018 immune
  subsets; Krasnow_2020 mixed lung, 3,000 cells per donor sampled without
  replacement (pandas groupby donor, seed 2718), 8,706/9,000 retained. No
  exclusion by doublet score for atlas subsets. In Krasnow, none of the
  36 B or 32 plasma cells matched; no nonimmune cell was revised. In
  Misharin/Budinger, broad DC matches fell from 395 to 360 of 411.
- [Kang, GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583):
  two 10x libraries, lupus blood. 2,461 of 3,169 author-labeled doublets
  remained versus 1,757 previously. One library flagged just 1/14,345
  tested cells. Review before inference. After restricting to author
  singlets, checked 16 donor-condition totals and 171,024 monocyte
  pseudobulk counts (16 by 10,689) against original counts, no differences.
  Condition and library coincide; pairing cannot remove that limitation.
- [Wu, GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078):
  CID3586/CID3838 and CID3921/CID3941 breast tumors. Compare broad
  myeloid, epithelial, stromal and immune labels, not malignancy or DC subtypes.
- [Tabula Muris FACS](https://doi.org/10.6084/m9.figshare.5829687):
  mouse Smart-seq2, no droplet scoring, MT unavailable. QC pass counts
  versus baseline `7b89546`: spleen 0 to 1,678/1,718, pancreas 65 to
  1,773/1,961. Collapse pancreatic immune types to leukocyte. The old
  ceiling was unsuitable for these deep count libraries.
- [10x sorted populations](https://stephenslab.github.io/single-cell-topics/prepare_purified_pbmc.html):
  cytotoxic T and CD56 NK, hg19, separately captured. Sorting gates are
  proxies confounded with library, not per-cell ground truth.
