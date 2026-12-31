# Cross-input checks · 跨数据集验证

The default **multi-tissue** panel is exploratory. It proposes broad candidates;
it does not identify malignancy, guarantee species transfer or replace local
review. Choose **General markers (legacy)** to replay the old preset. No fitted
reference or study label is shipped with this panel.

默认跨组织标记集用于初筛，不是经过校准的分类器。下表比较相同聚类结果上的旧、新面板。
未判定计入不一致。跨组织、跨疾病数据上的表现不是对新患者的准确率保证。

## Core workflow

Local macOS run, Python 3.13: 11 input projects, 60,627 cells in total,
55,697 retained. Import, QC, applicable doublet assessment, filtering,
normalization, cycle scoring, batch decision, embedding, markers, cluster
annotation, bilingual Methods and archive export, project reload. Checked
exact retained IDs and calls after reload, finite embeddings, manifest entries,
checksums and ZIP integrity. This does not test every optional downstream tool.
One mouse run also exercised the desktop controls via Qt events.

| Project | Input / retained | Legacy → broad agreement (%) | Broad macro F1 (%) | Correct / input (%) |
|---|---:|---:|---:|---:|
| Human pancreas 1, development | 1,937 / 1,917 | 14.2 → 92.0 | 68.0 | 91.1 |
| Human pancreas 2 | 1,724 / 1,700 | 7.5 → 80.4 | 51.9 | 79.3 |
| Human pancreas 3 | 3,605 / 3,549 | 7.0 → 87.2 | 47.3 | 85.9 |
| Human pancreas 4 | 1,303 / 1,281 | 4.2 → 77.8 | 45.5 | 76.4 |
| Mouse pancreas 1, development | 822 / 813 | 14.3 → 84.1 | 49.7 | 83.2 |
| Mouse pancreas 2 | 1,064 / 1,021 | 11.1 → 92.9 | 52.6 | 89.1 |
| Lupus blood, labeled singlets only | 24,673 / 23,916 | 62.8 → 87.4 | 80.0 | 84.7 |
| Breast cancer, two samples | 8,531 / 7,781 | 63.7 → 81.0 | 96.0 | 73.9 |
| Airway immune subset, development | 4,044 / 3,686 | 75.0 → 86.7 | 62.9 | 79.0 |
| Mouse brain, development | 3,005 / 2,998 | not scored | | |
| Next GEM PBMC | 5,527 / 4,238 | not scored | | |

The blood row uses an evaluation subset of **29,065 / 26,713** actual cells.
References are author or atlas RNA labels, not independent experimental truth.
No reference labels were included in the analysis matrix. The control used the
same retained cells and clusters, changing only the marker preset and its scoring.
The legacy panel lacks endocrine labels, so its pancreas results primarily
measure missing coverage. Pancreas holdouts are from the same study. Validation
was internal, not a prospective external benchmark.

## Inputs and exceptions

- [Baron, GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133):
  six inDrop count tables, separate projects, library prefix before the first
  period, default per-library processing. Human 1 and mouse 1 were development
  samples. Three other human samples pooled: 5,458/6,530 retained calls agreed.
  Missing MT symbols were reported, not treated as zero MT.
- [Kang, GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583):
  batch 2, two 10x libraries. Pair each barcode with its library; 313 bare
  barcodes repeat. No batch correction because condition coincides with library.
  Exclude non-singlets and six unlabeled singlets from evaluation only. All
  eight donor-level agreements improved, but ranged from 64.6% to 94.0%.
  As a separate downstream check after annotation, join singlet donor and
  condition metadata by ID. Composition used 16 donor-condition groups.
  Paired PyDESeq2 (stim versus ctrl, predicted monocytes, 6,487 cells,
  eight donors) gave 10,293 features. Passing symbols alongside stable IDs
  left the statistics unchanged and restored preranked enrichment: four
  rows with duplicate symbols excluded, three of six illustrative sets
  eligible at the default size limits. This tests data flow; library and
  condition remain confounded, so it cannot isolate a treatment effect.
- [Wu, GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078):
  first two sorted sample prefixes, CID3586 and CID3838, not the full 100,064.
  Verified all count totals against metadata. No batch correction across
  specimens. No malignant class in these reference labels.
- [HLCA core](https://doi.org/10.1038/s41591-023-02327-2): Barbry_Leroy_2020
  immune cells, 33 sample groups from 10 donors. Ran doublet assessment
  (3,222 tested), disabled doublet exclusion because small groups were untested;
  no pooled batch correction. This selected subset is not a whole-tissue test.
- [Zeisel, GSE60361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361):
  plate STRT/C1, no droplet doublet scoring or exclusion. Retained separate
  features for duplicate symbols. [Next GEM](BENCHMARK.md) used RNA only.
  Both were technical checks, not label benchmarks.
- Additional checks outside the table: a normalized-only [pediatric IBD
  subset](https://doi.org/10.1038/s41586-021-03852-1) (18,433 cells) was
  blocked from count QC. HLCA raw counts (584,944 cells, overlapping the
  airway subset) were read on demand. 572,090 passed the reference QC;
  6,000 reference cells, 1,500 variable genes, 30 components, seed 0,
  17 reference clusters. All projected coordinates survived reload. This
  is not all-cell Leiden or a full annotation run.

## Reading the scores

The project-curated candidates use common symbols, with background from
[pancreas](https://azimuth.hubmapconsortium.org/references/human_pancreas/),
[lung](https://azimuth.hubmapconsortium.org/references/human_lung_v2/) and
[mouse cortex](https://azimuth.hubmapconsortium.org/references/mouse_motorcortex/)
references. These are not transferred Azimuth predictions or a complete
orthology map. Gene IDs take precedence, with unique case-insensitive aliases.
The default cluster score is mean marker z across matched genes multiplied
by the square root of mean detection and the fraction of all requested markers
detected in at least 5% of the cluster. Require two such markers with z ≥ 0.25,
positive score and at least a 10% relative lead if there is another candidate.
The cutoffs are heuristics, not significance tests. See the exported marker
resource, cluster scores, coverage and candidate table. Other methods have
different rules.

Use the same broad label vocabulary for both panels. Combine CD4/CD8 as T,
monocyte subtypes as monocytes, DC subsets as DC, macrophage subsets as
macrophages, megakaryocyte/platelet as one class. In pancreas map gamma to
PP and stellate, fibroblast and mural labels to stromal; generic epithelium
is not a ductal match. For Wu use the major labels: compare myeloid jointly,
CAFs to fibroblasts, PVL to mural cells, plasmablasts to plasma cells and
normal epithelium to generic epithelial cells. Unmatched predictions count
as errors. Macro F1 averages classes present in the retained reference, not
prediction-only classes. Read it alongside overall agreement and retention:
1,403 author T cells were called NK in Wu and 1,940 in Kang. Airway DC to
monocyte errors (222) and pancreatic ductal calls also need review. Rare
types can be lost even when overall agreement is high.

## Repeat the comparison

Run from the source root with the project installed. Use three CSV files,
each with exact cell IDs in the first column. Keep
reference labels out of the analysis. Supply a harmonized `label` and optional
`group` column in the reference, `retained` (True/False) for every input cell
in the filter decisions, and harmonized `cell_type` for retained cells.
Explicit reference `Excluded` or `Unknown` labels are not scored. Prediction
`Unknown` lowers coverage and agreement. Do not use these reserved labels for
unmapped predictions. Keep all files and donor-level reports local.

```sh
python scripts/check_annotation_agreement.py --reference reference.csv \
  --decisions cell_filter_decisions.csv --calls calls.csv --output evaluation
```

The output directory must be new. Inspect `agreement.csv` and `classes.csv`
for retention, precision, recall, F1, coverage, agreement among retained cells
and correct calls divided by all eligible input cells.
The summary also keeps groups without scorable labels. `total_cells` includes
unscored cells, `input_cells` counts eligible references, and `reference_coverage`
is their ratio. An undefined rate stays blank, including after complete loss.
See [same-cell comparisons and limitations](LABEL_AND_CLAIM_REVIEW.md).
