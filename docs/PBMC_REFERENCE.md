# Human PBMC annotation

The separate, experimental [rare immune review](RARE_IMMUNE.md) can change
broad labels. The PBMC mode described here never applies those rules.

In Cell Types select **Human PBMC · CellTypist** (细胞注释 → 人外周血（PBMC）· CellTypist).
This is opt-in. Tissue or species is not inferred from the presence of MS4A1.
The default general marker screen is exploratory. The immune marker preset is a
separate local heuristic, not the classifier. Do not use the human PBMC preset
as a general tissue, tumor, disease or cross-species reference.

## What runs

- scAtelier calls the installed [CellTypist implementation](https://celltypist.readthedocs.io/en/latest/_modules/celltypist/classifier.html)
  ([Domínguez Conde et al., Science, 2022](https://doi.org/10.1126/science.abl5197)).
  It does not reimplement training. The [reference models](https://celltypist.org/models)
  Immune_All_High.pkl and Immune_All_Low.pkl supply broad and fine labels,
  respectively. These related predictions are not independent validation or
  a guaranteed parent-child ontology. A fine label may disagree with a broad label.
- Desktop runs prompt before downloading missing models. Only use trusted official
  model files; the upstream loader deserializes Python objects. The weights are
  cached locally by CellTypist, not shipped in scAtelier. Classification is local.
- The preferred input is a counts layer normalized on a copy to 10,000 per cell,
  followed by natural log1p. Otherwise use lognorm or X. Integer-like X without
  lognorm is treated as counts. Non-count inputs must match log1p CP10K within
  1% in reconstructed library size. Negative or nonfinite input is rejected.
  Unique symbol aliases are used where available for Ensembl IDs. Predictions
  are aligned by unique cell IDs, not returned row order.
- Both desktop reference modes run without majority voting. Predictions use
  batches of up to 2,048 cells. The threshold (default 0.5, range 0 to 1) is
  applied to the predicted label's model score, **not** an accuracy estimate.
  Low-support calls become Unknown. An unknown broad call also suppresses the
  displayed subtype. Unassigned subtype totals include these cells. The raw
  predictions and scores are retained. Missing model results are errors, not
  permission to switch to a different method.
- The cluster summary requires a strict majority of **all** cells, including
  abstentions in the denominator. Cluster agreement is the largest known label's
  share. Two known labels with at least 3 cells and 5% each trigger a mixed flag.
  This is a scAtelier review heuristic, not a statistical test or CellTypist rule.
  The runner-up and top-minus-second model score support review. The idea of
  inspecting competing labels is informed by [SingleR diagnostics](https://www.bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html);
  these are not SingleR deltas and no SingleR code runs.

## Review the evidence

The table's fraction is the share of all cells in that group; expressing cells
are the subset with a finite positive value in the displayed gene vector.
A single positive transcript is not a cell identity. Compare multiple genes and
marker ranks, inspect other lineages, and review low-score cells and mixed clusters.
For example, compare MS4A1 with CD79A/B and CD19, and review a plasma-cell
program rather than immunoglobulin abundance alone. See the [Allen Institute
B-cell reference](https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/cell-type-descriptions/b-cells-and-plasma-cells/)
and the [Seurat PBMC tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html).
Reviewed cluster names remain separate from these per-cell model calls.

In the step output, celltypist_evidence.csv is the cell-level record.
With both PBMC models, **Unusual pairs** (待复核组合) lists cells whose broad
call differs from the strict majority for their subtype in this run. Only
known broad/subtype pairs count. The majority must have at least three cells;
ties and subtypes without such a majority produce no flag. The optional
atypical_pairs.csv includes the comparison label and both original scores.
This view is independent of the individual-cell score filter. It is a review
heuristic, not an ontology, an error estimate or a relabeling step. Atypical
calls may be real; common pairs and high scores may still be wrong.
cluster_composition.csv includes the label distribution and mixed flag.
cluster_to_celltype.csv is a summary only. reference_model.json includes the
package version, input, threshold, model identifiers and local SHA-256 digests.
The digest records the files used; it does not certify a downloaded model's origin.

## Local regression checks

With both models already installed, run
`python scripts/validate_project_userflow.py --input FILTERED.h5 --output NEW_DIR --pbmc-reference`
from an installed checkout. This is a small-data Qt event test: it runs the
workflow, reopens it, checks table counts, compares the two predictions and
scores with full-matrix CellTypist calls, then withholds the queried gene while
holding other normalized expression values fixed. It does not measure accuracy.

- PBMC1k: 1,073 retained cells; 175 of 191 MS4A1-positive cells called B.
  The mixed cluster had 49 B and 4 plasma calls. Withholding MS4A1 changed no
  broad labels. This is sensitivity to one feature, not independent validation.
- PBMC3k: 2,528 retained cells joined by exact barcode to the 2,638-cell
  [Scanpy processed example](https://github.com/scverse/scanpy/blob/main/src/scanpy/datasets/_datasets.py).
  Among 321 shared cells with a reference B label, 318 were B, 2 plasma and
  1 Unknown. Withholding MS4A1 left 2,525 broad calls unchanged. The Scanpy
  labels are cluster-derived comparators, not experimentally verified truth.
  The 110 reference-only cells are excluded. Neither example establishes
  performance on other donors, platforms or tissues.

## Reading subtype pairs · 亚型对照

`subtype_pairs.csv` counts observed pairs among cells with both labels known.
Percentages are within each subtype. A usual broad type has more than 50% of
these cells and at least three cells. This is a review aid, not a hierarchy.
At 5% or more broad calls containing lineage, precursor, progenitor or the
exact label ILC (denominator: all analyzed cells), the interface suggests
checking tissue-specific markers. This is a display heuristic, not a test
of tissue identity. B-cell lineage is never silently merged into B cells.

亚型对照仅统计两级标签都已知的细胞。同一亚型中，占比超过一半且不少于 3 个细胞
的大类记为常见组合。谱系、前体或 ILC 标签达到全部分析细胞的 5% 时，界面提示
结合组织标记复核。该提示不是组织鉴定，也不改写任何标签。
