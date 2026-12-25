# scAtelier feature guide

[Install and try the demo](../README.md) · [中文入门](README.zh-CN.md)

## What Works

- A white analysis canvas with glass-inspired navigation, toolbars and a
  collapsible parameter inspector. The assistant shares that space. Search
  a gene from any page once a whole-data UMAP or t-SNE is available. Switch
  between the live map, per-group counts and saved figures without rerunning
  clustering. See [workspace design](WORKSPACE_DESIGN.md)
  and [open-source acknowledgements](../THIRD_PARTY_NOTICES.md).

- Project folders persist data checkpoints, parameters, step status, figures,
  tables, and logs across restarts.
- Each saved analysis attempt writes to its own run folder. Failed reruns restore
  the saved dataset and keep previous successful outputs; interrupted attempts are
  detected on reopen. The existing result area distinguishes the failed attempt
  from a retained valid result. See [run recovery](RUN_ISOLATION.md).
- One branch selector on Home separates alternative parameters/results. Branches
  share immutable checkpoints and copy mutable outputs. Stale saves cannot
  overwrite changes made by another window.
- Loading supports 10X folders, 10X HDF5, `.h5ad`, sample-table CSVs with
  explicit donors, and exact-ID cell metadata overlays.
- H5AD files over 512 MB default to read-only, on-demand exploration. The local
  WebGL viewer draws all cells and reads searched genes in the background.
  It updates expressions in place without reloading the page or resetting pan/zoom;
  a bounded project-local cache survives restarts.
- Large 10x HDF5 counts also open on demand. Clustering offers explicit scalable
  reference analysis: all-cell count QC/normalization, sampled HVG/SVD/Leiden/UMAP,
  then all-cell neighbor projection. This is not a full million-cell neighbor
  graph or a replacement for doublet/ambient/batch correction.
- QC previews keep all cells and genes, provide per-sample adaptive MAD or manual
  recommendations, and export thresholds and exclusion reasons. Filtering applies
  those reviewed recommendations once and records every retention decision.
- Scrublet reports tested/untested cells per capture library; missing or failed
  models never count as successful singlet detection.
- Optional SoupX correction is inside QC, uses matched unfiltered droplets per
  capture, preserves original counts, and refreshes QC before filtering.
- The standard workflow covers QC, Scrublet doublets, filtering,
  normalization/HVGs, cell cycle, Harmony or BBKNN integration, Leiden/UMAP,
  markers, and annotation.
- Batch Correction has Correct/Assess tabs with one primary Run button. Read-only
  assessment uses actual scIB label/batch silhouettes and graph connectivity,
  records sampled cell identities and exclusions, and preserves downstream work.
  It is three diagnostics, not the full scIB benchmark or an automatic method ranking.
- Correction reuses one PCA basis and honors both requested dimension bounds.
  BBKNN uses validated non-Annoy search backends; malformed fuzzy graphs are rejected
  both during correction and before clustering an older checkpoint.
- Annotation supports marker scoring, CellTypist, reviewed labels, and an
  embedded Cell Explorer for gene highlighting and cluster naming.
  Mode changes and naming retain the gene, selection and zoom; background reads do
  not override the chosen view. See [browser interaction checks](BROWSER_INTERACTION.md).
  Reviewed names are bound to exact cell memberships, restore in both loading modes,
  and never silently migrate to newly numbered clusters. Unknown cells remain explicit.
- Marker evidence applies the actual BH-adjusted p-value cutoff, saves subset
  rankings back to the project and preserves both logFC directions when requested.
  The browser refuses stale markers/names and ambiguous gene aliases. See
  [annotation reliability](ANNOTATION_RELIABILITY.md).
- [Human PBMC reference annotation](PBMC_REFERENCE.md) uses the installed
  CellTypist broad and fine immune classifiers. Low scores remain Unknown; a
  cluster summary never replaces per-cell predictions. Search a gene and use
  Table to compare expressing cells by cluster, cell type or reference subtype.
- Advanced analysis includes subclustering, Wilcoxon or DESeq2 pseudobulk DEG,
  GSEA, gene panels, DPT/PAGA trajectory inference, Python/LIANA communication,
  optional R CellChat, and scTenifold virtual knockout.
- Subclustering recomputes subset HVGs/PCA/graph/UMAP and saves local IDs, coordinates
  and marker evidence without replacing the global view. Its embedded reviewer uses
  that subset and saves manual names separately. See [subset checks](SUBCLUSTER_RELIABILITY.md).
- Trajectory analysis rebuilds a selected-cell graph and requires an explicit DPT
  root; disconnected cells remain unordered. PAGA is separate, undirected group
  connectivity. Sparse unscaled gene trends and graph/root provenance are saved
  without replacing global embeddings. See [trajectory checks](TRAJECTORY_RELIABILITY.md).
- Communication separates illustrative global-BH LR tests, LIANA consensus ranks
  and optional R CellChat. It saves exact sampled IDs, gene-symbol mapping, human
  resources and per-backend outcomes without a new matrix checkpoint. Optional
  within-block Python shuffling is not donor-level inference. See
  [communication checks](COMMUNICATION_RELIABILITY.md).
  One result-view selector switches method/page previews without recomputing;
  completed CellChat/LIANA views take priority over illustrative plots.
- Virtual KO requires raw counts and an explicit coherent population, resolves
  feature IDs/symbols without ambiguous merging and reuses one WT network for
  independent single-target experiments. Network FC is not expression fold change.
  Save the actual count panel, WT tensor, manifold coordinates and per-target
  outcomes without a new expression checkpoint. See
  [knockout checks](KNOCKOUT_RELIABILITY.md).
- Pseudobulk defaults to explicit biological replicates, combines technical
  captures, supports donor pairing and covariates, rejects confounding, and
  exports the count aggregates, metadata, design matrix, and contrast.
- GSEA binds only the current branch's registered DEG inputs with checksums,
  audits ranking/identifier exclusions and gene-set overlap, and saves exact
  ranking, GMT and backend settings. Failed computation is distinct from a valid
  result with no passing terms. See [enrichment checks](ENRICHMENT_RELIABILITY.md).
- The same comparison page offers donor-level cell-type proportions: paired or
  independent-label permutation, donor-bootstrap intervals, and BH correction.
  This reads metadata only, including on-demand projects. It is not Milo/scCODA,
  does not adjust covariates, and its outputs cannot be passed to GSEA.
- Module Scoring accepts custom GMT signatures, matches feature IDs/symbols with
  ambiguity checks, and exports gene coverage. Choose Scanpy control-gene scores
  or optional decoupler AUCell; missing genes never count as successful scoring.
- The assistant works offline for guidance and can use configured OpenAI,
  Anthropic, OpenAI-compatible, or Ollama providers for software-aware plans.
  Explicit reruns reuse saved settings, unknown parameters are rejected, and each
  stage rechecks live prerequisites. Constrained requests are never reduced to a
  default offline run. See [assistant validation](ASSISTANT_RELIABILITY.md).
- English and Simplified Chinese UI/help content are supported.
- Standalone-install checks isolate HOME, caches and the executable search path
  on the current Mac. They are not a fresh macOS/second-Mac acceptance; see
  [installation scope](CLEAN_MAC_VALIDATION.md).
- Export creates a branch-specific results ZIP with registered figures/tables,
  labels, UMAP/tSNE coordinates, parameters and per-file checksums. It preserves
  older exports and reports omissions. Matrices are excluded; it is not a reopenable
  project or executable reproduction. See [export checks](EXPORT_RELIABILITY.md).

## Project Storage

Create or open a project folder on Home before loading data. Every project owns
its `project.scatelier` manifest, `checkpoints/`, and `outputs/`. The newest
checkpoint is restored when the project is reopened. Moving the complete project
folder is supported because checkpoint references are stored relatively.
Data-changing results save a new checkpoint before committing the manifest and
removing unreferenced files. Filtering keeps the last unfiltered checkpoint so
rerunning QC or changing thresholds can include previously excluded cells.
Read-only DEG, enrichment, export, and AI results reuse
the existing dataset rather than duplicating it. Result summaries and output paths
are restored lazily when their page is opened, including after moving the project.
On-demand projects reference the original H5AD or 10x H5 without copying its
expression layers. Keep that source and any metadata CSV available. Saved reference
coordinates are verified against the source file's SHA-256 on reopen, which
requires a sequential read of the file. Reviewed cluster names
are saved in the project, not written into the input file.
The disposable `cache/gene-vectors/` cache is limited to 64 MiB and can be deleted
without losing analysis results. First queries of uncached genes still read the
source; this does not convert a CSR matrix to a column-indexed store.
Alternative outputs live in `branches/<id>/outputs/`. Checkpoints referenced by any
saved branch are retained. Branches are independent alternatives, not an unlimited
per-step undo history. Keep the entire project folder when moving or backing it up.

## Validation Status

The automated suite covers project persistence, dependency/readiness checks,
pipeline status, native GUI navigation, Cell Explorer expression highlighting,
large-data regressions, and current APIs for DESeq2, LIANA, Scrublet, CellTypist,
BBKNN, GSEA, and scTenifold. The exact current test count is reported by the test
command rather than maintained manually in this file.

Important limits:

- External LLM calls require the user's provider configuration and may incur
  provider cost; offline guidance remains available without a key.
- R CellChat is optional and depends on a working system R plus CellChat and its dependencies.
- SoupX additionally needs R with SoupX, Matrix, and jsonlite. The local user
  library is `~/.scatelier/R/library`, overridable with `SCATELIER_R_LIBS`.
- See the [public PBMC workflow](PROJECT_USERFLOW_VALIDATION.md),
  [multi-sample and ambient RNA notes](ADVANCED_VALIDATION.md),
  [integration metrics](INTEGRATION_QUALITY.md) and
  [million-cell validation](MILLION_CELL_VALIDATION.md). The latter fits a
  30,000-cell reference, not a full all-cell Leiden graph. These are workflow
  checks, not independent replications of published biological conclusions.
- Checkpoint/manifest protection does not yet version every figure/table or roll
  back in-place changes in memory. Stop waits for the current library operation
  to finish, saves completed work, then prevents subsequent steps.
- Local regression checks do not certify hosted CI, other platforms or a signed desktop release.
- DPT/PAGA and ligand-receptor inference are models for hypothesis generation,
  not direct proof of lineage or signaling.
- The PyInstaller specification is maintained but a signed/notarized `.app` is
  not part of the source beta.

## Layout

The latest ecosystem review, implemented changes, limitations, and acceptance
criteria are in [the open-source benchmark](OPEN_SOURCE_BENCHMARK.md).

```text
src/scatelier/       Analysis engine, native GUI, CLI, and shared helpers
src/scatelier_app/   Native PyInstaller launcher
r_scripts/           Optional CellChat R backend
packaging/           Local packaging configuration
tests/               Engine and GUI regression tests
```
