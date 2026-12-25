# Open-source benchmark and implementation notes

Reviewed: 2026-11-02, with integration follow-up on 2026-11-03. Scope: a desktop scRNA-seq application for non-programmers.

## Research scope

The current [scRNA-tools catalog](https://github.com/scRNA-tools/scRNA-tools/blob/main/database/tools.tsv)
contains 1,856 records. A catalog-level scan identified 90 descriptions mentioning
interactive, graphical, automated, or agent-based capabilities. These are discovery
candidates, not 90 independently validated implementations. The catalog also includes
non-GitHub and non-open-source entries; it is not a complete inventory of GitHub.

The selected official repositories below were inspected through their README and
documentation. Scanpy's QC and Scrublet source files were also read. No external code
was copied as part of that benchmark pass. This statement is not an audit of older
prototype code or proof of ownership. Repository capabilities are reference points,
not a claim that scAtelier implements them. Current dependency credits are recorded
separately in `THIRD_PARTY_NOTICES.md`.

| Official reference | Useful design or scientific principle | scAtelier status |
| --- | --- | --- |
| [Scanpy](https://github.com/scverse/scanpy) | Separate QC metrics from filtering; preserve count-layer semantics | Implemented non-destructive, sample-aware QC and filtering audit |
| [singleCellTK](https://github.com/compbiomed/singleCellTK) | Unified tools, extensive QC, interoperable objects, shareable reports | Count-based QC and optional SoupX work; interoperable reports remain a gap |
| [ICARUS](https://github.com/Enjewl/ICARUS) | Guided stages with graphical feedback for non-programmers | Keep a small basic form and expandable expert settings |
| [ASAP](https://github.com/DeplanckeLab/ASAP) | Separately versioned analysis executor and interface | Environment locking and isolated execution remain planned |
| [CELLxGENE](https://github.com/chanzuckerberg/cellxgene) | Separate coordinate/expression transport, cross-filtering, annotation | Persistent viewer/cache, 1.3M real-count reference analysis checked; linked filters remain planned |
| [ShinyCell2](https://github.com/the-ouyang-lab/ShinyCell2) | Chunked expression storage and reusable exploration views; successor to ShinyCell | Restart-persistent gene caching implemented; coexpression, linked views, and sharing remain planned |
| [CellTypist](https://github.com/Teichlab/celltypist) | Preserve predictions and model scores; support unassigned cells | Implemented per-cell evidence, label-specific confidence, agreement, Unknown |
| [scvi-tools](https://github.com/scverse/scvi-tools) | Probabilistic integration, annotation, model persistence | Optional scVI/scANVI adapter and quantitative validation planned |
| [Seurat](https://github.com/satijalab/seurat) | Multimodal, spatial, scalable analysis | RNA matrices currently supported; multiome/spatial are separate future scopes |
| [nf-core/scrnaseq](https://github.com/nf-core/scrnaseq) | Reproducible FASTQ processing, protocols, containers, structured inputs | Upstream workflow adapter planned; no FASTQ implementation claimed |
| [Milo](https://github.com/MarioniLab/miloR) | Sample-aware differential abundance and experimental contrasts | Missing; prioritize with a study-design editor |
| [pertpy](https://github.com/scverse/pertpy) | Separate donor-aware comparisons from cell-level exploratory tests; expose model assumptions | Donor-label permutation of annotated cell-type fractions added; actual Milo/scCODA adapters remain absent |
| [speckle](https://github.com/phipsonlab/speckle) | Cell-type proportions must use biological replicates; record the design | Principle adopted; our SciPy permutation is not the propeller transformed-proportion/limma method |
| [decoupler](https://github.com/scverse/decoupler) | Gene-set activity should use a defined feature universe and established backends | Actual optional AUCell plus custom GMT, explicit ID matching and coverage evidence added |
| [scIB](https://github.com/theislab/scib) | Evaluate biological conservation, within-type batch mixing and graph structure independently | Three actual scIB diagnostics implemented read-only; sampled cell identities, exclusions and versions recorded |
| [scib-metrics](https://github.com/YosefLab/scib-metrics) | Accelerated integration benchmarking with multiple complementary measures | Official benchmark reviewed; the separate JAX-based full benchmark is not installed or implemented |
| [OmicVerse](https://github.com/omicverse/omicverse) | Unified analysis tooling and natural-language orchestration | Assistant plans are validated; closed-loop result inspection remains planned |
| [CellAtria](https://github.com/AstraZeneca/cellatria) | Document-to-metadata-to-analysis workflow and graph-based tools | Literature metadata retrieval and reproducible agent state remain planned |
| [scGPT](https://github.com/bowang-lab/scGPT) | Learned expression representations and reference mapping | No model backend yet; evaluate against conventional baselines before integration |

Source-level references:

- [Scanpy QC](https://github.com/scverse/scanpy/blob/main/src/scanpy/preprocessing/_qc.py)
- [Scanpy Scrublet](https://github.com/scverse/scanpy/blob/main/src/scanpy/preprocessing/_scrublet/__init__.py)
- [CellTypist score and prediction documentation](https://github.com/Teichlab/celltypist#usage-classification)
- [CELLxGENE layout and expression API](https://github.com/chanzuckerberg/cellxgene/blob/main/dev_docs/REST_API.md)
- [CELLxGENE AnnData adapter](https://github.com/chanzuckerberg/cellxgene/blob/main/server/data_anndata/anndata_adaptor.py)
- [ShinyCell2 HDF5 preparation](https://github.com/the-ouyang-lab/ShinyCell2/blob/main/R/makeShinyFiles.R)
- [Plotly incremental updates](https://plotly.com/javascript/plotlyjs-function-reference/)

## Implemented in this pass

1. QC previews preserve every cell and feature. Counts, genes, mitochondrial,
   ribosomal, and hemoglobin metrics are computed from raw counts. Adaptive
   median/MAD bounds are estimated separately per sample. A fixed-threshold
   alternative remains available. Small samples and constant metrics use hard limits.
2. QC exports the actual per-sample thresholds, cell reasons, and sample summaries.
   Filtering applies those saved recommendations and exports every retention decision.
   Gene filtering happens here, not silently during QC preview.
3. Scrublet uses raw counts from each capture library, considering QC candidates.
   Missing dependencies and model failures never produce successful singlet results.
   Skipped/failed/untested cells retain missing scores and explicit detection status.
   Filtering requires valid predictions for retained cells unless doublet filtering
   is explicitly disabled.
4. Repeating doublet detection invalidates filtering and its downstream results.
   A skipped rerun clears an earlier completed state.
5. The annotation page keeps per-cell predictions, model scores, runner-up,
   score gap and cluster agreement. Only a strict majority of all cells can give
   a cluster a summary name. This never overwrites individual classifier calls.
   See [human PBMC diagnostics](PBMC_REFERENCE.md) for cutoffs and limitations.
6. Advanced parameters are available through a collapsed disclosure. Basic QC
   keeps only method, species, and mitochondrial limit visible. New labels and
   explanations support English and Simplified Chinese.
7. The assistant sees QC flags, detection coverage, and Unknown counts, and clears
   old dataset summaries when switching projects. Generated reports no longer cite
   a fictional scAtelier GitHub repository or claim every installed method was used.
   Clustering also checks the recorded integration status before using a Harmony
   embedding, preventing stale corrected coordinates from a previous run.
8. The project-local launcher resolves its own location. The desktop shortcut is
   updated to the new checkout; future moves only require retargeting the shortcut.
9. Pseudobulk now requires explicit biological donors, combines technical captures,
   supports paired designs and covariates, rejects confounding, and exports its exact
   design inputs. Complex models require sufficient donors.
10. Optional per-capture SoupX is embedded in QC, requires matched raw droplets,
    preserves original counts, refreshes QC, and invalidates downstream results.
    One official 10x PBMC capture was checked with the real R package.
11. Read-only H5AD loading, bounded sparse gene reads, background queries, and a
    local WebGL viewer were checked on local data. Clicks never
    launch an unannounced whole-matrix marker calculation in the GUI thread.
12. Follow-up efficiency work keeps one local viewer scene, transports only changed
    expression vectors, coalesces pending requests, and preserves viewport state.
    A disposable 64 MiB on-disk vector cache survives restarts. Source CSR scans
    remain necessary for uncached genes; no million-cell analysis speed is claimed.
13. GUI, agent plans, and CLI share result commits. Read-only results avoid dataset
    duplication; old checkpoints survive until the manifest commits. Output references
    and summaries restore lazily. Stops preserve completed work and window closure
    waits for active workers. Shared-checkpoint and output-isolated branches are
    now implemented; a complete immutable history of every run remains a gap.
14. Donor-level cell-type proportion comparison fits inside the existing comparison
    page. It exports denominators, zero counts, exclusions, donor-bootstrap intervals,
    two-sided label-permutation p-values and BH FDR. Repeated donors require pairing;
    covariates are rejected rather than silently ignored. No expression read is needed.
15. Existing Module Scoring accepts custom GMT programs and actual decoupler AUCell.
    Exact feature IDs take precedence over symbol aliases; ambiguous mappings are
    excluded and missing coverage is recorded. Failed/empty matching cannot return
    successful zero-module results. Scores and evidence survive project/branch reload.
16. Comparison outputs record their analysis kind so old gene-DEG files cannot be
    accidentally reused by GSEA after a proportion run. Assistant plans enforce the
    same distinction, and the local knowledge explains both new methods.
17. A read-only integration assessment fits into the existing batch page. Real
    scIB label/batch ASW and graph connectivity keep biological conservation and
    mixing separate. BBKNN after-ASW is explicitly unavailable rather than measured
    on unchanged PCA or UMAP. Assessment does not invalidate downstream work.
18. Real-data diagnostics exposed a locally reproduced Annoy single-neighbor
    failure. BBKNN now selects exact cKDTree for up to 50,000 cells and PyNNDescent
    above that, records its backend and validates fuzzy weights before UMAP/Leiden.
    The large-data PyNNDescent path has not been validated at that scale here.
19. Correction computes PCA only once, preserves the chosen range including its
    lower bound, avoids redundant full-layer copies and keeps an uncorrected graph
    for comparisons. Invalidated results no longer remain visible as current GUI results.
20. Assistant tool contracts now preserve explicit reruns, saved settings and later
    prerequisite overrides, reject unknown parameters, and recheck live readiness
    before every step. Complex requests bypass the simple offline shortcut. Separate
    project/branch memory, truthful skip/warning states and parameter-editor updates
    were checked with real subset data; online-model task accuracy is not established.
21. Interactive names now have exact cell-membership provenance, transactional saves,
    memory/on-demand restoration and branch checks. Reclustered IDs cannot inherit
    old names/marker evidence. Marker testing applies real adjusted-p-value filtering,
    retains negative markers when requested, and saves feature-subset rankings without
    copying every raw layer. See annotation reliability for real-data scope and limits.

## Next priorities and acceptance criteria

| Priority | Work | Acceptance criterion |
| --- | --- | --- |
| P0 | Extend study-design validation | Current paired pseudobulk/covariates implemented; add independent numerical references and larger replicated cohorts |
| P0 | Broaden provenance and branch validation | Shared-checkpoint, output-isolated branches and stale-write protection implemented; add complete per-run history and independent environment reproduction |
| P1 | Extend ambient RNA validation | SoupX implemented on matched raw/filtered PBMC; add multiple captures and known contamination benchmarks |
| P1 | Extend scalable storage and linked exploration | Real 1,306,127-cell count QC/reference projection checked; add full-graph million-cell benchmarks, column-indexed reads, selections, and linked gene filters |
| P1 | Reference mapping and integration-quality coverage | Three scIB diagnostics implemented; extend to independent cohorts, held-out scVI/scANVI mapping, rare labels and additional mixing/conservation metrics |
| P1 | Extend differential abundance | Current donor-fraction permutation checked against exact enumeration; actual Milo/scCODA, covariate-adjusted models and larger replicated cohorts remain needed |
| P2 | CellRank/velocity, differential communication, TF activity | Separate validations using time-resolved, replicated communication, and perturbation data |
| P2 | Multiome and spatial | Explicit MuData/SpatialData contracts and dedicated datasets; do not overload the RNA interface |
| P2 | Closed-loop AI | Artifact inspection, grounded statements, versioned tool contracts, resumable plans, and independent task evaluations |

Adding an algorithm should not automatically add a sidebar page. Prefer biological
questions and recommended settings, with expert choices behind the disclosure.

## Migration and validation

Existing analysis projects are not rewritten. Older checkpoints that were
already filtered cannot recover discarded
cells or mitochondrial genes; reload original counts for a fresh QC assessment.
Legacy count matrices remain readable, including categorical sample metadata restored
from H5AD. RNA-only scope and unsigned local-beta status remain in effect.

An existing 2,640-cell, 13,701-gene count checkpoint was exercised through QC,
filtering, normalization, PCA, Leiden/UMAP, markers, and offline marker annotation.
QC flagged 77 cells; 2,563 cells were retained, yielding 5 clusters and 808 significant
markers. Scrublet could not infer an automatic threshold; this was recorded as a
failed detection with diagnostic distributions. The exploratory continuation
explicitly disabled doublet filtering. This is workflow validation, not independent
replication of a paper or proof of annotation accuracy. The old checkpoint lacks
mitochondrial symbols, so mitochondrial QC needs original data for validation.

Previous-pass validation: all 98 automated engine/GUI tests passed, and static checks passed.
The new tests cover preview preservation, count layers, sample-specific thresholds,
H5AD round trips, missing/failed/skipped doublet models, manual thresholds,
filter audits, low-confidence annotation, state invalidation, translated parameter
values, failed-result diagnostics, and advanced controls. English/Chinese Qt layout
screenshots were visually inspected. This does not replace independent biological
validation or testing a signed distribution on a clean machine.

Current-pass real data, timings, package versions, input provenance, and limitations
are recorded in [advanced validation](ADVANCED_VALIDATION.md). The automated suite
now additionally covers paired/confounded designs, metadata identity joins,
lazy CSR/CSC/dense reads, browsing-project restoration, SoupX transactional guards,
native design selectors, and missing R dependencies.

Follow-up timings, save-failure tests, and viewer stress-test boundaries are in
[performance and reliability](PERFORMANCE_AND_RELIABILITY.md).

The real 1.3M-cell count/projection scope, branch semantics, source acquisition and
source-release boundaries are in [million-cell validation](MILLION_CELL_VALIDATION.md).

The next ecosystem-inspired additions, references, real-data scope, and outstanding
gaps are in [ecosystem validation](ECOSYSTEM_VALIDATION.md). No remote publication
was performed for that pass.

Actual integration metrics, the Annoy runtime failure, before/after numerical
references and read-only state checks are documented in
[integration quality](INTEGRATION_QUALITY.md). This follow-up also remains local-only.
