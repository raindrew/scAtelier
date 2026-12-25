# Rerun State And Derived Data

Reviewed: 2026-11-08. Local beta; no publication or public distribution.

## Corrected Behavior

Previously the dependency graph cleared completion markers and stored result
summaries, but left PCA, graphs, UMAP, cluster labels and automatic annotations in
AnnData. Clustering could silently reuse those old principal components, including
when normalization/HVG settings or the requested PC count had changed.

Successful context commits now discard the invalidated derived fields before
writing their new checkpoint. This applies to GUI workers, assistant execution,
CLI pipelines and direct `AnalysisContext.commit_result` calls.

- Upstream reruns discard conventional PCA/Harmony, loadings, neighbors, UMAP/tSNE
  and Leiden outputs when their producing steps become invalid.
- Cell-cycle processing is an optional dependency of batch processing: changing
  regression settings invalidates integration and downstream results too.
- New batch results retain their freshly computed correction graphs and preview
  coordinates. A new clustering result retains its new labels and UMAP.
- Invalidated markers and scAtelier-owned automatic annotation, gene-program,
  subcluster and trajectory fields are removed. Dynamic score/subcluster fields
  are identified from their saved ownership metadata, not broad name matching.
- Independent imported labels, custom embeddings, original count layers and
  external files are not deleted. Failed annotation attempts alone do not make
  imported label columns app-owned.
- Reviewed name mappings remain in project metadata. They are reapplied only
  when the exact cell-to-cluster membership fingerprint still matches. A new data
  load does not inherit the previous dataset's reviewed name mappings.
- Any new analysis invalidates the previous Export Results completion state.
  Existing archive files remain historical snapshots; they are not overwritten.
- Existing export collection excludes unregistered/invalidated result files.
  Exported cell metadata and coordinates now reflect the cleaned current data.
- The existing annotation page clears old previews and disables its browser while
  there are no current coordinates/clusters. No new GUI controls were added.

Uncorrected clustering refits PCA using the current expression and selected HVGs,
honoring the requested PC count and seed. The PC limit uses the selected feature
count, not the full gene count; a smaller available dimension count is reported.
Valid Harmony/BBKNN results retain their intended representation/graph. Missing
corrected data fails explicitly instead of substituting uncorrected PCA.
Batch-state checks accept Python and NumPy booleans; the installed AnnData version
returns ordinary Python booleans for the tested saved flag. NumPy compatibility
is a defensive imported-data check, not evidence of a universal reopening bug.
New diagnostic messages are available in Chinese and English.

Normalization constructs its raw-count snapshot from expression and gene metadata
only, avoiding a temporary full copy of previous layers, graphs and raw data. It
also creates its own figure directory and replaces the previous log1p declaration
before transforming restored counts. This is not a measured memory benchmark.

## Validation

Evidence: `validation_runs/2026-11-08-rerun/final/`. Only reports marked
`complete: true` are completed workflows. Eight deliberately failing baseline
regressions reproduce old behavior; they are not the final test outcome.

The regression suite covers removal/preservation, failed results, failed manifest
saves, checkpoint restoration, metadata-only cleanup persistence, stale export
exclusion, PCA recomputation, small HVG sets, missing correction data, saved flags,
and Chinese errors. GUI checks confirm obsolete annotation previews/browser state
are cleared when navigating back to the page.

The public 10x PBMC project is copied before each real-data workflow. Its 1,073
retained cells and 15,055 genes are re-normalized with target sum 20,000 and 1,000
HVGs. Reopen/export checks run before reclustering. With 45 PCs and resolution
0.9 the workflow yields 13 groups; after mitochondrial-percentage regression and
30 PCs/resolution 0.5, it yields 10 groups and 1,077 filtered marker rows. These
numbers check execution and data consistency, not correctness of biological labels.
Both languages use Qt widget/action automation, not physical mouse control.
The original project and count input are checked separately and not modified.

Actual Harmony and BBKNN runs use the same real expression with two **artificial
alternating technical batch labels**. After saving/reopening, Harmony's clustering
graph matches an independent Scanpy neighbors call on `X_harmony`; BBKNN's graph
matches the preserved corrected graph. This is a backend/persistence test, not
evidence of biological batch correction effectiveness or replicated study design.

```bash
PYTHONPATH=src QT_QPA_PLATFORM=offscreen \
NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_rerun_workflow.py \
  --source-project /absolute/path/to/saved/pbmc/project \
  --output /tmp/scatelier-new-rerun --language zh

PYTHONPATH=src NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_restored_integration.py \
  --source-project /absolute/path/to/saved/pbmc/project \
  --output /tmp/scatelier-new-integration
```

Use independent fresh output folders and writable plotting/JIT caches. Scripts
copy the supplied project before opening it and reject a destination inside that
project or source symlinks. Repeat the GUI driver with `--language en`.

## Boundaries

Cleanup operates on known producing steps and owned fields; it cannot infer the
lineage of arbitrary third-party annotations/embeddings. It is not a retroactive
repair of old analysis history: rerun upstream analysis in older projects before
treating their existing results as current. Raw standalone `module.run` calls do
not commit project dependency state; use `context.execute_module` for saved work.

Removed metadata are retained by reference during commit and reattached on save
failure. This does not roll back a backend's prior in-place expression mutations,
all changes made during annotation restoration, or output files it already wrote.
Manual annotation sidecar transactions and unchanged-expression analyses retain
their existing persistence contracts; this is not universal transactional data
lineage or a million-cell rerun validation. Third-party rights, scientific review,
binary redistribution review and public-release approval remain separate.
