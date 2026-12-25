# Reviewed Names And Dependent Outputs

Reviewed: 2026-11-09. Local beta only; no public release.

## Changes

Manual name edits previously invalidated saved result statuses but left owned
scores, subclusters and trajectories inside the data/checkpoint. Those fields
could survive reopening and appear in exported cell metadata.

`assign_cluster_name` now owns the project operation/revision before evaluating
the grouping or changing any metadata. Stale/busy windows are rejected before
the edit starts. Reentering the same current name is a no-op: it does not rewrite
the manifest, append history or invalidate downstream analyses again.

An actual edit clears the dependent result summaries and known owned fields.
Global labels invalidate subset results; subset-name edits preserve their own
grouping/coordinates while conservatively invalidating annotation consumers.
Independently supplied labels/scores and the current global clustering remain.

The edit does not copy or rewrite an expression checkpoint. Instead, a small
`plugin_data.annotation_output_invalidations` list records the owned output
families still invalid. These removals are replayed when a checkpoint or backed
metadata overlay is restored, before saved interactive names are reapplied.
The whitelist is restricted to gene-program scoring, subclusters and trajectory
outputs. Successfully rerunning one of these producers removes its own pending
invalidation; other pending producers remain invalid. Loading a new dataset
does not inherit invalidations from the previous dataset.

Failed annotation saves restore removed fields by reference, the previous name
and metadata, completion state, history and observation-column order. Branches
retain independent sidecar state while sharing unchanged expression checkpoints.
Source H5AD/overlay contents remain unchanged for read-only projects.

## Validation

Evidence: `validation_runs/2026-11-09-annotation/final/`.
Four deliberately failing baseline regressions reproduce the old behavior and
are separate from the final passing suite.

The real-data driver copies the already validated public PBMC project: 1,073
cells and 15,055 genes. Actual modules compute a 408-cell subset analysis, 12
gene-program scores and DPT metadata for all 1,073 cells. A Qt browser name-edit
button triggers invalidation. The driver verifies unchanged checkpoint bytes,
preserved global labels/coordinates, cleaned advanced fields, correct reopening
and export, and unchanged source-project hashes. It runs in Chinese and English.

These are offscreen Qt widget events, not physical mouse control. The automatic
population labels and explicit first-cell DPT root are technical test choices,
not independently validated cell identities or a biological trajectory claim.

```bash
PYTHONPATH=src QT_QPA_PLATFORM=offscreen \
NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_annotation_outputs.py \
  --source-project /absolute/path/to/saved/pbmc/project \
  --output /tmp/scatelier-new-annotation-check --language zh
```

Use fresh independent output folders and writable plotting/JIT caches. Repeat
with `--language en`. The driver rejects destinations inside the source and
source symlinks, then operates only on a copied project.

## Boundaries

This records invalidated metadata, not full data lineage or a general rollback
engine. Unmarked arbitrary imported fields cannot be reliably attributed to a
producer. Module output files remain historical on disk; invalidated registered
outputs are excluded from new exports rather than deleted. Backend expression
mutations, process termination and every output-file write are not transactional.

Old binaries do not understand the new sidecar invalidation record. Do not
downgrade a project and assume the old application will hide these fields. A
versioned project-schema/upgrade policy remains a release-readiness requirement.
