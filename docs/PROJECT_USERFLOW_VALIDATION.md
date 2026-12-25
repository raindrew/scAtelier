# Project Workflow Validation

Reviewed: 2026-11-06. Local beta only; no public release, remote repository,
Developer ID signing or notarization is authorized by this check.

## Fixes

- New/open project dialogs start in the active project's parent, otherwise the
  user's Documents folder or home. Import pickers prefer the current source
  directory, then the project. A frozen app launched from `/` no longer relies
  on that working directory as the initial project location.
- Setup restores source, sample/group, loading mode and optional metadata paths.
  New projects clear the old form. Editing the source clears restored hidden
  multi-sample definitions, so a new selection cannot silently reload old data.
- The successful load result carries the actual sample definitions. Context
  commits them with the dataset and manifest; failed imports or manifest writes
  do not replace the previous sample identity. This also covers CLI/agent imports.
- Scroll-container styling is scoped to the container itself. The primary Load
  Data button no longer inherits a white background while retaining white text.
  A rendered-pixel regression checks the actual button, not just stylesheet text.
- Scrublet explicitly uses its supported exact-neighbor API. In this environment
  the approximate path returned identical observed and simulated scores and no
  automatic threshold on real PBMC counts. Exact scoring restored a distribution
  and automatic threshold; no manual threshold or alternative doublet algorithm
  was substituted. Constant observed/simulated scores cannot be forced into a
  successful classification with a manual threshold.
- Doublet exports include per-cell scores/status, nullable predictions for
  untested cells, simulated scores, actual threshold and search method. The
  histogram marks the actual automatic or manual threshold.
- Disabled or single-batch correction reports `skipped` without fitting a
  throwaway PCA/UMAP preview. Stale correction representations/graphs are cleared
  on a copy, not on the input. Clustering accepts this saved no-correction state
  while still requiring normalization; a skipped step is not relabeled complete.
- Frozen JIT packages load their external source (`py` collection) rather than
  PYZ code with relative filenames. Copying source beside the PYZ was insufficient:
  Numba ignored the requested cache when it could not locate the function's source
  and attempted a user-wide fallback. This failed under restricted home access.
  The build check uses an unrelated working directory and explicit writable caches;
  giving the executable wider home access is not treated as a fix.

## Public Data And Numerical Check

Input: the existing filtered 10x PBMC 1k resource at
`validation_runs/2026-11-02/inputs/pbmc1k_filtered.h5`.

- Source shape: 1,222 cells x 33,538 features.
- Input SHA-256: `8191f576550c1b449d03441b9eb098ee9f73fa82513d171ba87d31d551e3ffda`.
- Adaptive QC retained all cells in the preview and flagged 140 for filtering.
- Scrublet tested the 1,082 QC-passing cells with 2,164 simulated doublets.
- Exact-backend threshold: approximately 0.2250773; 9 predicted doublets.
- Combined QC/doublet filtering retained 1,073 cells.

Observed scores, simulated scores and predictions are compared with a separate
direct Scrublet call on the identical QC-passing counts and cell IDs. This checks
the application's backend integration, not biological ground truth or sensitivity
to undetected homotypic doublets. Exact neighbors may be slower on large capture
libraries; million-cell doublet detection is not validated here.

The backend is used through its public API, not copied or represented as an
original scAtelier algorithm. See the [Scrublet source/API](https://github.com/swolock/scrublet/blob/master/src/scrublet/scrublet.py)
and existing method/dependency acknowledgements.

## GUI Evidence And Boundaries

Final reports and images are archived under
`validation_runs/2026-11-06-userflow/final/`.
`real_zh/validation.json` and `real_en/validation.json` are authoritative only
when `complete` is true. Failed/intermediate reports are not promoted to success.

The reproducible driver creates a fresh project through Home, loads the public
counts, clicks Run through QC/doublets/filter/normalize/batch/clustering/markers/
offline marker annotation/export, then opens the project in a new MainWindow.
It verifies saved sample identity, import form, per-step statuses, identical UMAP,
a valid matrix-free export ZIP and unchanged source hash. The original November
run kept one checkpoint; the current driver expects the latest result and the
unfiltered input, and checks both are still present after reopening.
Warnings for exploratory marker annotations and skipped analyses remain visible.
Marker labels are not validated atlas annotations or a reproduced paper result.

The driver uses Qt widget mouse events in the offscreen Qt platform and substitutes
only the file-dialog selection. It is not physical mouse control, a native macOS
file-picker test, or proof that every advanced analysis was rerun. Screenshot
inspection checks the newly fixed controls at 1200 x 820; previous independent
advanced-module/large-data evidence keeps its own scope and limitations.

A separate desktop-control attempt did use native mouse/keyboard input to create
an isolated test project. The control connection subsequently timed out. The
manifest existed and a process sample showed the app idle in its Qt event loop;
there is insufficient evidence to call this an application hang. No full physical
mouse workflow is claimed. The initial picker showed New Folder disabled at the
system root but enabled in an owned directory, so the fix targets the initial
directory rather than claiming native folder creation was generally broken.

Run from the source root with writable caches and an unused output path:

```bash
PYTHONPATH=src QT_QPA_PLATFORM=offscreen \
MPLCONFIGDIR=/tmp/scatelier-userflow/mpl \
NUMBA_CACHE_DIR=/tmp/scatelier-userflow/numba \
XDG_CACHE_HOME=/tmp/scatelier-userflow/cache \
NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_project_userflow.py \
  --input /absolute/path/to/pbmc1k_filtered.h5 \
  --output /tmp/scatelier-userflow/new-run --language zh
```

The driver waits in a Qt event loop rather than repeatedly entering Python via
`QTest.qWait`: thread sampling showed frequent polling could starve FreeType's
Python file callbacks during worker-side font rendering. Earlier timeout/timing
reports from that driver are retained as diagnostic evidence, not promoted to
application speed or deadlock claims.

Tests cover directory selection, Home creation/open, form restore/reset, edited
sources, failed import identity, transactional rollback, exact-neighbor invocation,
degenerate scores, CSV evidence and skipped-correction prerequisites. Source
permission, third-party notices and distribution review remain separate from
these functional checks; see `PROVENANCE_AND_DISTRIBUTION.md`.
