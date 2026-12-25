# Project Operations And Branch Isolation

Reviewed: 2026-11-08. Local beta only; no remote repository or public release.

## What Changed

Previously, revision conflicts were detected at the final project-manifest save.
A stale window could already have run a module and overwritten a current CSV or
plot. Regression cases reproduce this with all three former entry points: GUI
worker, assistant plan and CLI pipeline. Rejecting the final manifest alone did
not preserve those output files.

`AnalysisContext.execute_module` now acquires the project's local advisory lock
and checks the saved revision **before** calling the analysis module. It holds
ownership through calculation, output creation and checkpoint/manifest commit.
GUI workers, assistant steps, CLI pipeline steps and CLI's initial load use this
same path instead of separate calculate/commit/error implementations.

- A stale or busy attempt does not call the backend, create checkpoints, mark a
  saved valid result failed, or overwrite outputs.
- Ordinary backend failures still invalidate downstream result states and record
  failure. If saving that failure also fails, the GUI log retains that warning.
- Direct persistent commits validate before writing a checkpoint. Branch copying,
  project restoration and standalone result export use the same lock protocol.
- Locks are nonblocking: the interface reports a translated conflict instead of
  waiting indefinitely. Other independent projects remain usable.
- Nested calls in the owning thread can safely save the manifest. Different
  threads/processes cannot use that reentrancy; ownership tracking includes PID.
  A forked child does not explicitly unlock an inherited parent lease.
- A rejected Run stays visibly failed when its worker finishes; it no longer
  immediately changes back to the earlier saved result's Completed state. The
  earlier scientific result remains valid metadata, distinct from this failed
  operation attempt. Reopening uses the latest saved project.

No primary GUI buttons or settings were added.

## Branches And Portability

Branches already copied outputs into separate directories. The correction also
rebases current parameter/plugin paths into those copied outputs, not only the
saved result paths. A failed fork restores all remapped dictionaries.

Moving a project rebases its internal sample, metadata and resource paths. Paths
outside the original project remain unchanged. This includes on-demand H5AD
projects whose companion cell-metadata CSV lives under the project folder; they
can restore without rewriting or duplicating the expression matrix. Project-level
inputs remain shared across branches rather than being copied as new raw inputs.

## Validation

Evidence is archived at `validation_runs/2026-11-08-operations/final/`.
Only reports with `complete: true` represent completed validation. The retained
baseline stale-writer report intentionally contains three failures demonstrating
the old behavior; it is separate from the final regression report.

Unit/integration checks cover stale GUI/agent/pipeline writers, nested locks,
separate threads and a separate Python process, lock release, independent projects,
removed manifests, failed commits/forks, checkpoint protection, translated errors,
and moved internal metadata. The Windows locking branch has not been run on real
Windows hardware by this macOS validation.

The existing public 10x PBMC input is used for a fresh GUI workflow: 1,222 input
cells, 1,073 retained cells and 10 clusters. A separate copied project exercises
Home's branch action, rejects an older window's Run, reruns marker analysis with
stricter thresholds, exports that branch and restores Main. Parent outputs and
the source test project are checked by hash. Export does not add matrix checkpoints;
a new data-bearing marker result may create a distinct checkpoint while the parent
still references the original one.

These are offscreen Qt widget/action tests with supplied dialog selections,
not physical mouse control or biological validation of the marker labels.

```bash
PYTHONPATH=src QT_QPA_PLATFORM=offscreen \
MPLCONFIGDIR=/tmp/scatelier-operations/mpl \
NUMBA_CACHE_DIR=/tmp/scatelier-operations/numba \
XDG_CACHE_HOME=/tmp/scatelier-operations/cache \
NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_project_operations.py \
  --source-project /absolute/path/to/a/saved/pbmc/project \
  --output /tmp/scatelier-operations/new-run --language zh
```

The driver first copies the source project into a new output directory. It refuses
an output inside that source or a source containing symlinks, and never modifies
the supplied project. Repeat with a different output and `--language en`.

## Boundaries

One operation owns a project, including its branches; simultaneous analyses in
different branches of the same project are intentionally rejected. This is local
cooperative locking, not a guarantee for every network/synchronized filesystem,
external script or manually edited output. Standalone raw module calls should use
`execute_module` when operating on a saved project.

The `.scatelier.lock` file is intentional. OS locks release when their owning
handles/processes end; the file's presence alone does not mean the project is
busy. Deleting a live lock file is not a recovery procedure.

The change prevents competing operations from writing first and discovering a
conflict afterwards. It does **not** make all scientific backends transactional:
in-place matrix mutations and output files written by a legitimate operation
before its own calculation/save failure are not generally rolled back. Existing
checkpoint recovery, scientific method limits and redistribution review remain
separate requirements. No completeness, originality or publication guarantee is
inferred from these functional checks.
