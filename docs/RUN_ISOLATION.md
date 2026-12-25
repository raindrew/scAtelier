# Analysis Attempts And Failure Recovery

Reviewed: 2026-12-23. Local macOS development; no publication.

## Saved Projects

The shared project output directory is no longer a backend's scratch workspace.
Every persistent `AnalysisContext.execute_module` call creates:

```text
outputs/runs/<unique-run-id>/
  run.json
  <module's existing output folders and files>
```

Branches use their own output roots. Older flat output layouts remain readable.
Run records include actual parameters with credential fields redacted, module,
branch, timestamps, starting revision and input checkpoint references. They are
attempt records, not a full immutable environment/data-provenance system.

The project manifest is the commit authority. Only after a successful checkpoint
and manifest save do new artifacts become current. Earlier successful files are
not overwritten or copied into a mutable alias. Failed/incomplete files remain
in their own attempt directory for diagnostics and are excluded from exports.
Input checkpoints must be saved before the backend starts; a failure there does
not start computation. Existing read-only projects do not copy their source matrix.

Filtering pins the previous full checkpoint as `before_filter`, in addition to
the latest result. Branches can share that file until no branch needs it.
Repeating QC, ambient correction, doublet detection or filtering after a filter
loads that checkpoint separately, leaving the committed result intact on failure.
A missing pin blocks these reruns rather than substituting an already filtered
matrix. Repeating QC restores original counts for scAtelier-corrected inputs;
the internal QC refresh during ambient correction uses corrected counts.

On-demand reference overlays include the input file digest. Loading another
matrix discards the old overlay reference. Reopening verifies the digest and
both axes before applying the saved analysis. A changed or unverified source
requires reimport and recomputation, not a metadata-only migration.

Explicit output paths are bound to the producing run. Preview no longer searches
all output subdirectories for a coincidentally matching filename. DEG/GSEA reads
the registered current producer's manifest/pointer, not an older shared pointer.
Exports retain the familiar `results/<module-folder>/...` layout while recording
the actual run-specific source paths and hashes. Colliding archive names do not
silently overwrite each other.

## Failure And Restart

- A malformed attempt record is logged and ignored without rewriting it.
  The next export includes recovered attempt IDs and states, while scientific
  files still come from the last committed successful results.

- Exceptions and returned failed results reload the saved project data, metadata,
  parameters and downstream completion state. This discards in-place backend
  mutations instead of keeping a damaged matrix in the current session.
- A failed attempt is distinct from the last valid scientific result. Navigation
  and progress remain Failed; the existing result area explains when it shows a
  previous saved result. No run-history page, recovery button or new mode is added.
- First failures may retain their explicit diagnostic figures/tables, but not
  their mutated dataset as current data. Exports omit failed diagnostics.
- If saving the failure record also fails, the previous manifest/checkpoint
  remains authoritative; a surviving journal allows recovery after space/access
  is restored. If saved data itself cannot be loaded, the in-memory dataset is
  cleared and further analysis requires reopening; unsafe mutated data is not used.
- A process exit before commit leaves a Running journal. On reopen under the
  project lock it becomes Interrupted, and previous saved results are used.
- If the manifest committed before the journal was finalized, recovery recognizes
  its run ID as committed rather than incorrectly rolling it back. A save cleanup
  exception after manifest replacement must not delete the committed checkpoint.
- New upstream success invalidates old failure badges as well as old scientific
  results. Failed reruns do not invalidate results derived from the retained data.
- The assistant sees the failed attempt and retained results separately. Existing
  white/glass surfaces and controls are unchanged; notices are bilingual.

## Validation

Evidence: `validation_runs/2026-11-09-runs/final/`. Only reports with
`complete: true` denote completed checks. Deliberately failing baseline cases
are retained separately from final regression results.

Regression checks cover distinct output paths, a mutating failed return/exception,
manifest failure, initial snapshot failure, process exit, authoritative post-save
recovery, redacted parameters, invalidation and explicit isolated DEG/export input
binding. GUI checks cover first import failure, agent failure, mode diagnostics
and retaining visible Failed state rather than flashing back to Complete.

The real PBMC driver copies a saved 1,073-cell project, runs actual marker analyses
with different settings, then injects a failure after writing real marker outputs
and mutating expression. It checks restored expression, preserved file hashes,
valid downstream state, bilingual GUI messages, a separate child process exiting
before commit, reopen, and export of only the registered last valid marker table.
This is Qt widget automation, not physical mouse control or biological validation.

```bash
PYTHONPATH=src QT_QPA_PLATFORM=offscreen \
NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 \
python scripts/validate_run_recovery.py \
  --source-project /absolute/path/to/saved/pbmc/project \
  --output /tmp/scatelier-new-recovery-check --language zh
```

Use fresh independent output folders and writable plotting/JIT caches. Repeat
with `--language en`. Source project hashes are checked; raw user data is not edited.

## Limits

The guarantee concerns modules executed through the saved-project context and
files they write to the supplied output directory. Raw `module.run` and
nonpersistent calls are not this transaction API. It does not sandbox arbitrary
plugins or undo external side effects, edits made by programs ignoring the lock,
network filesystem failures, or loss/corruption of the saved checkpoint itself.
Process-exit/write-error tests are not a physical power-loss/storage certification.

Rollback may reload a large in-memory checkpoint, so failure recovery can have a
temporary memory/I/O cost. Run outputs are retained, but old expression checkpoints
still follow the existing retention/branch rules: this is not arbitrary historical
matrix rollback or resumable mid-library computation. Uncommitted temporary
checkpoint files may remain after termination but are not selected as current.
Old binaries do not understand attempt state; do not downgrade edited projects
and assume their status/history will be interpreted correctly.
