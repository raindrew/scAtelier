# Assistant Reruns And Execution Boundaries

Date: 2026-11-03. Local development only; no publication or signed build.

## User Experience

The assistant still uses the existing chat panel and confirmation dialog. No new
navigation page or mode is required. A simple request such as "Rerun clustering"
can be handled offline; the requested completed step now actually runs again.

Saved settings are reused. Explicit parameter changes override only the named
settings. Missing prerequisites use their own saved settings, including a decision
to continue without doublet filtering. The confirmation warns about downstream
results that will become outdated. Previewing or canceling never changes the project.

Only short, explicitly recognized commands use the offline execution shortcut.
Requests containing parameter changes, exclusions or multiple operations are not
reduced to a default run. A configured model receives the complete request; the
offline helper explains that it cannot reliably prepare that plan and runs nothing.
Questions and negative commands are not execution requests. Subcluster requests
no longer accidentally select whole-dataset clustering.

After an AI-driven run, the parameter editor displays the settings actually used.
Completed plans collapse the log area so figures have more room; failures keep the
diagnostics available. The assistant input, Send button and thinking state are
translated in Chinese and English. Plans containing warnings are not displayed as
unqualified successes, and skipped steps never become completed in assistant state.
The Send button reserves enough width for both labels under the real application
style; finished-run screenshots wait for the layout to settle after logs collapse.

## Tool Contract

- A requested completed step is a rerun; only reusable, non-requested prerequisites
  can be omitted. Dependency planning accounts for invalidation by requested reruns.
- Explicit settings for a prerequisite are retained even if it appears later in
  the original model response. Planning does not mutate the actual project.
- Unknown parameter names, empty plans, duplicate requested modules and dependency
  cycles are rejected. They cannot silently turn into a default or zero-step success.
- Every stage checks its current data, required completed steps, parameters and
  packages immediately before running. A skipped prerequisite cannot authorize a
  dependent stage. Data loaded by an earlier stage is checked again at execution.
- Exceptions invalidate stale downstream status. Failure-status write errors are
  logged without hiding the original calculation error or reporting completion.
- The model manual is generated from all registered parameters, including advanced
  choices and declared numeric ranges. It is not a hand-maintained subset.
- Project and branch changes clear the old assistant conversation and interpretation.
  Invalidated results are removed from the current-result summary. On-demand H5AD
  latent representation names are exposed without loading expression.
- Redacted saved credentials are never reused as literal API keys. Confirmation
  text does not display credential values.

The executor still uses the existing project commit/checkpoint mechanism. This is
not arbitrary Python/shell execution, a complete run-history system, or a rollback
mechanism for third-party in-place mutations. Rerunning QC on an already filtered
object cannot recover cells previously removed; reload original counts for that.

## Interpretation And Checks

See the agent orchestration and GUI regression tests. Local fixtures exercise confirmation and state handling, not live model quality or external service availability. [Data handling](../SECURITY.md) also applies to chat.
