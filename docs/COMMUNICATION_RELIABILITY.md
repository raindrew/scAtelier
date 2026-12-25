# Communication Analysis And Evidence

Date: 2026-11-05. Local beta work only; no publication or signed distribution.

## Distinct Analyses

The previous module marked raw cell-label permutation p-values below 0.05 as
significant, ignored symbol metadata, silently changed some LIANA group names,
swallowed optional failures, and could report R completion without valid outputs.
The fixed implementation separates these analyses instead of describing them as
independent cross-validation:

- Python always attempts the fixed illustrative human single-gene LR panel. Its
  score is a product of mean expressions, not a communication probability. It does
  not model complete ligand/receptor complexes (for example, a lone integrin
  subunit does not establish a functional integrin complex).
- Optional LIANA uses its installed `consensus` resource and complex-aware method
  aggregation. Magnitude/specificity consensus ranks are not adjusted p-values,
  measured signaling or independent biological replication.
- Optional R CellChat uses human protein interactions, complete complex/cofactor
  definitions and its own probability/bootstrap/pathway procedure. Its output
  family differs from Python and LIANA, including library self-group interactions.
  Counts, scores and thresholds are not interchangeable across these analyses.

There is no claim of ligand binding, protein activity, physical proximity, causal
signaling, differential communication between conditions, or donor-level inference.
Current built-in resources are human; no species detection, ortholog conversion or
direct mouse support is supplied. Appropriate biology and input annotation remain
the user's responsibility. Library agreement is not experimental validation.

## Auditable Input

Choose an actual annotation column, including imported labels. Missing/Unknown/
unresolved groups and groups below the minimum are excluded with per-cell reasons.
Whitespace cleanup cannot merge distinct labels. Focus uses one exact retained
label and a fixed safe filename, not substring/regular-expression matching. It
adds reporting tables without shrinking the testing family.

Sampling is seeded, cell-ID ordered and capped per group. If a block column is
chosen, quotas are proportional within group/block strata, retaining at least one
cell per stratum when possible. Original labels, block IDs, selected IDs and
exclusion reasons are saved. This is a sampled analysis, not an all-atlas result
or equal-donor weighting. Complete label/block confounding prevents execution.

Expression prefers nonnegative unscaled lognorm, otherwise counts, otherwise
nonnegative X. Integer X is treated as counts. Counts are normalized on original
full-library totals and logged before ambiguous features are removed. Invalid,
negative, nonfinite, noninteger counts and zero-library cells are refused; scaled
residuals are not relabeled as expression. Existing symbol metadata is selected
using coverage/nonempty evidence. All ambiguous symbol rows are excluded, never
averaged. Empty symbol entries can retain original feature IDs, but resource
coverage must actually match; an Ensembl ID is not guessed into an HGNC symbol.
No external gene-annotation service is called.

Only the sampled, single-expression working matrix is copied, without the input's
raw and every layer. Python densifies only its LR gene panel. LIANA gets isolated
state and explicit `use_raw=False`; it can allocate/densify its own temporary
resource-gene matrices, so this is not a promise of entirely sparse internals.
The optional R CSV boundary is dense and limited to 100 million values, and its
expression is converted to a sparse Matrix inside R. Oversized R input is an
explicit failed R attempt, not an undocumented substitute analysis.

Backed/on-demand input is refused rather than implicitly loaded. The module is
read-only with respect to the input AnnData and uses `data_changed=False`; progress
and outputs persist without another whole-matrix checkpoint.

## Python Statistics

The test family is every mapped illustrative LR pair crossed with all directed
non-self retained group edges. Zero-score hypotheses stay in the family. All
requested permutations are used with a fixed independent permutation seed.
P-values use `(exceedances + 1)/(n + 1)` without decimal rounding. Global BH is
computed over the complete family, not independently for each ligand or cell pair.
The expression-positive fraction is a reporting condition and does not remove
zero-score hypotheses before BH. Both raw and adjusted p-values, proportions,
means and pass flags are saved. The FDR control is explicitly labeled as belonging
to this illustrative family, not LIANA ranks or CellChat probabilities.

By default labels are shuffled across pooled sampled cells. An optional block
column restricts Python shuffling to samples/donors. This retains group counts
within each block but is still a cell-label null, not an independent donor-level
test or a fix for all batch/condition confounding. LIANA and CellChat continue to
use pooled sampled cells; the block setting is not falsely passed off as their
replicate design. There are no new donor-replicate network comparisons here.

At the default 200 permutations, the minimum Python p-value is 1/201. More
permutations improve resolution but cannot add biological replication. A completed
test family with no BH-passing rows is valid, not an execution failure or proof
of absent communication. No coverage, unusable input, or every backend failing
is a failure. Partial success names the analyses that actually completed.
Preview failure does not duplicate a successful numerical backend as a failure.

## LIANA And R Contracts

LIANA receives explicit resource, non-self group pairs, expression fraction,
minimum cells, permutation count, seed, one job, t-test DE and RRA settings.
Collision-free internal group codes are decoded into the original labels; names
such as `A/B` and `A_B` cannot merge. Unknown returned groups, missing schemas or
invalid ranks fail visibly. The helper no longer silently ignores requested method
subsets. Original input metadata/layers are not modified by LIANA's work layers.

The R wrapper passes real positional arguments to the script (including its
convenience API), and checks the output schema, group codes, probability values and
reported seed/minimum/bootstrap settings. A process exiting without output is not
success. Temporary input CSVs are removed; their hashes, full R object, resource
definitions, logs and backend info are retained. CellChat itself handles complex
expression inside `computeCommunProb`; an incorrectly called internal helper was
removed. Centrality is extracted per pathway instead of treating the pathway list
as one node-score vector. Protein database definitions are saved with the run.
Raw empirical zero bootstrap p-values remain library outputs, not exactly zero
probability or certainty. No global BH adjustment of CellChat's table is claimed.

## Storage And Interface

Each attempt has a separate `17-cell-communication/run-<id>/` directory. The
manifest records exact options, preparation, resource/version evidence, outcomes,
warnings and per-file SHA256 values. Sampling, feature mapping, group codes and
coverage, the actual Python expression panel, full result tables, focus tables,
plots and optional library resources/objects are retained. Top-N is display only;
all rows are saved, and plots paginate every twelve rows without truncating at 30.
Previously registered runs are not overwritten by failed reruns. Use analysis
branches to retain alternatives; this is not an all-file rollback transaction.

The same GUI page keeps label column, exact focus and illustrative FDR as basic
controls. Heavy backend switches, block/seed/sampling and algorithm settings are
collapsed. Choices keep the mouse-wheel guard; the basic form has no inner
scrollbar. Guide/tooltips are bilingual, and page scrolling is conditional. A
compact preview is not a substitute for inspecting full-size PDFs and tables.
The existing figure toolbar has one click-only selector when multiple result
figures are available. It defaults to completed CellChat views when present,
otherwise LIANA, otherwise the illustrative result, and switches saved pages
without recomputing or writing checkpoints. Each method has an explicitly named
plot; CellChat scores are not labeled as experimentally calibrated probabilities.
Missing figures clear the old preview, and project changes clear the old list.

Outputs may contain cell/sample identifiers and selected expression. The RDS
object includes normalized sampled data; it is not a share-safe summary. Existing
export rules exclude RDS/whole-matrix formats and report that omission. Derived
CSV panels and identifiers still require review, as do saved database licenses,
before sharing. No remote publication or database redistribution was performed.

## Interpretation And Checks

Review group sizes, excluded observations and the null model. Cell-level permutation results do not establish donor-level effects or physical interactions.

## Primary References

- [LIANA rank-aggregate contract](https://liana.readthedocs.io/en/stable/generated/liana.mt.rank_aggregate.__call__.html)
- [LIANA steady-state tutorial](https://liana.readthedocs.io/en/stable/tutorials/notebooks/basic_usage.html)
- [CellChat maintained repository](https://github.com/jinworks/CellChat)
- [CellChat workflow/input tutorial](https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd)

Installed versions are recorded in the evidence. Current online defaults need not
equal installed-library defaults, so effective options are passed explicitly.
