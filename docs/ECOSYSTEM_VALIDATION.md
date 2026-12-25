# Ecosystem-inspired validation

Date: 2026-11-02. Local development only; no GitHub publication or signed build.

## What Was Learned

This is a focused review of representative projects, not every GitHub repository.
No upstream implementation was copied or vendored.

| Reference | Lesson | Action / boundary |
| --- | --- | --- |
| [pertpy Milo](https://pertpy.scverse.org/en/latest/api/tools/pertpy.tools.Milo.html) and [scCODA](https://pertpy.scverse.org/en/latest/tutorials/notebooks/sccoda.html) | Abundance questions need donor-aware designs and explicit compositional assumptions | Added a simpler donor-label permutation option; neither upstream model is implemented |
| [speckle / propeller source](https://github.com/phipsonlab/speckle/blob/main/R/propeller.R) | Use per-replicate cell-type fractions, not cells as independent observations | Adopted this design principle, not the transformed-proportion/limma algorithm; no GPL source copied |
| [decoupler AUCell](https://decoupler.scverse.org/en/latest/api/generated/decoupler.mt.aucell.html) | Established rank-based gene-set scoring; scores are not statistical tests | Integrated the real optional Python backend, custom GMT and coverage evidence |
| [scib-metrics benchmark](https://scib-metrics.readthedocs.io/en/stable/notebooks/lung_example.html) | Assess biological conservation and batch correction together | Prioritized a later integration-quality comparison; not implemented in this pass |
| [scvi-tools](https://github.com/scverse/scvi-tools) | Persist probabilistic models and validate reference mapping | Future optional, isolated environment; no scVI/scANVI training or mapping claimed |
| [CELLxGENE API design](https://github.com/chanzuckerberg/cellxgene/blob/main/dev_docs/REST_API.md) | Separate expression transport from coordinates and support linked selection | Existing persistent scene/cache retained; joint metadata/gene filters remain a gap. The API document itself warns of divergence from current implementation |

## Implemented Behavior

### Donor Fractions

Choose cell-type proportions in the existing Differential Expression page. Select
the biological donor, condition column and two condition values. The cell-type
column remains available in Advanced Options; no sidebar page was added.

- Pool technical captures within each donor/condition. Keep zero counts for absent
  cell types. The denominator is all labeled cells in that donor/condition, not the
  selected cell type alone. The current input's filtering defines that universe.
- Compare unweighted donor mean fractions; positive effects mean group 1 exceeds
  group 2 in percentage points. These are not expression fold changes.
- Use SciPy two-sided label permutation. Paired data swap conditions within each
  donor (`permutation_type="samples"`); independent data permute donor group labels.
  Exhaustive enumeration is used when the requested resamples cover all assignments.
- Report BH FDR across present cell types and 2,000-resample donor-bootstrap
  percentile 95% intervals. With few donors these intervals can be unstable.
- Require at least two donors/group or two complete pairs. Reject missing labels,
  duplicate cell IDs, cells-as-donors, unacknowledged repeated donors, incomplete
  pairs and nonempty covariates. Explicitly excluding incomplete pairs is auditable.
- Export counts, fractions, donor metadata, exclusions, design, parameters, seed,
  SciPy version, effect/CI/test tables, and plots. Never access the expression matrix.
- Prevent GSEA from using proportion outputs or stale gene files from an earlier
  comparison. GUI, assistant plans and direct module calls share this distinction.

This method assumes exchangeable independent donor labels, or exchangeable paired
condition labels under the null. It does not remove confounding, estimate absolute
cell expansion, or replace Milo/scCODA/propeller. Increasing permutations cannot
replace biological donors.

### Gene Programs

The existing Module Scoring page offers Scanpy control-gene scoring or optional
decoupler AUCell, with a GMT file picker. More settings stay collapsed. Normalized
imported objects can be scored before annotation or UMAP; group means and embedding
plots are optional.

- GMT format: tab-separated name, description, then genes. Maximum 8 MiB, 200 sets.
  Set names must be unique; each retained set needs three uniquely matched features.
- Exact feature IDs take precedence. Case-insensitive symbols can resolve through
  supported variable metadata; ambiguous aliases are excluded, never chosen at random.
- Prefer `layers['lognorm']`, otherwise use `X` with a warning to verify normalization
  and absence of regression. Do not silently normalize, use `.raw`, or subset to HVGs.
- Use actual `decoupler.mt.aucell`, `raw=False`, `empty=False`, `tmin=3`, batches of
  128 cells and the requested top-gene fraction (default 0.05). Preserve source
  feature order, including its influence on tied ranks in decoupler's implementation.
- Export all per-cell scores, group means, GMT hash, coverage/missing/ambiguous genes,
  feature universe, input layer, parameters and backend versions. Plot at most 12
  programs on existing embeddings; retain all scores in the table.
- No matching sets is a failure with coverage diagnostics, not successful scoring
  of zero modules. Scoring failure leaves original observation columns unchanged.
- New H5AD-safe score keys allow GMT names containing slashes without breaking saves.

Scores are not probabilities, significance, causal TF effects, or absolute activity
comparable across signatures. Small marker panels can distort rank/control scores.
Group-level inference still requires independent donors. AUCell needs an in-memory
normalized matrix; million-cell/on-demand scoring is not claimed.

The optional Python decoupler package is BSD-3-Clause. The local validation uses
2.3.1; it was installed without upgrading existing analysis libraries. Python 3.11
can resolve decoupler 2.2; current 2.3 needs 3.12. Python 3.10 retains Scanpy scoring.

## Verification scope

Public PBMC data were used for a software check of program scores against
the underlying backends. This is a numerical comparison, not a replicated
cohort or evidence that an inferred cell identity is correct. Donor-level
contrasts require independent biological replicates.

## Remaining Priorities

1. Add actual covariate-adjusted abundance models (Milo/scCODA or an audited R adapter)
   on a larger replicated cohort, with independent numerical references.
2. Assess integration quality before adding more integration methods: cell-type
   conservation, batch mixing, rare-label retention and held-out mapping benchmarks.
3. Extend the current viewer with joint metadata/gene filters and persistent selections.
4. Isolate optional heavy model environments and record complete per-run provenance;
   do not load a foundation model merely to add an AI label to the interface.
5. Broaden biological validation and clean-machine testing before any publication.
