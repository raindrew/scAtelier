# Changelog

## v0.3.0-beta

Source only (`0.3.0b1`), for Apple Silicon and Python 3.13.
[Install or upgrade](docs/INSTALL.md) · [Release notes / 版本说明](docs/RELEASE_NOTES.md).

- Restore cancelled analyses and check assistant claims against available
  project evidence. Online model interpretation remains experimental.
- Review QC sensitivity by lineage, doublet decisions and graph changes.
  Separate exploratory retests from the primary analysis.
- Add per-cell evidence, sample review, graph consensus and optional immune
  transfer with abstention. Compare disputed monocyte and macrophage calls
  across tissues. Review [model fit](docs/EMBEDDING_ATLAS.md) before relying on optional mappings.
- Add a [low-RNA granulocyte reference](docs/LOW_RNA.md) and distinguish
  held-out comparisons from post-adjustment replays.

- Require Pillow 13.1.0 or newer, update the Mac pin, and remove the
  temporary dependency exception. [Older tags](SECURITY.md) are unchanged.
- Add [RNA lineage and probe checks](docs/LINEAGE_SCOPE.md) to the
  experimental human immune atlas review.

## v0.2.0-beta

Source only (`0.2.0b1`). The optional AI Assistant is experimental. Software
checks and model quality are evaluated separately. Neither provider met both
quality targets on the second blinded set. Improved local fallback, Chinese
cautions and checks on filtering, replication and condition comparisons.

- [Evidence selection follow-up](docs/RESEARCH_EVIDENCE.md): distinguish
  questions from commands, require both records for group versus identity
  totals, and clarify untested predictions, mixed clusters and error rates.
  The first prospective run missed a model explanation target.

- [Read-only evidence selection](docs/RESEARCH_EVIDENCE.md): the model can
  select relevant checks for a project question. The app validates local
  denominators, separates reference projections from full clustering and
  distinguishes skipped marker tests from zero hits. Offline replay measures
  explanation visibility separately from correctness.

- [Cross-study assistant evaluation](docs/ASSISTANT_TRANSFER.md): paired, blinded
  review of new public cases and exact execution checks on disposable projects.
  The assistant shows actual RNA caps, checks some numerical and study-design
  claims locally and rejects incomplete or inconsistent model plans.

- [Scientific assistant](docs/ASSISTANT_EVALUATION.md): opt-in bilingual PBMC
  evaluation, isolated hypothetical questions and local cautions alongside
  model answers. Gene highlights now agree on measured-cell denominators and
  distinguish label fractions from independent annotation accuracy.
- The Apple Silicon installer pins PyArrow 26.0.1 for the
  [Brotli advisory](SECURITY.md#macos-dependency-update-2026-12-30).

- [Dual PBMC regression](docs/BENCHMARK.md): separate current and historical
  QC profiles, identity-aware comparisons and per-step analysis environments.
  This does not change the desktop QC defaults.

## v0.1.0-beta

The source pre-release identifies its Python package as 0.1.0.

### Included

- [Cross-platform follow-up](docs/CROSS_PLATFORM_REVIEW.md): more stable
  pair scoring, low-coverage warnings, priority candidates kept by default,
  stricter doublet evidence checks and explicit cell IDs in filtering output.
  A normalized single capture can proceed straight to clustering.

- [Protein and sample-tag checks](docs/PROTEIN_REVIEW.md): additional
  cross-tissue DC2 evidence and two-profile doublet review. The latter's
  additions are retained by default. An advanced control appears only
  when applicable. Cell tables and Methods distinguish calls from removals.

- [Blood reference and uncertainty](docs/BLIND_MAPPING.md): optional
  pretrained DC2 state review, gene omission checks and repeated pair
  fits for doublet candidates in low-coverage libraries. Repeated-fit
  calls count as joint calls in default filtering. See the paired checks
  for conflicting reference labels and limits on generalization.

- [Atlas mapping and co-expression](docs/ATLAS_COEX.md): donor-balanced
  human DC2 rank comparisons and a per-library doublet check without
  synthetic training pairs. Both expose cell-level decisions, coverage
  and bilingual Methods; neither acts on a single score alone.
- [Paired checks](docs/PAIRED_VALIDATION.md): matched-tissue DC2 consensus,
  bounded doublet recovery, zero-MT capture warnings, fixed-floor accounting
  and reference coverage. Targeted filtering schedules required detection.
- [DC2 review](docs/DC2_AUDIT.md) adds a separately fitted second opinion,
  a review table and a cell-ID audit. QC retention intervals and within-library
  simulated doublet score percentiles do not change filtering decisions.
- [Sensitivity checks](docs/SENSITIVITY.md): guarded QC for single-floor
  losses and skewed MT distributions, tissue consensus for human DC2,
  and bounded joint doublet calls. These calls now count toward default
  exclusions; primary calls, candidates and watch flags remain separate.
- [Independent checks](docs/CROSS_CHECKS.md): normal-scaled adaptive QC
  with raw-MAD replay, a synthetic-pair detector, and sorted-profile review.

- Optional [tissue-specific myeloid review](docs/MYELOID.md), including
  DC2/macrophage overlap flags, a local refit script and paired regression checks.
  The annotation page now recovers a blank cluster selection on project reload.

- Optional [rare immune review](docs/RARE_IMMUNE.md) with per-cell evidence,
  paired benchmark checks and bilingual Methods. Default labels are unchanged.

- Double-click macOS source setup with retry, optional shortcut and demo.
- [Public data benchmarks](docs/BENCHMARK.md) with an offline endpoint checker.
- Runtime dependency audit with full pin coverage, strict checks by default and
  a time-limited [Pillow decision](SECURITY.md) for the 0.1.0 source beta.

- A bilingual macOS desktop interface, single-cell RNA analysis, interactive
  expression browsing, project branches and per-run output directories.
- Local regression tests, packaging checks and third-party attribution records.
- A synthetic practice project, bilingual quick start, macOS runtime constraints
  and source archive checks. See [beta notes](docs/RELEASE_NOTES.md).

### Fixed in source

- Upgrade the installer in fresh environments and remove the unused
  pre-commit dependency that resolved to an outdated virtualenv on macOS.

- Built-in cluster labels require two detected markers. Retain raw scores
  and eligibility for review; custom panels still allow one marker.

- Shared result snapshots keep step and retry diagnostics local, recording
  counts instead of raw messages, warnings and failure details.

- Untested doublet calls are missing in both checkpoint and CSV; older
  scAtelier checkpoints are corrected in memory without overwriting them.
  Run logs retain analysis warnings. Shared summaries report warning counts.
- PBMC reference output includes subtype maps, subgroup counts, rare-label
  and version notices, and a per-cell evidence table with score filtering.
  Expression overlays keep group labels and show the expression scale.
- Built-in gene sets now record filtering losses and unambiguous historical
  names for [ATP5F1A](https://www.ncbi.nlm.nih.gov/gene/498) and
  [ATP5F1B](https://www.ncbi.nlm.nih.gov/gene/506). This can change OxPhos
  scores; user GMT files do not use these substitutions.
- The PBMC validation driver emits barcode-sorted SHA-256 fingerprints for
  clusters, phases, broad and fine labels and MS4A1 positivity. Matching
  fingerprints establish reproducibility of those calls, not label accuracy.
- All three marker CSVs now break ties by feature ID, including the complete
  ranking. Compare by cluster and feature rather than row position.
- The GUI validation tool now records the ordered RNA count digest at load.
  Clustering exports distinguish input features, coordinates, graph topology,
  weights and cluster membership. See [validation scope](docs/ANNOTATION_RELIABILITY.md#cross-platform-check).
- QC reports distinguish low, high and non-finite values. Missing mitochondrial
  features are not evidence of zero mitochondrial expression.

- Marker and annotation results open as tables with full CSV export. The
  settings shortcut reveals the language selector, restart restores the
  project, and switching projects clears the previous log.
- Cell-cycle counts and analysis summaries use localized text. Archives
  list earlier analysis warnings separately from archive failures.
- Added a Linux build preflight for testers and compatibility with the
  newer Scanpy data accessors. macOS remains the desktop target.

- Cell-cycle scoring reports unknown phases and unavailable scores when markers
  are insufficient. Missing regression inputs stop the run before data changes.
- Gene-set results distinguish partial coverage from unscored sets. Exports
  name steps requiring review without flagging routine batch bypasses.
- Changing the interface language cannot restart the desktop during an operation.
- Keep provider credentials separate, confirm desktop searches before sending
  queries to PubMed, and omit assistant analysis text from export snapshots.
- Reserve new branch folders before copying. A failed branch creation cannot
  delete a pre-existing folder with the same identifier.

- Constrain the virtual knockout backend to the tested scTenifoldpy 0.2.0 API;
  later releases changed the fitted network in a regression fixture.

- Replacing an on-demand matrix clears previous computed metadata and reviewed
  names. Reference overlays are bound to the matrix file, not just its cell IDs.
- Saved projects retain a pre-filter checkpoint. Repeated QC and filtering start
  from that input; stale downstream fields are excluded from QC tables.
- QC refuses missing explicit grouping columns. Marker analysis respects the
  automatic gene cap even without HVG ranks. Small adjusted P values round-trip.
- Renaming a group invalidates dependent gene panels. Reference exports include
  sample annotations, both result tables and the summary; excluded model files
  are reported. The first export after recovery records the recovered attempt.
- Malformed run records are skipped with a diagnostic. Opening a project now
  distinguishes a missing manifest from a missing data file.

### Known limitations

The macOS constraints have an outstanding upstream Pillow advisory; see
[security notes](SECURITY.md). The upstream fix was not yet on PyPI at review.

Older projects cannot recover already discarded cells without a saved
pre-filter branch or original input. Unverified legacy reference overlays must
be recomputed. These changes do not repair previously generated exports.

Local ad hoc app builds have not passed the default Gatekeeper assessment.
No binary release is approved. See [release readiness](docs/RELEASE_READINESS.md).
