# Virtual Knockout Reliability

## Scope

scAtelier uses the installed Python scTenifold backend, not an in-house network
algorithm and not the newer R scTenifoldKnk 2.0 methods. This is a local beta;
no repository, package or release is published by this work.

- Input: a reviewed population and raw nonnegative integer counts, preferring
  `layers/counts`. A log-transformed/scaled X is not silently accepted; `.raw`
  never reintroduces removed features. The tool is explicitly targeted, not
  included in an unattended default CLI pipeline without candidate genes.
- Targets: exact feature IDs take priority; symbols match only unambiguously
  through existing feature annotations. Missing/ambiguous targets fail before
  computation rather than silently shrinking a requested experiment.
- Sampling precedes matrix extraction. Within the actual sample, rank genes
  using library-normalized log1p variance, force targets into the panel, but send
  original counts to scTenifold. Zero/constant targets and undersized inputs fail.
- Default 500 genes and 500 cells; limits 20-1500 genes and 20-5000 cells.
  Network memory grows quadratically. These are resource limits, not evidence
  that a small panel recapitulates a whole-transcriptome network.
- Fit QC/network/tensor once, then reset the WT tensor and remove the outgoing
  edges of one target per experiment. Multiple names mean independent KOs,
  not simultaneous multi-gene deletion. A target with no outgoing edges fails
  explicitly rather than returning a fabricated perturbation.
- Backend FC is an unsigned network-distance ratio, not expression fold change.
  Do not call positive/negative Z scores expression up/down. Statistical scoring
  uses backend `n_ko_genes=1`; save exact effective settings. Backend adjusted
  P values are per-KO, not a joint correction across all requested targets.
- Plots, selected tables, summary counts and overlap apply the same adjusted-P
  and network-ratio criteria and exclude the corresponding KO target. FDR=0
  is preserved in data; the plot explicitly caps -log10(FDR) at 16 for display.
  Raw P values are never substituted for FDR, nor guessed to be -log10 values.
- Each target has its own success/failure reason. Zero selected genes is a valid
  completed experiment. All targets failing is failed, not an empty success.

## Persistence And Interface

Every run has a distinct directory below `outputs/18-scTenifoldKnk/`. Save the
count panel, selected cell/feature IDs, alias mapping, WT tensor, actual manifold
coordinates, full/selected score tables, plots, target statuses, backend version,
settings and file checksums in `provenance.json`. The analysis does not modify
AnnData and does not write another full expression checkpoint.

The basic bilingual page contains annotation, population, targets and FDR.
Network size/cell cap/seed/ratio are collapsed. Metadata choices are click-only;
one result menu switches target/overlap figures without rerunning analysis.
No extra navigation page was added. Project switches clear the old figure menu.

## Reproducibility Boundary

The installed scTenifoldpy 0.2.0 uses seeded sampling/network/tensor steps but
its manifold function does not forward an eigensolver seed/start vector. A full
refit is therefore not promised to reproduce bit-identical scores. Save actual
coordinates for exact numerical replay of differential-regulation scores.
Reusing a WT network is valid for separate target-edge removals, not biological
independence or a substitute for biological replicates.

## Interpretation And Checks

Check the fitted network, seed, feature subset, sampling and omitted cells before interpreting any rank. A computational perturbation is not an experimental observation.

## Primary References

- [Python workflow API](https://sctenifoldpy.readthedocs.io/en/stable/api/workflows.html)
- [Python pipeline steps](https://github.com/qwerty239qwe/scTenifoldpy/blob/master/docs/pipeline-steps.md)
- [Python output contract](https://sctenifoldpy.readthedocs.io/en/latest/workflow-output.html)
- [R scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk)

Upstream code/API inspection informed the wrapper changes; no new R 2.0 method,
whole-transcriptome benchmark or experimentally validated effect is claimed.
