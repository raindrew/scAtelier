# Differential Expression To Enrichment

Date: 2026-11-04. Local beta work only; no publication or distribution build.

## Current Inputs, Not Old Folders

DEG attempts now create separate `13-deg/run-<id>/` directories. Each successful
gene comparison registers its exact CSV, SHA256, parameters, contrast direction,
study-design evidence and warnings in a comparison manifest. The saved branch
binds that manifest by digest. Pseudobulk counts, replicate metadata and design
matrices are registered alongside the result rather than left as hidden files.
Comparison filenames include a short hash to prevent punctuation/truncation
collisions. Wilcoxon copies only its selected expression matrix, not raw plus
every layer, and backend failures are no longer swallowed as empty results.

GSEA uses only the current saved branch's registered inputs. It does not glob
`deg_*.csv` from old folders. Failed/running attempts, uncommitted replacements,
changed files/manifests and cell-proportion results cannot enter enrichment.
Inputs and saved project state are checked again after computation. Older
projects may use explicitly registered tables, with a warning that the original
run's hashes are unavailable; a directory with unregistered CSVs is not sufficient.
Moving a whole project or copying an analysis branch retains the input binding.

The active comparison pointer is atomically replaced under a short file lock.
An older worker cannot replace a newer comparison's pointer. This protects input
selection, not a transaction across every third-party output file or in-memory
matrix. Aborted attempt directories can remain on disk but are not silently used.

## Ranking And Gene Sets

The default ranking is the signed DEG statistic (for example, the DESeq2 Wald
statistic). Explicit log2 fold change is available; legacy `FC` requests mean the
signed log-fold column, never an ambiguous raw ratio or an invented p-value score.
Positive scores favor DEG Set1; negative scores favor Set2.

The identifier column is chosen by actual collection overlap between feature IDs
and available symbols. Exact-ID ties favor the original ID column. This is not
ortholog mapping, species conversion or full identifier annotation. The audit
excludes missing/nonfinite scores, missing identifiers, all rows sharing a chosen
identifier, and untestable raw p-values when that column is present. Test statistics
are never averaged. An unavailable adjusted p-value alone does not remove a valid
raw-tested gene, and the ranking is not limited to significantly differential genes.

Equal scores are ordered by identifier, without jitter, and GSEApy is told not to
sort them again (`ascending=None`). Deterministic tie order is not extra biological
evidence; the tied-row count is reported. Gene-set matching is exact or unambiguous
case-insensitive matching. Coverage records actual overlap and exclusion reasons;
the requested minimum/maximum are never lowered to force a result. A set equal to
the entire ranked universe is excluded.

Six fixed built-in signatures are explicitly illustrative, not a complete pathway
database and not definitions synthesized from the most highly ranked genes. A
user-supplied GMT should match the organism and identifier convention. The GMT
reader accepts up to 64 MiB and 50,000 sets for GSEA; module-scoring limits remain
unchanged. Database licensing remains the user's responsibility.

Each GSEA attempt saves the original collection, matched gene sets, full ranking,
per-row ranking audit, per-set coverage, full and filtered results, effective
backend options/version, input hashes and run-level outcomes. Random seed, size
bounds and permutation count are recorded. Plots show strongest absolute NES in
both directions. Empirical FDR zero stays zero in the original table and has an
explicit flag in the filtered table; its logarithm is not replaced by a fabricated
large value. Plot color is capped at `-log10(1/(permutations+1))` for display only,
not an adjusted FDR estimate or a confidence bound.

## Honest Status And Minimal UI

Zero terms passing the chosen FDR after a completed computation is a valid null
result. Failure of every comparison is a failed step, not evidence that no pathways
are enriched. Partial success reports failed comparisons. Upstream DEG warnings,
including limited biological replication, remain visible in the enrichment result.

The existing page keeps GMT and FDR as its basic controls, adds a file picker, and
leaves ranking/size/permutation/seed settings in the collapsed Advanced section.
The bilingual guide explains the method and parameter ranges. The page scrolls
only when needed and reserves room for its result preview. No navigation module
was added. Backed/read-only projects can run this file-based step without reading
expression or saving a new matrix checkpoint; DEG prerequisites still apply.

## Interpretation And Checks

Use the actual ranked universe and gene-set version to interpret enrichment. Gene sets, private contrasts and study outputs are not provided with this repository.

## Primary References

- [GSEA user guide](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/)
- [GSEA RNA-seq guidance](https://docs.gsea-msigdb.org/GSEA/GSEA_and_RNA-Seq/)
- [GSEApy prerank examples](https://gseapy.readthedocs.io/en/latest/gseapy_example.html)
- [GSEApy implementation](https://gseapy.readthedocs.io/en/latest/_modules/gseapy/gsea.html)

These references inform input and API handling. This is not a claim of complete
GSEA desktop equivalence, donor-label permutation or clinical validation.
