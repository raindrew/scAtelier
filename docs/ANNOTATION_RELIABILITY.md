# Annotation Identity And Marker Evidence

Research beta. Not a signed application or a validated cell atlas.

## Cluster marker support

Built-in cluster scoring requires at least two distinct resolved markers per
candidate, each detected in at least 5% of the cluster. This is a conservative
exploratory heuristic, not an accuracy guarantee. Custom panels still allow
one marker. No eligible label, a tie or a nonpositive default score yields
`Unknown`. Raw scores remain in `cluster_marker_scores.csv`; check
`eligible` in the support table and `raw_top_label` in the labels table.
An unsupported raw winner cannot promote the replacement to high confidence.
This does not change reference-model predictions or per-cell scoring.

## Problems Fixed

Interactive names used to be stored only as `cluster_id -> name`. Reusing cluster
numbers after a new Leiden run could silently attach those names to different
cells. In-memory project reopening also did not restore the sidecar names as
reliably as on-demand reopening. A failed name save could leave the visible result
and in-memory labels changed even though no project update was committed.

Marker testing on a feature subset could leave the new ranking only in the temporary
AnnData and expose an older ranking on the full object. The previous filtered table
did not actually apply an adjusted-p-value cutoff despite calling the results
significant. Disabling positive-only still removed negative logFC markers.

## Reviewed Names

Each saved grouping now has a versioned SHA-256 identity over exact cell IDs and
their cluster assignments, sorted by cell ID. Reordering rows does not change the
identity; changing a cell ID, group or membership does. Fingerprinting reads metadata
only and serializes bounded blocks, not expression matrices.

Names are reapplied only to a matching grouping, including on ordinary in-memory
project reopening. Unnamed cells are `Unknown`, not numeric cluster IDs represented
as biological identities. Names live separately in `scatelier_cell_type`; this does not
replace the independent automated `cell_type` column or validate cell-type accuracy.
Downstream comparisons must use the intended cell-type column and account for
incomplete review.

Older names without a grouping identity are preserved in project metadata but not
automatically applied. The annotation view explains that review is needed and offers
the prior names as typing completions. A successful new review records previous names
and the prior status in the project history. This is annotation metadata history,
not complete immutable dataset/run history or unrestricted undo.

Saving a name validates the currently open dataset and grouping, then commits the
sidecar state. Errors restore labels, provenance and completion state; the interface
does not emit a successful assignment. Existing stale-window protection applies.
No new matrix checkpoint is created by naming. Derived analysis status is conservatively
invalidated when reviewed names change. The original graph and automated labels are
not recomputed or replaced by this operation.

The annotation window is modal to its parent and cannot open during active analysis.
Old views also validate their grouping before saving/exporting. Long marker evidence
scrolls only within the right-hand panel when needed; the embedding remains visible.
No sidebar page or extra analysis mode was added.

## Marker Contract

The actual [Scanpy rank_genes_groups API](https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.rank_genes_groups.html)
is used with Wilcoxon, tie correction, one-group-versus-rest comparisons, `use_raw=False`
and Benjamini-Hochberg correction. Log-normalized expression is preferred. The default
large-data feature restriction remains explicit: adjusted p-values cover only the
tested HVG/candidate universe, not the full transcriptome.

- `padj_threshold` defaults to 0.05 and is an advanced setting.
- Retained markers satisfy the adjusted-p-value, expression-fraction and logFC
  thresholds. Positive-only uses signed positive logFC; disabling it uses absolute
  logFC and retains both directions.
- The thin working object contains one selected expression matrix and no `.raw` or
  unused count layers. Sparse duplicate entries and explicit zeros are normalized on
  the working copy; input values are not modified.
- The ranking, filtered top table, settings and exact grouping identity are saved
  back to the project, including when only a feature subset was tested.
- The marker panel shows only a matching, completed result and labels adjusted
  p-values as `padj`. It does not silently recompute whole-matrix markers on a click.
- A one-cluster rerun clears prior rankings and replaces all owned marker tables and
  provenance with an explicit untestable result, rather than leaving old CSV evidence.
- `ranked_markers.csv` retains the complete tested ranking, `all_markers.csv` the
  filtered results, and `top_markers.csv` the per-group shortlist. The two score
  tables sort within group by descending score (absolute for two-sided ranking);
  all three CSVs break ties by ascending feature ID. Compare by group and feature ID.
  `marker_provenance.json` records the grouping identity, tested gene identity/count,
  backend version, expression layer, method, correction and thresholds.

These are exploratory cluster markers. Small cell-level p-values are not donor-level
condition effects or evidence that a reviewed name is correct. Condition inference
still requires an appropriate replicated study design.

## Browser Guards

Ambiguous gene-symbol aliases no longer select the first matching feature. Exact
feature IDs remain searchable; unresolved symbols ask for a feature ID. A completed
older gene request cannot overwrite the status of a subsequent invalid search.
Current marker display names are escaped before rich-text display.

## Interpretation And Checks

Assess retention by sample and, when independent labels exist, by cell type.
`qc_adaptive_only` marks cells passing fixed limits but failing adaptive QC,
before doublet removal. Check `below_lower`, `above_upper` and `nonfinite` in
`qc_thresholds.csv` per sample and metric before changing cutoffs. One cell can
fail several metrics. Ignore rows marked unavailable: an unavailable mitochondrial
fraction is missing, not zero.
Report accuracy on retained labeled cells separately from correct calls per original
labeled cell. Atypical pairs are a review aid, not a comprehensive error detector.
The PBMC reference keeps B-cell lineage separate from B cells, including in marrow.
Do not merge these labels after viewing benchmark results to improve a primary score.

In-memory clustering fits uncorrected PCA on selected features in float64. Where
the current expression matches the saved count normalization, the input is rebuilt
from full-library totals to reduce rounding sensitivity. Regressed values, external
expression, Harmony coordinates and BBKNN graphs are not replaced by raw counts.
New S08 graphs use one search job and exact Euclidean neighbors through 20,000
cells; above that Scanpy selects the scalable backend. Backed reference projection
is a different workflow. A change in precision or neighbor method can change clusters
and markers, so retain the old branch and review downstream results after rerunning.

Compare `clustering_provenance.json` in the portable export: first check ordered
cell and feature digests, then coordinates, edge topology, weights and partition.
The partition digest ignores cluster numbering but requires the same cell order.
Coordinate signs or rounding may differ without changing memberships. Compare
aligned partitions by cell ID separately from cell-type predictions. Fixed seeds
and scoped worker counts do not guarantee identical clusters across platforms.

## Cross-platform check

On the recorded Apple Silicon and Linux x86_64 runs (content baseline
`62d724b2`), the two Hao RNA libraries (L1 and E2L1, each with adaptive
and fixed QC) and a 10x Next GEM PBMC fixed-QC control had identical ordered
RNA inputs, selected feature IDs, graph topology and Leiden labels. All five
adjusted Rand indices were 1.0. The 53,716 retained rows include repeated
QC arms. The exact PCA coordinate and edge-weight digests differed; numerical
error for those arrays cannot be inferred from hashes. This is an endpoint
regression check, not a guarantee of bitwise identity or biological validity.

Against the ADTnorm protein-gating reference, averaging over the eight Hao
day-zero donors, adaptive versus fixed QC gave 96.51% versus 96.20% correct
among retained labeled cells, but 93.99% versus 95.99% per original labeled
cell. The pooled dendritic-cell recall after adaptive QC was 120/172.
Inspect both lower and upper thresholds before changing them. The grouping
was five broad classes, not subtype validation; later visits were not counted
as additional donors. The model training and runtime library versions differ.
These observations do not validate use in a new tissue or a clinical setting.

Marker ranking and cluster-label review are exploratory. Comparisons with the same backend are not independent estimates of annotation accuracy. See [public PBMC workflow checks](PROJECT_USERFLOW_VALIDATION.md).
