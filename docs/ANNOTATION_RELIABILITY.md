# Annotation Identity And Marker Evidence

Date: 2026-11-03. Local beta development; no publication, remote repository or signed build.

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
  filtered results, and `top_markers.csv` the per-group shortlist.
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

Marker ranking and cluster-label review are exploratory. Comparisons with the same backend are not independent estimates of annotation accuracy. See [public PBMC workflow checks](PROJECT_USERFLOW_VALIDATION.md).
