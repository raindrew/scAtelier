# Subcluster Analysis And Review

Date: 2026-11-04. Local beta development only; no publication or distribution build.

## Fixed Workflow

The old subset pipeline did not compute UMAP, but attempted to plot it and could
report success after every lineage failed. It did not persist local cluster IDs or
coordinates on the project dataset, and the subset page opened the global annotation
view. Broad substring matching could also match `SC` inside unrelated labels.

The existing page now selects an actual label column and population. Exact labels
take precedence over legacy SC/T_cell/Myeloid presets; no substring matching or
silent broad re-annotation occurs. Explicit marker rescoring remains advanced and
does not replace the original broad label column. Existing metadata labels can be
used without pretending an automated annotation step has run.

The subset pipeline uses Scanpy throughout: normalize counts once, select subset
HVGs, scale only that HVG working matrix, fit PCA, explicitly use that PCA for the
neighbor graph, then compute Leiden and a fresh UMAP. Nonnegative lognorm/raw input
is not logged twice. Scaled residuals, noninteger counts, zero-expression cells and
unusable PCA variation fail explicitly. Fewer than 30 matched cells are skipped;
all failures are a failed step, not a successful empty analysis.
Each attempt uses a distinct run output folder so a failed rerun cannot overwrite
figures/tables referenced by a previously saved project or branch.

Marker inference calls the existing S09 implementation on the subset's unscaled
expression and selected HVG universe. Full rankings, filtered markers, gene coverage,
candidate subtype scores, assignments, coordinates and settings are registered as
output files. Candidate signatures are exploratory, not validated identities or
probabilities; unknown/unsupported types remain explicit. Cell-level signature
scoring now resolves unambiguous symbols using the shared gene-set matcher and
densifies only marker columns, not a full transcriptome.

Unchanged parent expression/count/raw matrices are shared while mutable metadata is
copied. The global embedding, global clusters and broad label columns are preserved.
Subset IDs, aligned subset coordinates (NaN outside the population), marker shortlist
and grouping identity persist in the analysis checkpoint. This is not full persistence
of the temporary subset PCA/graph or a separate exported subset AnnData object.

## Interactive Review

The subset page's existing interactive annotation opens the selected population's
own UMAP and local clusters. The Population selector is reused; there is no new sidebar
page. It refuses unanalyzed or stale selections. Gene highlights are checked against
exact source cell IDs; the marker panel uses only that subset's current saved evidence.

Reviewed subset names have their own `scatelier_cell_type__leiden_sub_...` column and
provenance. They cannot overwrite broad reviewed names, automated labels or candidate
subtype labels. Missing/outside cells remain explicit. Saving names is metadata-only,
refuses changed memberships, rolls back errors and restores across reopening. Naming
a subset does not invalidate its own completed calculation.

Each new successful S12 run replaces the prior stored S12 subset result set, clearing
its owned columns/coordinates. It is not incremental accumulation of independent
subset analyses. Scripts can request several populations in one run; use a saved
analysis branch to retain an alternative run. Partial success is a warning with the
failed populations recorded. Previous disk outputs may remain but are not registered
as the new run's results. No completed result is claimed when every population fails.

The GUI keeps two basic selectors, with algorithm parameters collapsed into Advanced
Options. Basic explanations remain in tooltips and the bilingual guide instead of
repeating below both selectors and hiding the second one. The subset preview and
interactive entry are kept visible at compact desktop sizes. The duplicate framed
annotation explanation was replaced by its existing action on a compact row; the
page scrolls only when its content cannot fit, such as with the guide expanded.

## Scope And Sources

This is within-population exploratory clustering, not batch correction, integration,
donor-level testing, lineage tracing, automatic discovery of verified new cell types,
or independent replication of a paper. Batch effects can reappear in subset analyses;
inspect sample composition before giving clusters biological identities. There is no
claim that a fixed resolution or HVG count is optimal for every dataset.

Core API contracts are checked against the installed Scanpy and the official
[PCA documentation](https://scanpy.readthedocs.io/en/1.9.x/generated/scanpy.tl.pca.html),
[neighbor representation documentation](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.neighbors.html)
and [UMAP documentation](https://scanpy.readthedocs.io/en/latest/api/generated/scanpy.tl.umap.html).
The implementation uses the locally tested 1.x API; this is not Scanpy 2.x migration
validation. Parameter ranges in the guide are exploratory starting points, not
clinical or universal statistical guarantees.

## Interpretation And Checks

A subset embedding and labels apply to the selected cells only. Reassess them against multiple markers before interpreting them. See [derived output invalidation](ANNOTATION_OUTPUT_RELIABILITY.md).
