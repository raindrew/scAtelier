# Trajectory Analysis And Evidence

Date: 2026-11-04. Local beta development only; no publication or signed build.

## Corrected Behavior

The former trajectory implementation could silently analyze all cells when a
requested annotation column was absent, reuse a sliced global neighbor graph,
infer a root from the sign of a diffusion coordinate, and make DPT depend on
successful PAGA/UMAP plotting. Trend selection could densify the transcriptome,
read scaled expression, truncate the requested number to 20 and plot against
cell rank instead of actual pseudotime. Fixed output names overwrote prior runs.

The existing module now validates the annotation column, exact selected labels
and an explicit DPT root before building a new graph on the selected cells.
Imported annotations can be used without falsely claiming automated annotation
has run. DPT does not require PAGA or UMAP. PAGA is a separate undirected graph
abstraction with an explicit grouping column; it does not create pseudotime.

The default representation priority is saved Harmony, batch PCA, then PCA. If
none exists, the module normalizes counts once (or preserves lognorm), selects
up to 2,000 subset HVGs, scales only that working matrix and fits PCA. Saved
representations are reused, not refit or described as subset-trained PCA. The
selected-cell graph is always rebuilt, with effective PC/neighbor counts and seed
recorded. UMAP/tSNE display coordinates cannot serve as trajectory inputs. This
does not preserve BBKNN's balanced graph edges or perform new batch correction;
that limitation is explicit. Only in-memory analysis is supported, not a new
million-cell trajectory or backed-mode preprocessing capability.

## Roots And Disconnected Cells

DPT requires a user-selected root group or exact root cell ID. There is no
automatically guessed biological origin. Within an explicitly selected group,
the default representative is the cell nearest the group's centroid in the
effective representation, with a cell-ID tie break. This transparent operational
rule is not evidence of an early state; the exact ID and rule are saved. An
explicit ID must belong to the chosen population and root group when specified.
Plausible experimental/biological support for the root remains the user's job.
An optional advanced root-group column allows selecting a subcluster as the root
while retaining a broader lineage as the analysis population. The basic root
selector updates to those states within the chosen population; the root-label
column and membership fingerprint are recorded separately.

Connected components are computed from the rebuilt graph. Diffusion mapping and
DPT operate only on the root's component; removing other components cannot remove
any edges to that component because no such edges exist. At least ten root-connected
cells are required. Other selected cells remain in the membership/coverage table
but have missing pseudotime, not infinity or an artificial order. Cells outside
the selected population also have missing values. The first plot is explicitly a
diffusion view of reachable cells, not a UMAP or a picture of all selected cells.

DPT uses Scanpy diffusion mapping and `dpt(n_branchings=0)` with bounded effective
component counts and fixed seed. It is a root-distance description of the graph,
not elapsed time, lineage tracing, a causal direction, RNA velocity, branch-fate
probabilities, donor-level inference or proof of differentiation. Results can
depend materially on the representation, selected cells, graph and root. The
minimum cell count is a software guard, not a sample-size adequacy claim.

PAGA exports group counts and the full connectivity matrix in category order.
Its weights summarize connectivity confidence, not p-values. A graph with weak
or missing edges is not evidence of differentiation. No transitions or directed
edges are inferred here.

## Trends And Storage

Trends prefer unscaled `lognorm`, otherwise normalized counts, otherwise finite
nonnegative X. Negative residuals are refused for trends, with an explicit warning
rather than a fabricated expression curve. Variance is computed sparsely, genes
are ranked on reachable cells, and only the requested gene columns are densified.
All requested available variable genes are saved, in pages of twelve. The x-axis
is actual pseudotime. The rolling mean is a descriptive visualization, not a fitted
gene-dynamics model, confidence interval or significance test. Gene IDs remain
unique; symbols are displayed when present, never used to merge test statistics.
Set trend count to zero to skip this expression work.

Each run has a distinct output directory. It registers selected IDs/labels, component
and reachability status, effective representation, sparse neighbor graphs,
diffusion coordinates or PAGA adjacency, root, settings/version, file hashes and
optional trend expression/genes. The project checkpoint stores aligned local
pseudotime/diffusion coordinates or a separately named `trajectory_paga` result.
Global expression/counts/raw, labels, graphs and embeddings are preserved. Work
matrices have no redundant expression layers. Mutable result metadata is copied;
unchanged parent expression matrices are shared during computation.

A successful new S16 run replaces the previous S16-owned metadata. Switching to
PAGA clears old S16 pseudotime rather than displaying it as a PAGA result. Use
analysis branches for alternative roots/lineages. Distinct output directories
protect old disk results on a failed rerun, but are not an all-file transaction
or unlimited per-step undo. Project checkpoint persistence follows the existing
commit machinery.

## Minimal Interface

The existing page uses actual label/population selectors. DPT shows a root
selector; PAGA instead shows its grouping column. Irrelevant parameters are
hidden. Precise root ID, representation, PCs, neighbors, seed and trend count
remain in Advanced Options. Selection controls retain the existing mouse-wheel
guard. Bilingual tooltips and Guide describe meanings and limitations without
adding navigation pages. Vertical scrolling is conditional on available space.

## Interpretation And Checks

A graph and a choice of root do not establish direction of differentiation. Technical tests cover state and display; see [public workflow checks](ANNOTATION_OUTPUT_RELIABILITY.md).

## Primary References

- [Scanpy DPT implementation and method contract](https://github.com/scverse/scanpy/blob/1.11.5/src/scanpy/tools/_dpt.py)
- [Scanpy PAGA documentation](https://scanpy.readthedocs.io/en/1.11.x/generated/scanpy.tl.paga.html)

These inform API/input handling, not a claim of Scanpy 2.x migration, full
trajectory-method coverage, statistically validated gene dynamics or clinical use.
