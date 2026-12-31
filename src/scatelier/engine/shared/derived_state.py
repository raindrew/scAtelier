"""Discard invalidated analysis metadata, without touching external labels or files."""

from collections.abc import Mapping


ANNOTATION_OUTPUTS = frozenset({"s11_modules", "s12_subcluster", "s16_trajectory"})
ANNOTATION_INVALIDATIONS = "annotation_output_invalidations"


def apply_annotation_invalidations(data, plugin_data):
    """Replay metadata-only invalidations without rewriting an expression checkpoint."""
    pending = set(plugin_data.get(ANNOTATION_INVALIDATIONS, ())) & ANNOTATION_OUTPUTS
    return discard_derived_state(data, "interactive_annotation", pending)


def discard_derived_state(data, source, invalidated, previous_steps=()):
    """Return removed fields by reference so a failed commit can restore them.

    Integration and clustering share representation/graph keys. A batch rerun
    produces fresh preview coordinates, whereas upstream reruns invalidate them.
    Imported nonstandard embeddings and independently supplied labels are inputs.
    """
    removed = []
    if data is None or source == "s01_load":
        return removed

    def discard(slot, keys):
        container = getattr(data, slot)
        for key in keys:
            if key in container:
                value = container[key]
                del container[key]
                removed.append((slot, key, value))

    if "s03_doublets" in invalidated and "scatelier_doublets" in data.uns:
        discard("obs", ("doublet_score", "doublet_status", "predicted_doublet", "qc_pair_max",
                        "doublet_cross_score", "doublet_candidate", "doublet_priority", "scrublet_call",
                        "doublet_recovered", "doublet_watch", "doublet_sim_pct",
                        "doublet_coex_pct", "doublet_coex_call", "doublet_refit_min", "doublet_refit_call",
                        "doublet_mix_pct", "doublet_mix_call"))
        discard("uns", ("scatelier_doublets",))
    if "s04_filter" in invalidated:
        if "boundary_version" in data.uns.get("scatelier_filter", {}):
            discard("obs", ("boundary_retained", "boundary_removed", "boundary_score", "boundary_limit"))
        discard("uns", ("scatelier_filter",))
    if "s05_normalize" in invalidated and "scatelier_normalization" in data.uns:
        discard("layers", ("lognorm",))
        discard("var", ("highly_variable", "highly_variable_rank", "highly_variable_nbatches",
                        "dispersions", "dispersions_norm", "means", "variances", "variances_norm"))
        discard("uns", ("log1p", "hvg", "scatelier_normalization"))
    if "s07_batch" in invalidated:
        discard("obsm", ("X_pca", "X_pca_batch", "X_harmony"))
        discard("varm", ("PCs",))
        discard("uns", ("pca", "scatelier_batch"))
    if "s07_batch" in invalidated or ("s08_clustering" in invalidated and source != "s07_batch"):
        discard("obsm", ("X_umap", "X_tsne"))
        discard("obsp", ("connectivities", "distances", "scatelier_uncorrected_connectivities"))
        discard("uns", ("neighbors", "umap", "tsne"))
    elif source in {"s07_batch", "s08_clustering"}:
        # These modules replace UMAP, not an old tSNE visualization.
        discard("obsm", ("X_tsne",))
        discard("uns", ("tsne",))
    if "s08_clustering" in invalidated:
        discard("obs", ("leiden",))
        discard("uns", ("leiden", "leiden_colors"))
    if "s06_cell_cycle" in invalidated:
        discard("layers", ("regressed",))
        if "scatelier_cell_cycle_resource" in data.uns or "s06_cell_cycle" in previous_steps:
            discard("obs", ("S_score", "G2M_score", "phase"))
            discard("uns", ("scatelier_cell_cycle_resource", "phase_colors"))
    if "s09_markers" in invalidated:
        discard("uns", ("rank_genes_groups", "scatelier_marker_basis", "scatelier_marker_top", "scatelier_marker_settings"))
    if "s10_annotation" in invalidated:
        if "scatelier_annotation" in data.uns or "s10_annotation" in previous_steps:
            from scatelier.engine.shared.reference_labels import EVIDENCE_COLUMNS
            columns = ("cell_type", "celltype_curated", *EVIDENCE_COLUMNS)
            discard("obs", columns)
            discard("uns", (*[key + "_colors" for key in columns], "scatelier_annotation"))
        if "scatelier_interactive_annotation" in data.uns:
            discard("obs", ("scatelier_cell_type",))
            discard("uns", ("scatelier_interactive_annotation", "scatelier_cell_type_colors"))
    if "s11_modules" in invalidated:
        info = data.uns.get("scatelier_module_scoring", {})
        if isinstance(info, Mapping):
            columns = info.get("score_columns", ())
            columns = columns.values() if isinstance(columns, Mapping) else columns
            discard("obs", tuple(columns))
        discard("uns", ("scatelier_module_scoring",))
    if "s12_subcluster" in invalidated:
        records = data.uns.get("scatelier_subclusters", {})
        if isinstance(records, Mapping):
            for key, record in records.items():
                if not str(key).startswith("leiden_sub_") or not isinstance(record, Mapping):
                    continue
                columns = (key, key.replace("leiden", "subtype"), "scatelier_cell_type__" + key)
                discard("obs", columns)
                discard("obsm", (record.get("embedding_key", "X_umap_" + key),))
                discard("uns", ("scatelier_interactive_annotation__" + key, *[col + "_colors" for col in columns]))
            if records:
                discard("obs", ("cell_type_fine",))
                discard("uns", ("cell_type_fine_colors",))
        discard("uns", ("scatelier_subclusters",))
    if "s16_trajectory" in invalidated:
        info = data.uns.get("trajectory", {})
        if "s16_trajectory" in previous_steps or isinstance(info, Mapping) and "provenance_json" in info:
            discard("obs", ("dpt_pseudotime",))
            discard("obsm", ("X_trajectory_diffmap",))
            discard("uns", ("trajectory", "trajectory_paga"))
    return removed


def restore_derived_state(data, removed):
    for slot, key, value in reversed(removed):
        getattr(data, slot)[key] = value
