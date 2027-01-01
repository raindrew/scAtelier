"""Small, non-identifying input facts used by import, preflight and local guidance."""

import re

import numpy as np
from scipy.sparse import issparse

from .i18n import t
from .samples import missing_labels


_SPECIES = {"human": "human", "homo sapiens": "human", "9606": "human",
            "mouse": "mouse", "mus musculus": "mouse", "10090": "mouse",
            "rat": "rat", "rattus norvegicus": "rat", "10116": "rat"}
_PREFIXES = {"ENSG": "human", "ENSMUSG": "mouse", "ENSRNOG": "rat"}


def _values(obs, columns):
    for key in columns:
        if key in obs:
            for value in obs[key].dropna().unique():
                yield str(value).strip().casefold()


def infer_species(data):
    """Never guess species from symbol capitalization or a study filename."""
    evidence = set()
    for label in _values(data.obs, ("species", "organism", "organism_ontology_term_id")):
        label = label.removeprefix("ncbitaxon:")
        if label in _SPECIES:
            evidence.add(_SPECIES[label])
        elif label not in {"", "na", "nan", "unknown", "n/a", "none", "not provided"}:
            evidence.add("other")
    for ids in (data.var_names, data.var.get("gene_ids", ())):
        for feature in ids:
            match = re.fullmatch(r"(ENSG|ENSMUSG|ENSRNOG)\d+(?:\.\d+)?", str(feature))
            if match:
                evidence.add(_PREFIXES[match[1]])
    return "mixed" if len(evidence) > 1 else next(iter(evidence), "unknown")


def _assay(obs):
    evidence = set()
    for value in _values(obs, ("assay", "technology", "protocol")):
        if re.search(r"smart[- ]?seq|strt|fluidigm|\bc1\b", value):
            evidence.add("plate")
        elif re.search(r"10x|indrop|drop-seq|chromium", value):
            evidence.add("droplet")
    return "mixed" if len(evidence) > 1 else next(iter(evidence), "unknown")


def _counts_preview(data):
    # Only flag observed violations. Full count validation still runs at QC.
    if getattr(data, "isbacked", False):
        return "on_demand"
    matrix = data.layers["counts"] if "counts" in data.layers else data.X
    if matrix is None:
        return "unavailable"
    values = matrix.data if issparse(matrix) else np.asarray(matrix)
    sample = values.flat[::max(1, (values.size + 8191) // 8192)]
    if not np.isfinite(sample).all() or (sample < 0).any() or not np.allclose(
            sample, np.rint(sample), rtol=0, atol=1e-6):
        return "non_counts"
    return "unchecked"


def input_profile(data):
    sample = data.obs.get("sample")
    return {"species": infer_species(data), "assay": _assay(data.obs),
            "counts": _counts_preview(data),
            "libraries": int(sample.nunique()) if sample is not None and not missing_labels(sample).any() else None}


def public_profile(profile):
    """Only categorical facts, even for projects created outside the app."""
    allowed = {
        "species": ("human", "mouse", "rat", "mixed", "other", "unknown"),
        "assay": ("droplet", "plate", "mixed", "unknown"),
        "counts": ("non_counts", "unavailable", "unchecked", "on_demand"),
    }
    if not isinstance(profile, dict):
        return {}
    return {k: profile[k] for k, choices in allowed.items()
            if isinstance(profile.get(k), str) and profile[k] in choices}


def profile_hint(profile):
    features = []
    species = profile.get("species")
    if species in {"human", "mouse", "rat"}:
        features.append(t(species))
    elif species == "mixed":
        features.append(t("Conflicting species evidence. Check metadata."))
    if profile.get("libraries"):
        features.append(t("Sample groups: {n}").format(n=profile["libraries"]))
    if profile.get("counts") in {"non_counts", "unavailable"}:
        features.append(t("QC needs raw counts in X or layers['counts']."))
    elif profile.get("assay") == "plate":
        features.append(t("Plate assay: review whether doublet filtering applies."))
    elif profile.get("assay") == "mixed":
        features.append(t("Mixed assays: review each library separately."))
    return " · ".join(features)


def reference_error(data, method):
    if method == "immune_transfer" and infer_species(data) != "human":
        return t("Confirm human species in the input before immune transfer.")
    if method in {"celltypist", "pbmc_reference", "rare_immune"} and infer_species(data) not in {"unknown", "human"}:
        return t("These reference models are human only. Check species or use marker scoring.")
    return ""
