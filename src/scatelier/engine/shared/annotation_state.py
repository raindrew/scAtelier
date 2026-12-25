"""Bind reviewed cluster names and saved markers to exact cell memberships."""

import hashlib
import json

import numpy as np


ANNOTATION_COLUMN = "scatelier_cell_type"
LEGACY_ANNOTATION_COLUMN = "pseudoloupe_anno"
ANNOTATION_UNS = "scatelier_interactive_annotation"


def annotation_column(key):
    return ANNOTATION_COLUMN + "__" + key if str(key).startswith("leiden_sub_") else ANNOTATION_COLUMN


def annotation_uns(key):
    return ANNOTATION_UNS + "__" + key if str(key).startswith("leiden_sub_") else ANNOTATION_UNS


def migrate_annotation_columns(data):
    """Rename historical reserved columns in memory; never overwrite newer labels."""
    changes = []
    for old in list(data.obs.columns):
        if old != LEGACY_ANNOTATION_COLUMN and not str(old).startswith(LEGACY_ANNOTATION_COLUMN + "__"):
            continue
        target = ANNOTATION_COLUMN + str(old)[len(LEGACY_ANNOTATION_COLUMN):]
        if target not in data.obs:
            data.obs.rename(columns={old: target}, inplace=True)
            changes.append({"from": old, "to": target, "action": "renamed"})
        elif data.obs[old].astype("string").equals(data.obs[target].astype("string")):
            data.obs.drop(columns=[old], inplace=True)
            changes.append({"from": old, "to": target, "action": "identical_duplicate_removed"})
        else:
            backup = "scatelier_legacy_cell_type" + str(old)[len(LEGACY_ANNOTATION_COLUMN):]
            while backup in data.obs:
                backup += "_preserved"
            data.obs.rename(columns={old: backup}, inplace=True)
            changes.append({"from": old, "to": backup, "action": "conflict_preserved"})
    if changes:
        data.uns.setdefault("scatelier_schema_migrations", {})["annotation_columns_v2"] = {
            str(index): item for index, item in enumerate(changes)
        }
    return changes


def migrate_annotation_parameters(params):
    """Translate saved column selectors, not user labels, scripts or free text."""
    fields = {"annotation_col", "celltype_col", "cell_type_col", "groupby", "paga_groups", "color_by"}
    for key, value in params.items():
        if isinstance(value, dict):
            migrate_annotation_parameters(value)
        elif key in fields and isinstance(value, str) and (
            value == LEGACY_ANNOTATION_COLUMN or value.startswith(LEGACY_ANNOTATION_COLUMN + "__")
        ):
            params[key] = ANNOTATION_COLUMN + value[len(LEGACY_ANNOTATION_COLUMN):]


def cluster_basis(data, key):
    """Versioned, order-independent metadata fingerprint; never reads expression."""
    if key not in data.obs or not data.obs.index.is_unique:
        raise ValueError("Annotation requires an existing cluster column and unique cell IDs.")
    cells = data.obs_names.astype(str).to_numpy()
    labels = data.obs[key].astype("string").fillna("").to_numpy(dtype=str)
    order = np.argsort(cells, kind="stable")
    digest = hashlib.sha256()
    digest.update(b"scatelier-cluster-membership-v1\n")
    for start in range(0, len(order), 8192):
        indices = order[start:start + 8192]
        records = list(zip(cells[indices].tolist(), labels[indices].tolist()))
        digest.update(json.dumps(records, ensure_ascii=True, separators=(",", ":")).encode("ascii"))
    return {"version": 1, "cluster_key": str(key), "cells": len(cells), "sha256": digest.hexdigest()}


def annotation_names(data, plugin_data, key, current_basis=None):
    names = plugin_data.get("interactive_annotations", {}).get(key, {})
    if not names:
        return {}, "absent"
    basis = plugin_data.get("interactive_annotation_bases", {}).get(key)
    if basis is None:
        return {}, "unverified"
    if basis != (current_basis or cluster_basis(data, key)):
        return {}, "outdated"
    if not isinstance(names, dict) or not all(isinstance(name, str) and name.strip() for name in names.values()):
        return {}, "unverified"
    return {str(label): name for label, name in names.items()}, "current"


def apply_annotation_names(data, names, basis):
    labels = data.obs[basis["cluster_key"]].astype("string")
    key = basis["cluster_key"]
    values = labels.map(names).fillna("Unknown").astype(object)
    if str(key).startswith("leiden_sub_"):
        values.loc[labels.isna()] = "Not_in_population"
    data.obs[annotation_column(key)] = values
    data.uns[annotation_uns(key)] = {"basis": basis, "names": dict(names), "unreviewed_label": "Unknown"}


def restore_interactive_annotations(data, plugin_data):
    """Reapply only verified mappings; retain unverified names in project metadata."""
    migrate_annotation_columns(data)
    saved = plugin_data.get("interactive_annotations", {})
    if not saved:
        return "absent"
    if not isinstance(saved, dict):
        return "unverified"
    sub_status = []
    for sub_key in saved:
        if not str(sub_key).startswith("leiden_sub_"):
            continue
        names, status = annotation_names(data, plugin_data, sub_key) if sub_key in data.obs else ({}, "outdated")
        sub_status.append(status)
        if status == "current":
            apply_annotation_names(data, names, cluster_basis(data, sub_key))
        else:
            data.obs.drop(columns=annotation_column(sub_key), inplace=True, errors="ignore")
            data.uns.pop(annotation_uns(sub_key), None)
    key = plugin_data.get("interactive_annotation_key")
    if key is None and len(saved) == 1:
        key = next(iter(saved))
    if key is None or str(key).startswith("leiden_sub_"):
        return "outdated" if "outdated" in sub_status else "unverified" if "unverified" in sub_status else "current" if sub_status else "absent"
    status = "unverified"
    if key in data.obs:
        basis = cluster_basis(data, key)
        names, status = annotation_names(data, plugin_data, key, basis)
        if status == "current":
            apply_annotation_names(data, names, basis)
            return "outdated" if "outdated" in sub_status else "unverified" if "unverified" in sub_status else status
    if ANNOTATION_COLUMN in data.obs:
        del data.obs[ANNOTATION_COLUMN]
    data.uns.pop(ANNOTATION_UNS, None)
    return status


def markers_are_current(data, key):
    basis = data.uns.get("scatelier_marker_basis")
    if not basis or "rank_genes_groups" not in data.uns:
        return False
    try:
        return basis == cluster_basis(data, key)
    except ValueError:
        return False
