"""Validated sample manifests with explicit donor and capture identities."""

from pathlib import Path

import pandas as pd

REFERENCE_COLUMNS = ("reference_cell_type", "protein_class", "reference_label")


def cell_table_header(filename):
    """Check the original CSV header before duplicate names get automatic suffixes."""
    row = pd.read_csv(filename, header=None, nrows=1, dtype=str, keep_default_na=False).iloc[0]
    names = row.str.strip()
    if (len(names) < 2 or not names.equals(row) or names.duplicated().any()
            or names.iloc[1:].eq("").any()):
        raise ValueError("Expected one cell ID column and distinct named metadata columns.")
    if names.iloc[0] == "" and "Unnamed: 0" in names.values:
        raise ValueError("Ambiguous cell ID column.")
    return names.iloc[0] or "Unnamed: 0"


def missing_labels(values):
    """Keep placeholder strings from becoming artificial libraries or replicates."""
    return values.astype("string").fillna("").str.strip().str.casefold().isin(
        {"", "nan", "<na>", "none", "null", "n/a", "na", "unknown", "unassigned"}
    )


def read_sample_table(filename):
    path = Path(filename).resolve()
    table = pd.read_csv(path, dtype={"sample": str, "path": str, "group": str, "donor": str, "raw_data_path": str})
    missing = {"sample", "path", "group", "donor"} - set(table)
    if missing:
        raise ValueError("Sample table needs columns: sample, path, group, donor. Missing: " + ", ".join(sorted(missing)))
    if table.empty or table[["sample", "path", "group", "donor"]].isna().any().any():
        raise ValueError("Every sample row requires a capture name, data path, condition, and biological donor.")
    if any(table[column].str.strip().eq("").any() for column in ("sample", "path", "group", "donor")):
        raise ValueError("Sample names, paths, conditions, and donor IDs cannot be blank.")
    if missing_labels(table["donor"]).any() or missing_labels(table["sample"]).any():
        raise ValueError("Use known sample names and donor IDs, not missing-value placeholders.")
    if table["sample"].duplicated().any():
        raise ValueError("Sample/capture names must be unique. A donor may have several captures.")
    samples = []
    for _, row in table.iterrows():
        data = Path(str(row["path"]))
        if not data.is_absolute():
            data = path.parent / data
        if not data.exists():
            raise ValueError(f"Sample data path does not exist: {data}")
        metadata = {str(key): value for key, value in row.items() if key not in {"sample", "path", "raw_data_path"} and pd.notna(value)}
        sample = {"name": row["sample"], "data_path": str(data.resolve()), "group": row["group"], "metadata": metadata}
        if pd.notna(row.get("raw_data_path")):
            raw = Path(str(row["raw_data_path"]))
            sample["raw_data_path"] = str((raw if raw.is_absolute() else path.parent / raw).resolve())
        samples.append(sample)
    return samples


def apply_sample_defaults(data, sample, raw_path=""):
    """A capture description fills absent columns; it never erases cell labels."""
    values = dict(sample.get("metadata", {}))
    if sample.get("name"):
        values["sample"] = sample["name"]
        values.setdefault("group", sample.get("group", sample["name"]))
    for key in ("donor", "group"):
        if sample.get(key):
            values[key] = str(sample[key])
    if sample.get("raw_data_path") or raw_path:
        values["ambient_raw_path"] = sample.get("raw_data_path") or raw_path
    for key, value in values.items():
        if key not in data.obs:
            data.obs[key] = value


def apply_cell_metadata(data, filename):
    """Join reviewed per-cell metadata by exact cell ID; never by row position."""
    identifier = cell_table_header(filename)
    text_keys = (identifier, *REFERENCE_COLUMNS, "sample", "donor", "donor_id", "patient", "patient_id", "group")
    table = pd.read_csv(filename, dtype=dict.fromkeys(text_keys, str), keep_default_na=False).set_index(identifier)
    table = table.replace(r"^\s*$", pd.NA, regex=True)
    if not data.obs_names.is_unique or (table.index.str.strip() == "").any():
        raise ValueError("Cell IDs must be nonempty and unique in both the matrix and the metadata.")
    if not table.index.is_unique:
        raise ValueError("Cell metadata contains duplicate cell IDs.")
    missing = data.obs_names.difference(table.index)
    if len(missing):
        raise ValueError(f"Cell metadata is missing {len(missing)} input cells. Use the exact cell IDs, including sample prefixes.")
    aligned = table.reindex(data.obs_names)
    for column in aligned:
        # Filtered checkpoints can contain only missing tags. An object array
        # of missing values cannot be serialized as HDF5 strings.
        if column == "HTO_classification.global":
            data.obs[column] = pd.Categorical(aligned[column])
        else:
            data.obs[column] = aligned[column].to_numpy()
    return data
