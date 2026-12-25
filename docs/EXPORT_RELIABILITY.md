# Branch-Specific Results Export

Date: 2026-11-04. Local development only; no remote repository, package publication,
signing or distribution build was performed.

## Behavior

Export remains one Run action on the existing page. Project and branch are detected
from the saved manifest and the current output directory, including nested branch
outputs and moved projects. An explicit incompatible project path, absent manifest
or malformed JSON fails instead of silently producing an empty parameter snapshot.

Each export creates a separate `outputs/19-export/export-.../` directory (under the
branch output directory when applicable). It contains `analysis_bundle.zip` plus
inspectable copies of its payload. No expression matrix is copied or read.

The payload includes:

- Registered figures and tables from current completed successful/warning steps,
  preserving their output-relative paths. Missing, unsafe or unsupported references
  are listed in `result_manifest.json` and surfaced as warnings.
- Cell/feature metadata and two-/three-dimensional UMAP/tSNE coordinates from the
  current session, including reviewed labels. PCA and expression layers are excluded.
- A selected-branch metadata snapshot, recorded parameters, package versions and
  candidate citations. Other branches are not included in the snapshot.
  For the assistant analysis step only status is retained; user prompts,
  responses and endpoint settings stay out of its exported record.
- Optional Python/R project scripts. Output directories, other branches, hidden
  directories, caches, linked scripts and configuration files are excluded.
- Per-payload-file SHA256 checksums, byte counts, originating step/reference,
  saved manifest revision and manifest digest. The checksum scope excludes the
  manifest itself and the outer ZIP; ZIP CRCs can independently be checked.

The archive is assembled in a temporary directory and published by a directory
rename only after the source project manifest is checked again. A failed build
removes its own temporary files and leaves earlier archives intact. Exporting again
with fewer options cannot leave old citations, parameters or scripts in the new ZIP.
Distribution metadata replaces the former `pip freeze` subprocess.

The existing guide and advanced disclosure are retained; options are collapsed by
default. A compact result summary offers a local Open Export Folder link, not a new
toolbar. It dispatches the verified folder to the desktop service rather than letting
QTextBrowser navigate into a directory. The latter triggered a native cursor crash
on this Mac during validation and was removed before deployment.

## Boundaries

This is a results snapshot, **not a reopenable project, executable reproduction,
automated paper validation or complete versioned analysis history**. Keep the original
project, checkpoints and referenced source files. Only artifacts registered in step
records are collected; arbitrary files left in output folders are not swept in.
Normalization now registers its previously unregistered HVG figure for future runs.
Old unregistered files are not retroactively declared current.

Known credential keys in JSON snapshots are recursively redacted. This is not a
general de-identification or secret-removal tool: sample/cell identifiers, paths,
metadata, free text and scripts require review before sharing. Citations are a
maintained candidate list for installed packages, not evidence those packages were
used. Package versions alone do not lock the complete computational environment.

## Interpretation And Checks

Check the export manifest, omissions and file hashes. Review every file for private information before sharing. Regression tests cover registered artifacts, branch isolation, archive integrity and path filtering.
