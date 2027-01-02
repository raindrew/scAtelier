# Source And Distribution Evidence

Initial review: 2026-11-05. See [v0.3.0-beta source scope](RELEASE_NOTES.md) and [reference attribution](../THIRD_PARTY_NOTICES.md). This record separates source permission, scientific
attribution and redistribution obligations. It is not a legal opinion, an
automated plagiarism certificate or proof that every external repository was
compared line by line.

## Project Code

The project owner explicitly confirmed that the local analysis code supplied
during development was their own project material/reference and has no separate
third-party restriction apart from the open-source packages it calls. The record
is `SOURCE_PROVENANCE.json`. Earlier project script names are not part of the
application's identity or feature descriptions. The project MIT copyright line
names only scAtelier. Actual third-party copyrights remain preserved separately.

The unused preprocessing helper is removed, including its packaging import.
The obsolete local wheel was quarantined outside the project, without rewriting
its embedded copyright or erasing the evidence. The current GitHub prerelease distributes source, not a signed application.

`SOURCE_BASELINE.json` records deliverable file hashes from this review onward.
It is a present-day content baseline, not a reconstruction of missing Git
history or an assertion about who originally authored each line. No fictional
Git author identity or backdated commits are created.

## Scientific Resources And Citations

Marker/module presets are project-curated exploratory lists, not validated atlas
labels or a published consensus table. Runtime evidence records their exact gene
lists, hashes, scope and limitations. Background literature is not claimed to be
the exact source of an unverified table. Cell-cycle resources link to the original
method and Scanpy guide; historical symbols and exact table modifications still
need scientific review. Custom GMTs and trained models need their own references
and sharing permissions.

The bibliography is stored as factual DOI-registry metadata in
`src/scatelier/resources/citations.json`, including source URLs and retrieval dates.
`scripts/update_citations.py` refreshes it without uploading source or analysis
data. AnnData now refers to its actual 2024 JOSS publication. Citations include the
scientific backends and original methods, not just general-purpose libraries.
Exports include `citation_evidence.json`: installed-package candidates are not
proof that an algorithm was run; saved-step metadata supplements references for
external R tools, DPT/PAGA, AUCell and the cell-cycle resource. Authors must still
review the actual run and any resource-specific citations before publication.

## Dependency Evidence

Run from the project root in the environment to be packaged:

```bash
python scripts/third_party_inventory.py --include-r \
  --output docs/THIRD_PARTY_INVENTORY.json \
  --bundle-dir /tmp/scatelier-license-evidence --strict
```

Use a fresh bundle directory. The collector follows Python dependency edges,
environment markers and requested extras, checks installed version constraints,
preserves original available license texts and hashes, and inventories the
external R runtime separately. It does not install or execute downloaded code.
Version-pinned upstream supplements address installed distributions that omit
license texts. Exact-version/file-hash reviews address missing SPDX metadata;
upgrading a dependency invalidates those reviews rather than silently approving it.
The inventory describes an installed dependency closure, not necessarily what
PyInstaller includes. It cannot identify every statically bundled native library.

For the source beta the Python entries correspond to the macOS 3.13 constraints
installed from PyPI; the external R record is retained separately from the
earlier local inventory. No R environment is provided by the Python installation.
Package metadata and notice locations can differ across distributors even for
the same version. Regenerate and compare against the actual build environment
before evaluating a binary.

## GitHub source preview

The initial GitHub import is a reviewed source snapshot, not a reconstruction
of the private development history. Earlier development notes, local reports
and unpublished cohort results are not part of the import. Dated technical
notes describe the conditions of those checks, not the release status of
each revision. The [demo image](workspace-demo.png) shows the application
using synthetic counts, not a research project. No demo matrix, checkpoint
or CellTypist weights are shipped. See the [reference notices](../THIRD_PARTY_NOTICES.md)
for included coefficients and aggregate profiles. The [maintainer checks](../CONTRIBUTING.md) compare the clean index,
inventory, archive and inspection wheel. They do not grant legal clearance.
The binary review blocker is expected for a source-only preview and remains
enforced by the separate binary release gate. Never attach a local wheel, app,
test report or validation folder to the source preview.

## Before Binary Distribution

Build a fresh local inspection artifact, never reuse the quarantined wheel.
For a Python wheel, check every packaged code/resource file against current
source with `scripts/provenance_check.py --artifact <wheel>`. The inspector also
checks the dependency-inventory payload, project metadata and RECORD hashes,
rejects unexpected/duplicate members and unsafe paths, and reports malformed or
unsupported artifacts without treating them as cleared. Source symlinks cannot
silently disappear from the reviewed content baseline.

The wheel inspector is not a compiled macOS-app license inspector. A directory
passed to it is reported as unsupported, not approved. A working local frozen
build and a passing offline self-check are functional evidence, not distribution
permission. See `packaging/README.md` for the separate desktop build diagnostic.

For a compiled app, separately review actual Qt/Chromium/native components,
license notices, source availability/relinking requirements and scientific
backend license compatibility. A license-text bundle alone does not fulfil all
these obligations. The optional R environment, validation data, papers, figures,
GMT resources and model weights remain outside the software payload unless
individually reviewed. Do not treat the project's MIT license as permission to
redistribute them.

```bash
python scripts/provenance_check.py --snapshot docs/SOURCE_BASELINE.json \
  --output docs/PROVENANCE_CHECK.json
python scripts/provenance_check.py --artifact /path/to/fresh.whl --release
```

The release gate fails closed for unresolved source records, dependency evidence
gaps, stale wheel contents, missing/outdated source baselines and missing
artifact-bound distribution review. A future reviewer must document the artifact
hash, concrete distribution obligations/evidence and approval; changing a name,
adding a URL or setting a status flag is not a substitute for the review itself.

## Annotation Compatibility

New reviewed names use `scatelier_cell_type` and subset-specific suffixes. Old
reserved annotation columns are migrated in memory when projects reopen; source
H5AD files are not modified. Identical duplicates are removed; conflicting old
values are preserved separately and never overwrite newer labels. Saved column
selectors migrate too. Existing cell-membership verification remains mandatory:
renaming a column never makes an outdated cluster-name mapping current.
