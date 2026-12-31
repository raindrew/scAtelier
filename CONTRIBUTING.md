# Contributing

scAtelier is a local desktop beta for single-cell RNA-seq. Changes should make
analysis safer and easier without adding unnecessary navigation or controls.

## Development

Use native Python 3.13 on Apple Silicon. Linux CI also exercises Python
3.11 and 3.13 without the macOS constraints. From a checkout on your Mac:

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt -e ".[full,dev]"
python -m pip check
python -m ruff check src tests scripts
QT_QPA_PLATFORM=offscreen python -m pytest -q -p no:cacheprovider
scatelier studio
```

R/SoupX/CellChat are optional and installed separately. Tests do not require an
API key or paid LLM calls. Native WebGL checks require a graphical desktop;
offscreen tests alone do not certify GPU rendering or a signed application.

## Changes and Reviews

- Start from `main` and use one short-lived branch per change, for example
  `fix/input-isolation`. Keep the first commit a truthful snapshot, not a
  reconstructed history. Never use a mirror push of a development checkout.
- Describe user-visible changes under Unreleased in [the changelog](CHANGELOG.md), creating the heading if needed.
  After reviewing the changes, refresh the content inventory from the repository
  root, stage the intended paths plus both generated JSON files, then check
  the actual staged bytes. Do not refresh a baseline to hide unexplained changes.

```bash
python scripts/provenance_check.py --snapshot docs/SOURCE_BASELINE.json --output docs/PROVENANCE_CHECK.json
git add -- docs/SOURCE_BASELINE.json docs/PROVENANCE_CHECK.json
git diff --cached --stat
git diff --cached --check
python scripts/check_index.py
```

The report records the HEAD at generation time, not the future commit.
Inspect the staged diff manually too: automated patterns cannot identify all
private information. Binary review is separate and may still block distribution.

After committing, use a clean checkout with an empty or absent `dist/`:

```bash
python -m build --no-isolation
python scripts/check_source_release.py --sdist dist/*.tar.gz --wheel dist/*.whl
```

The check compares the tracked files, source archive and local wheel. It does
not upload anything. The maintainer-only `--first-push` check also scans the
entire reachable history of the initial branch for sensitive data and non-private
author addresses. It is not a blanket identity rule for future contributors.

Dependency updates, including automated pull requests, require human review.
The macOS `requirements.txt` is a CPython 3.13 constraints file used with
`-c`; its conventional name enables the GitHub dependency graph to read the
runtime pins. Review routine Python upgrades as a set. Standalone automated
version bumps are disabled for pip; review security alerts separately.
Check changes in resolved versions and licenses against the
[dependency inventory](docs/PROVENANCE_AND_DISTRIBUTION.md), update the macOS
constraints and inventory together if affected, then refresh the source hashes.
Do not merge an automated update with a failing source check.

Before release, check the exact public Python runtime pins against published
advisories using [pip-audit](https://github.com/pypa/pip-audit) in a separate
tool environment. This queries public package names and versions, not projects:

```bash
python -m pip install pip-audit==2.10.1
python scripts/check_dependencies.py
```

The command above is strict. To reproduce the reviewed research source beta gate
for 0.1.0 or 0.2.0b1,
run `python scripts/check_dependencies.py --source-beta`. This also queries
the public GitHub advisory and PyPI release metadata when applying the exception.
Actions uses its read-only job token for the GitHub lookup only. Local runs
need no token. A GitHub rate limit permits one retry after the indicated wait
(up to 90 seconds); an unavailable advisory still blocks the check. For a
longer wait, rerun the dependency job after the reported delay.
Investigate every finding and any skipped packages. The current open advisory
is documented in [SECURITY.md](SECURITY.md). A clean source archive check is
not a clean dependency scan. This command does not cover system libraries, R,
or components embedded in binary wheels.

- Reproduce bugs with small fixtures and add a focused regression test.
- Keep original count layers, cell identifiers, donor semantics and statistical
  assumptions explicit. Never silently replace a requested method with another.
- Distinguish all-cell analysis, sampled-reference fitting, projection and
  synthetic tests. Record the actual scope, seed, versions and uncertainty.
- Use `AnalysisContext.commit_result` for step persistence. Set `data_changed=False`
  only when an operation does not modify the dataset. Never manually remove
  checkpoints: inactive branches may still reference them.
- Branch matrices use immutable checkpoint references; mutable output files are
  copied into a separate branch directory. Do not replace those copies with
  writable hard links.
- Keep English and Simplified Chinese labels/help in sync. Use existing no-wheel
  controls, familiar icons and collapsed advanced settings. Do not add a sidebar
  page for every algorithm.
- Include scientific and performance limitations in reports. A smaller fixture
  cannot substantiate claims about a million-cell analysis.

## Reporting Problems

For vulnerabilities use [private reporting](SECURITY.md), not the bug form.

Include the version, platform, operation, relevant parameter values and error
message. A minimal de-identified fixture or public-data link is preferable to a
patient dataset. Do not attach API keys, credentials, identifiable donor metadata
or complete private project folders. Check exported logs before sharing them.

## Data and Artifacts

Do not commit raw datasets, model downloads, local configurations, validation
projects or generated outputs. Keep public benchmark links, licenses, acquisition
dates and checksums in documentation; download large matrices explicitly outside
automated CI. No real million-cell data is downloaded by the unit tests.
