# scAtelier

[简体中文](docs/README.zh-CN.md) · [Feature guide](docs/FEATURES.md) · [Limitations](CHANGELOG.md) · [Contributing](CONTRIBUTING.md)

Explore single-cell RNA-seq data on your Mac. Open a 10x matrix or AnnData
file, inspect quality, cluster cells and review candidate labels against marker
expression. scAtelier uses PySide6 and Scanpy/AnnData. Its interface and
in-app guides are available in English and Simplified Chinese.

**Research beta · macOS on Apple Silicon · source only.** No signed application,
bundled models or patient data. Not for clinical use.

![The scAtelier desktop showing MS4A1 expression in a synthetic UMAP](docs/workspace-demo.png)

*The demo uses simulated counts with planted marker patterns. It illustrates
the interface, not biological accuracy.*

## Try it on your Mac

Use a native Apple Silicon Python **3.13**. Download and extract the source or
clone this repository. In Terminal, change into the folder containing
`pyproject.toml`, then run:

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt ".[full]"
python -m pip check
scatelier demo "$HOME/scatelier-demo"
scatelier studio
```

Installation needs internet access and may compile dependencies. If a compiler
is missing, install Apple's Command Line Tools with `xcode-select --install`,
then repeat the install step. The constraints are for the tested Mac and Python
combination. Intel Macs and other macOS versions are not certified.

Allow about 660 MB of downloads on a fresh Mac. If a download times out,
keep the virtual environment and retry the install with
`python -m pip install --timeout 120 --retries 5 -c packaging/macos/requirements.txt ".[full]"`.
Run `python -m pip check` before continuing. See [known dependency risks](SECURITY.md).

1. Choose **Home → Open Project** and select the new `scatelier-demo` folder in your home directory.
2. Open **Cluster & Embed**. Search for `MS4A1`, then `CD3D` or `LYZ`. The highlighted group should change.
3. Compare **Find Markers** and **Cell Types**. Labels are suggestions to review, not ground truth.

The demo runs locally without an API key, R, model download or external dataset.
It starts with 720 simulated cells and skips doublet removal and batch correction.
The first analysis can take longer while libraries initialize. Use a new
destination each time; existing folders are never replaced. To launch again
from the source folder, run `.venv/bin/scatelier studio`.

You can also drop one project folder or its `project.scatelier` file onto
the window. In folder pickers, press Return after typing a path before
choosing it. For in-memory projects, each branch normally keeps the latest
data checkpoint and the pre-filter input. Historical run records may refer
to older checkpoints that have been removed. Create a branch before
trying alternative parameters if you need to retain a particular state.

With both PBMC reference models, switch between broad types, subtypes
and individual cells. The score limit filters the view, not the CSV download.
Model scores are not calibrated probabilities. Check rare calls and model
version warnings in the project. Old runs need to be repeated on a branch
to generate new plots or tables. A missing doublet call is not a singlet.

## Linux testing only

macOS is the desktop target. For a Linux test machine use a desktop session
and **do not** apply the Mac constraints. Run the check from the source folder
before installation. It lists missing build tools or Python headers without
changing your system. Fix any missing prerequisites and repeat the check.

```bash
python3.13 scripts/check_linux_install.py
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install --timeout 120 --retries 5 ".[full]"
python -m pip check
scatelier demo "$HOME/scatelier-demo"
scatelier studio
```

On Debian 13 with system Python 3.13, install `build-essential python3.13-dev
python3.13-venv` with apt if needed. Qt may also need `libegl1 libopengl0
libxkbcommon-x11-0 libxcb-cursor0` and `fonts-noto-cjk` for Chinese. A successful
build check alone does not test the display.

To open a trusted project directly, run `scatelier studio /path/to/project.scatelier`.
On Linux, optionally run `scatelier register-desktop` in the installed environment
with `xdg-utils`, then choose scAtelier under **Open With**. This registers a
user-local launcher and file type, not a forced default. Repeat after moving the environment.

## Work with your own data

Create a separate project on **Home**, then select **Project Setup** to load
10x folders, 10x HDF5 or H5AD. Keep raw counts and donor identities for
comparisons. Review QC before filtering. Branch a project to compare settings
and reopen the whole folder to resume. A results ZIP is not a project backup.

- **Upgrading:** back up the full project and original inputs. Keep on-demand files available. For older projects without a pre-filter checkpoint, return to a pre-filter branch or reimport raw counts. Recompute unverified reference overlays.
- **Scale:** a sampled reference and projection are not all-cell clustering. See [large-data checks](docs/MILLION_CELL_VALIDATION.md).
- **Optional methods:** [PBMC reference labels](docs/PBMC_REFERENCE.md) need separate weights. R tools such as SoupX and CellChat are installed separately. See [methods and validation](docs/FEATURES.md).
- **Privacy:** offline guidance needs no account. PubMed lookup requires a separate network confirmation. External AI providers may receive questions and project context. See [data handling and private reporting](SECURITY.md) before enabling one.

## Cite and contribute

Please report the version or commit, parameters and reference resources. Cite
[scAtelier](CITATION.cff) and the methods you actually used. Bug reports should
use synthetic or shareable public data. See [contributing](CONTRIBUTING.md)
and [release notes](docs/RELEASE_NOTES.md).

Project code: [MIT](LICENSE). Dependencies, methods, datasets and weights
retain their own terms. See [acknowledgements](THIRD_PARTY_NOTICES.md) and
[distribution review](docs/PROVENANCE_AND_DISTRIBUTION.md).
