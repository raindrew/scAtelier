# scAtelier

[简体中文](docs/README.zh-CN.md) · [Quick start](#try-it-on-your-mac) · [Benchmarks](docs/BENCHMARK.md) · [Methods](docs/FEATURES.md) · [Contribute](CONTRIBUTING.md)

Explore single-cell RNA-seq data on your Mac. Start with a 10x matrix or H5AD,
check which cells were filtered out, search for a gene on the UMAP and compare
candidate cell types with their markers. Save a branch to try different settings
without losing your original analysis.

**Apple Silicon · English and 简体中文 · research beta from source.**
Built with PySide6, Scanpy and AnnData. No account needed for local analysis.
Not for clinical use. See [Pillow guidance for earlier tags and privacy notes](SECURITY.md).

![The scAtelier desktop showing MS4A1 expression in a synthetic UMAP](docs/workspace-demo.png)

*The demo uses simulated counts with planted marker patterns. It illustrates
the interface, not biological accuracy.*

## Try it on your Mac

1. Install native [Python 3.13 for macOS](https://www.python.org/downloads/macos/) on an Apple Silicon Mac. Allow 4 GB free space and about 660 MB of downloads.
2. Choose **Code → Download ZIP**, extract the trusted source and move it to a folder you plan to keep. Double-click **`scatelier.command`**.
3. In Terminal, type **y** to confirm installation. You can then opt into a desktop shortcut and a local demo. Press Return to decline any prompt.

The helper builds a separate environment under `~/Library/Application Support/scAtelier`.
It does not replace system Python. An interrupted setup can be retried by double-clicking
again; the previous working environment is kept. The shortcut needs the original folder.
This is a script, not a signed Mac app. If macOS blocks it, verify the source and review
the steps below. Do not disable system protections.

<details>
<summary>Manual setup or troubleshooting</summary>

Open Terminal in the folder containing `pyproject.toml`. This alternative uses a separate `.venv`:

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt ".[full]"
python -m pip check
scatelier demo "$HOME/scatelier-demo"
scatelier studio "$HOME/scatelier-demo"
```

Installation needs internet access and may compile dependencies. If a compiler
is missing, install Apple's Command Line Tools with `xcode-select --install`,
then repeat the install step. The constraints are for the tested Mac and Python
combination. Intel Macs and other macOS versions are not certified.

Allow about 660 MB of downloads on a fresh Mac. If a download times out,
keep the virtual environment and retry the install with
`python -m pip install --timeout 120 --retries 5 -c packaging/macos/requirements.txt ".[full]"`.
Run `python -m pip check` before continuing. See [known dependency risks](SECURITY.md).

For subsequent manual launches use `.venv/bin/scatelier studio`.

</details>

## Explore the demo

1. If you already made a demo during setup, choose **Home → Open Project** and select its folder. Otherwise choose **Try a demo with 720 simulated cells** on Home and pick a parent folder. The app creates a separate `scAtelier Demo` project and opens the MS4A1 map.
2. Open **Cluster & Embed**. Search for `MS4A1`, then `CD3D` or `LYZ`. The highlighted group should change.
3. Compare **Find Markers** and **Cell Types**. Labels are suggestions to review, not ground truth.

The demo runs locally without an API key, R, model download or external dataset.
It starts with 720 simulated cells and skips doublet removal and batch correction.
The first analysis can take longer while libraries initialize. Use a new
destination each time; existing folders are never replaced.

For your own project, **Next** opens the suggested page without running an analysis.
QC and doublet detection flag cells; **Filter Cells** applies exclusions. Home
shows the recorded counts. Expand **Analysis history** for steps and output paths.

**AI Assistant is experimental.** A model can select the wrong records or
misinterpret them. [Local calculation checks and model evaluations](docs/RESEARCH_EVIDENCE.md)
are separate. Neither tested model met both quality targets.

Open **AI Assistant → Explain result** on an analysis page, or ask “Explain the QC results”.
This reads the recorded outcome locally, without an API key or a new analysis.
On a gene map, it compares the most frequent label in cells with expression above zero
against the other measured cells. This describes the current labels, not their accuracy.

Ask **“Key findings across steps”** for a local review of observed counts, potential
biases and checks. Opening the panel never contacts a model. For optional model help,
choose **Home → Settings → AI provider (experimental)**, leave the model blank for the default or
enter an available model ID, enter a session key and select **Test connection**.
The test sends a fixed request without project data and may incur a small charge.
Use `/ask What could explain this difference?` for an answer without actions.
Ordinary model requests include recent model turns and selected project summaries.
Ask **“What is my QC flag rate?”** for a local calculation. For external totals, try
`Counts: total=100,A=40,B=30,both=10; how many meet either rule?`
Try **“/ask Where did my cells go?”** with a project open. For supported
project questions the model selects relevant checks, not values. The app
shows the numbers from current records separately. External totals you type
and their calculations are shared if you request an explanation with `/ask`.
[Evidence and limits](docs/RESEARCH_EVIDENCE.md)

Ask **“Can I validate my annotation with the same markers?”** for a local
check. With an independent `reference_label` column, annotation reports
reference coverage and exact matches, not validated accuracy.
[Independent labels and research questions](docs/LABEL_AND_CLAIM_REVIEW.md)

Review any proposed steps and settings before confirming.
[Assistant workflow](docs/ASSISTANT_RELIABILITY.md) · [Privacy](SECURITY.md)

## What we tested

The desktop uses `adaptive` QC. Use `strict_adaptive` only to replay the older
policy. These Apple Silicon runs check reproducibility, not label accuracy.

| Public input | QC profile | Imported | Retained | Clusters | MS4A1 positive |
| --- | --- | ---: | ---: | ---: | ---: |
| 10x PBMC 3k | default | 2,700 | 2,642 | 8 | 412 |
| 10x PBMC 3k | legacy | 2,700 | 2,528 | 6 | 397 |
| 10x Next GEM PBMC 5k (RNA) | default | 5,527 | 4,326 | 12 | 404 |
| 10x Next GEM PBMC 5k (RNA) | legacy | 5,527 | 4,238 | 10 | 397 |

MS4A1 positivity is not a B-cell label. In a separate eight-donor
comparison, adaptive QC improved accuracy among retained labeled cells but reduced
correct calls per original labeled cell. [Reproduce the workflow and see the trade-offs](docs/BENCHMARK.md).

On `main`, each new step saves its analysis environment alongside its parameters.
The results ZIP includes these records in `parameters.json` when parameters are
enabled. Old projects cannot recover missing versions retroactively.

<details>
<summary>Projects and reference labels</summary>

You can also drop one project folder or its `project.scatelier` file onto
the window. In folder pickers, press Return after typing a path before
choosing it. For in-memory projects, each branch normally keeps the latest
data checkpoint and the pre-filter input. Historical run records may refer
to older checkpoints that have been removed. Create a branch before
trying alternative parameters if you need to retain a particular state.

**Stop** cancels the current step at the next progress checkpoint or before
saving. A library call may need to finish first. Once saving begins it finishes;
earlier steps in a plan remain saved. **Filter Cells** shows the cell-level
decisions. Cells skipped by doublet screening are not negative calls.

The exploratory [multi-tissue panel](docs/GENERALIZATION.md) shows competing
cluster labels and leaves weak calls unassigned. Check candidates against
tissue markers, especially T versus NK and DC versus monocyte.

With both PBMC reference models, switch between broad types, subtypes
and individual cells. The score limit filters the view, not the CSV download.
For human immune subsets, optional [rare cell review](docs/RARE_IMMUNE.md)
compares DC, mast and plasma cell calls with markers. It can add false positives.
[Atlas review](docs/IMMUNE_TRANSFER.md) is an alternative for confirmed human
immune samples. It can withhold calls. The experimental [myeloid axis](docs/MYELOID_STATE.md)
shows monocyte-like to macrophage-like RNA states and flags disagreements.
The [cross-tissue review](docs/ENDPOINT_CONSENSUS.md) can switch conflicting
monocyte/macrophage calls or assign provisional labels to some Unknown cells.
Check both against independent evidence. Support is not final label accuracy.
Optional [SCimilarity review](docs/EMBEDDING_ATLAS.md) maps to a frozen donor
atlas locally. It is off by default. Inspect coverage, conflicts and provisional
calls, especially for diseased or fixed tissue. Similarity is not a probability.
[Lineage checks](docs/LINEAGE_SCOPE.md) compare granulocyte, mononuclear and
structural RNA. Import libraries separately to preserve different probe lists.
Check flagged calls: coverage does not establish identity.
The experimental [low-RNA granulocyte reference](docs/LOW_RNA.md) adds
per-cell support, vetoes conflicting calls and can leave unfamiliar tissue
unassigned. Support is not accuracy. See the separate sort and tissue results.
[Label review](docs/LABEL_RELIABILITY.md) prioritizes retained calls for inspection
using cohort sensitivity and sorted synovial RNA. The local assistant explains
what to check. It does not measure protein or change these labels.
[Sample review](docs/SAMPLE_REVIEW.md) flags possible mixed tissue and compares
support with supplied references by sample. Donor checks never replace predictions.
[Tissue references](docs/MYELOID.md) distinguish DC2, monocytes and macrophages
in matched immune subsets. Lung DC2 precision was only 59% on one held-out study.
[DC2 review](docs/DC2_AUDIT.md) flags disagreements and potential misses
without rewriting labels. A conflict is not a reason to discard a cell.
See [paired validation](docs/PAIRED_VALIDATION.md) for Linux/Mac checks,
disease-specific recall and the tradeoffs of additional doublet calls.
[Atlas mapping and co-expression](docs/ATLAS_COEX.md) document the newer
Mac checks, including disease subsets with little or no improvement.
[Protein and sample-tag checks](docs/PROTEIN_REVIEW.md) compare cross-tissue
DC2 labels and doublet decisions in 17 disease captures. Results vary by
capture; neither the protein gates nor sample tags are definitive labels.
[Follow-up across 19 captures](docs/CROSS_PLATFORM_REVIEW.md): many multi-tag
cells were missed. Check the new priority queue before filtering. Priority
is not a confirmed doublet or an instruction to delete.
Model scores are not calibrated probabilities. Check rare calls and model
version warnings in the project. Old runs need to be repeated on a branch
to generate new plots or tables. A missing doublet call is not a singlet.

</details>

<details>
<summary>Linux testing only</summary>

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

</details>

## Work with your own data

Create a separate project on **Home**, then select **Project Setup** to load
10x folders, 10x HDF5 or H5AD. Keep raw counts and donor identities for
comparisons. Review QC before filtering. Branch a project to compare settings
and reopen the whole folder to resume. A results ZIP is not a project backup.

QC separates low, high and invalid measurements. Counts overlap; **High RNA alone**
counts distinct cells flagged only by upper limits on counts or genes. Compare a
branch without these limits before deciding whether to keep high-RNA cells.

[Independent checks](docs/CROSS_CHECKS.md) compare scaled versus raw MAD,
separate extra doublet candidates from default exclusions, and document the
sorted-cell DC2 comparison. [Sensitivity checks](docs/SENSITIVITY.md) cover
cross-tissue DC2 review, optional guarded QC and automatic joint doublet
calls. Joint calls are filtered by default **except for mixture-only additions**.
These, review candidates and watch flags are kept by default. A positive
prediction is not a record of removal. Check the filtering report.

**Export Results** includes `Methods.en.md` and `Methods.zh-CN.md` with the
parameter snapshot by default. These drafts describe recorded steps through
annotation plus gene scores and expression panels, not every downstream analysis.
Review warnings and add study design,
citations and missing details. Other files in the ZIP can contain identifiers.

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
