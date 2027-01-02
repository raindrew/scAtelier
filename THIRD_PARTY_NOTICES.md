# Third-Party Methods And Software

scAtelier is an analysis workspace and integration layer. It does not claim that
the scientific algorithms below are its original inventions. Refer to the actual
method/version recorded by each completed run and cite the original authors.
An unavailable method is not replaced by another algorithm under the same name.

## Reference Mapping And Co-detection

The [local rank profiles](docs/ATLAS_COEX.md) are derived from the human
leukocyte data of [Joseph et al.](https://doi.org/10.1002/path.5751),
curated and distributed by [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/collections/4b54248f-2165-477c-a027-dd55082e8818)
([Census attribution terms](https://registry.opendata.aws/biohub-cellxgene-census/),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). We selected
populations and genes, aggregated ranks across donors and excluded raw cells.
The underlying data are not relicensed under the software license.
[SingleR](https://bioconductor.org/books/release/SingleRBook/introduction.html)
and [scds/cxds](https://github.com/kostkalab/scds) inform the rank-comparison
and co-expression ideas. Neither package is bundled or executed here.

### Fitted references in the source

- The [cross-tissue endpoint comparison](docs/ENDPOINT_CONSENSUS.md#fitting)
  fits separate coefficients to GEO studies GSE234918, GSE154763,
  GSE131907 and GSE303868. The linked record identifies the source labels,
  protein proxies, sample IDs and transformations. These are development
  inputs, not independent tests of the resulting fit.
- The [granulocyte supplement](docs/LOW_RNA.md#development--训练数据)
  fits detection coefficients from the [colorectal](https://doi.org/10.1186/s12943-025-02430-7),
  [blood](https://doi.org/10.1038/s41591-020-0944-y) and
  [liver](https://doi.org/10.1038/s41467-026-71537-2) studies via CELLxGENE,
  plus [GSM5676979](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5676979)
  as an enrichment proxy. See the linked record for dataset versions,
  selection, weighting and thinning. No raw donor-level records are included.
- Cite the originating studies, resources and algorithms used in your run.
  These project fits are distinct from separately downloaded weights.
  Study-specific terms still apply to the underlying data.

## Installed Backends

| Component | Actual use | Official source |
| --- | --- | --- |
| Scanpy / AnnData | Preprocessing, graphs, embeddings, marker tests and data model | [Scanpy](https://github.com/scverse/scanpy), [AnnData](https://github.com/scverse/anndata) |
| Scrublet | Capture-level doublet detection | [Scrublet](https://github.com/swolock/scrublet) |
| Harmony / BBKNN | Batch correction or balanced neighborhood graph | [Harmony](https://github.com/slowkow/harmonypy), [BBKNN](https://github.com/Teichlab/bbknn) |
| CellTypist | Trained cell-type classifier | [CellTypist](https://github.com/Teichlab/celltypist) |
| PyDESeq2 / GSEApy | Replicate-aware DEG and gene-set enrichment | [PyDESeq2](https://github.com/owkin/PyDESeq2), [GSEApy](https://github.com/zqfang/GSEApy) |
| decoupler / scIB | Optional AUCell and selected integration diagnostics | [decoupler](https://github.com/scverse/decoupler), [scIB](https://github.com/theislab/scib) |
| LIANA / CellChat | Distinct communication backends | [LIANA](https://github.com/saezlab/liana-py), [CellChat](https://github.com/jinworks/CellChat) |
| scTenifoldpy | Actual network construction and virtual-knockout workflow | [scTenifoldpy](https://github.com/qwerty239qwe/scTenifoldpy) |
| SoupX | Optional capture-specific ambient correction through R | [SoupX](https://github.com/constantAmateur/SoupX) |
| PySide6 / Qt | Desktop widgets and local WebEngine | [Qt for Python](https://doc.qt.io/qtforpython-6/) |
| Matplotlib / Plotly | Figure rendering and interactive scatter plots | [Matplotlib](https://github.com/matplotlib/matplotlib), [Plotly](https://github.com/plotly/plotly.py) |
| NumPy / SciPy / pandas / scikit-learn | Numerical arrays, statistics and tabular/model operations | [NumPy](https://github.com/numpy/numpy), [SciPy](https://github.com/scipy/scipy), [pandas](https://github.com/pandas-dev/pandas), [scikit-learn](https://github.com/scikit-learn/scikit-learn) |

The illustrative LR resource and curated marker dictionaries are not comprehensive
reference databases. Their scope and coverage are described in the corresponding
analysis reports. A public repository, an API wrapper, or a citation is not by
itself permission to redistribute another project's code, data or model weights.

## Design References

The [protein review](docs/PROTEIN_REVIEW.md) uses public
[GSE284727](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284727)
and [GSE234610](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234610)
as external tests. [Seurat HTODemux](https://satijalab.org/seurat/reference/htodemux)
was run separately for sample tags, not as an application dependency.
Two-profile fitting is a project implementation, not a port of DoubletDecon;
see [Xi and Li](https://doi.org/10.1016/j.cels.2020.11.008) for background.
No study matrices, participant records or Seurat code are bundled.

The optional [blood state mapping](docs/BLIND_MAPPING.md) uses the separately
downloaded [CellTypist model](https://www.celltypist.org/models)
`COVID19_HumanChallenge_Blood.pkl` ([Lindeboom et al.](https://doi.org/10.1038/s41586-024-07575-x)).
The weights and study data are not bundled.

The optional myeloid models contain scAtelier-fitted logistic coefficients,
[sorted-cell centroids](docs/CROSS_CHECKS.md#dc2) and an optional
[DC2 review model](docs/DC2_AUDIT.md) fitted with scikit-learn on the
[Pelka et al.](https://doi.org/10.1016/j.cell.2021.08.003) myeloid collection,
not copied CellTypist weights or reference matrices. See the
[training sources, validation cohorts and limitations](docs/MYELOID.md)
for attribution. Data and separately obtained models retain their own terms.

The optional [myeloid state axis](docs/MYELOID_STATE.md) contains aggregate
coefficients fitted by scAtelier using the [human lung cell atlas](https://doi.org/10.1038/s41591-023-02327-2),
[gut atlas](https://doi.org/10.1038/s41586-021-03852-1),
[GSE146771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146771) and
[GSE140228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140228).
It includes neither individual profiles nor pretrained third-party weights.
Follow the original studies' attribution and data-use terms.

The optional [embedding atlas](docs/EMBEDDING_ATLAS.md) uses the
[SCimilarity architecture](https://doi.org/10.1038/s41586-024-08411-y)
and the separately obtained [SAIL expanded model](https://huggingface.co/sail-mskcc/scimilarity_expanded_model)
(Hussen Mohammed Ibrahim, SAIL, MSKCC; model card: Apache-2.0). This is
not the original Genentech checkpoint. scAtelier implements inference and
mapping independently. The repository includes only aggregate reference
centers computed by scAtelier from the four studies credited in the guide.
Original model and dataset terms apply separately.

The [retained-label audit](docs/LABEL_RELIABILITY.md) uses aggregate
coefficients fitted by scAtelier against [Cheng et al., GSE154763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154763)
and a paired RNA contrast from [sorted synovial macrophages, GSE246421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246421)
([study](https://pubmed.ncbi.nlm.nih.gov/39321281/)). No individual profiles or antibody counts
are distributed. The original datasets remain subject to their respective terms.

The control-layer hierarchy is informed by Apple's published
[materials guidance](https://developer.apple.com/design/human-interface-guidelines/materials).
The Qt implementation is glass-inspired, not Apple's native Liquid Glass renderer.
No Apple artwork, logos, SF Symbols font, shader or proprietary UI asset is bundled.
Navigation, the project toolbar, the inspector, the assistant and the action bar
use the translucent material. Scientific content stays opaque. System contrast
and transparency preferences are respected.

Control icons use a subset of [Lucide](https://github.com/lucide-icons/lucide)
1.8.0, stored as SVG shape data in `src/scatelier/resources/lucide.json` and
rendered locally with Qt. See the included
[Lucide/Feather notices](src/scatelier/resources/lucide-LICENSE.txt).

CELLxGENE and ShinyCell2 informed coordinate/expression separation and on-demand
browsing concepts; they are not claimed as scAtelier algorithms. Their public
references remain in `docs/OPEN_SOURCE_BENCHMARK.md`.

## License Boundary

The repository's LICENSE does not relicense installed dependencies. Preserve
their original notices and comply with their individual licenses when packaging
or redistributing them, including Qt/WebEngine/Plotly and downloaded models.
The v0.3.0-beta prerelease distributes source only, not a bundled application.

`docs/THIRD_PARTY_INVENTORY.json` records the installed runtime dependency closure,
including optional `full` dependencies and a separate inventory of external R
packages. Development-only packages are not treated as redistributed runtime code.
It records original license-file hashes, version-pinned supplementary license
texts, dependency edges and evidence gaps. The original supplementary texts are
in `packaging/license_supplements/`; their URLs and hashes are in `sources.json`.
Installed license metadata gaps are resolved only against exact-version evidence,
not by assuming MIT. Collection can preserve the available texts in a separate
license bundle; this is not a legal clearance or the SBOM of a built application.

The project owner confirmed on 2026-11-05 that the local analysis/integration code
and curated presets may be used in scAtelier, apart from the independently licensed
open-source dependencies. This owner statement is recorded in
`docs/SOURCE_PROVENANCE.json`; it is not a claim that every algorithm is new or that
every line was independently compared against all external software.

Before distributing a compiled application, review the actual bundled Qt,
Chromium, native libraries and scientific backends, preserve their notices, and
fulfil any applicable source/relinking and other obligations. R packages, paper
PDFs/figures, data, GMT files and model weights are not bundled by default or
relicensed by scAtelier. A literature citation is not a redistribution license.
`scripts/provenance_check.py --release` refuses an incomplete release review.
