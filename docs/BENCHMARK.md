# scAtelier benchmarks · 真实数据基准

[Cross-platform follow-up · 跨平台复核](CROSS_PLATFORM_REVIEW.md) covers
19 captures, paired predictions and actual exclusions. See the earlier
[protein and sample-tag checks · 蛋白和样本标签验证](PROTEIN_REVIEW.md)
for the protein contrasts and study-specific reference construction.

[Independent checks · 独立参考与交叉验证](CROSS_CHECKS.md) covers scaled QC,
doublet candidates and DC2. [Local review](DECISION_REVIEW.md)
documents raw MAD and multi-tissue scoring. Older runs below
predate review-only high RNA; use strict adaptive to replay their QC policy.

[Cross-input workflow and annotation](GENERALIZATION.md) compares the new and
legacy panels, including donor-level variation and a separate on-demand run.

See also [rare immune review](RARE_IMMUNE.md) for paired, per-cell checks of
the optional human immune annotation mode. Those cohorts test S10 only.
The [myeloid benchmark](MYELOID.md) separates held-out RNA labels, paired
protein proxies, sorted populations and development controls.

[Quick start](../README.md) · [中文入门](README.zh-CN.md) · [Methods](ANNOTATION_RELIABILITY.md) · [Scale](MILLION_CELL_VALIDATION.md)

## 1. Desktop regression · 桌面流程复现

Recorded baseline `b0d47f8`, Apple Silicon macOS, Python 3.13,
[pinned dependencies](../packaging/macos/requirements.txt). Qt events exercise
real controls, not a physical mouse. Both are single libraries: QC, doublet calls,
filtering, normalization, cell cycle, **skip** batch correction, Leiden, markers,
annotation, export, reopen and gene search. The second dataset uses RNA only.

| Filtered 10x input | Cells × genes | Retained | Clusters | MS4A1 > 0 | Annotation |
| --- | ---: | ---: | ---: | ---: | --- |
| [PBMC 3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) | 2,700 × 32,738 | 2,528 | 6 | 397 | Built-in markers |
| [Next GEM PBMC 5k](https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_protein_v3_nextgem/5k_pbmc_protein_v3_nextgem_filtered_feature_bc_matrix.h5) | 5,527 × 33,538 | 4,238 | 10 | 397 | Two CellTypist models |

MS4A1 counts are finite, positive normalized expression among retained cells.
They are not B-cell counts. On PBMC 3k, 278 of the 397 positives fell in one
323-cell cluster labeled B Cells. On Next GEM, 15 broad calls remained Unknown.
Matching direct model calls is an integration check, not proof the labels are correct.

### Reproduce · 复现

Use the [manual Mac environment](../README.md#try-it-on-your-mac) with
`.venv` active, from the repository root. Obtain the files from 10x under
their terms. Check the original downloads with `shasum -a 256` before extracting
PBMC 3k. Keep data, output and screenshots outside the repository.
Only the second test needs [both trusted reference models](PBMC_REFERENCE.md).
Use new output paths and the sample names below. Replace the two input paths.

请先按[手动安装步骤](README.zh-CN.md)激活环境，核实下载校验值并解压第一份数据。
第二组要预先准备两套参考模型。替换输入路径，使用尚不存在的输出目录。报告含本机路径和项目数据，请勿上传。

```bash
python scripts/validate_project_userflow.py --input /path/to/filtered_gene_bc_matrices/hg19 \
  --sample-name public_pbmc3k --output "$HOME/check-pbmc3k"
python scripts/check_benchmark.py pbmc3k "$HOME/check-pbmc3k/validation.json"

python scripts/validate_project_userflow.py --input /path/to/nextgem.h5 \
  --sample-name public_cite5k --pbmc-reference --output "$HOME/check-nextgem"
python scripts/check_benchmark.py nextgem "$HOME/check-nextgem/validation.json"
```

<details>
<summary>SHA-256 and analysis settings · 校验值与参数</summary>

- PBMC 3k archive: `847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`
- Next GEM H5: `0730b09648e7179316657e99e955dd0a079e5f4244b6a0912cb79a3bafb8809c`
- Immune_All_High: `a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448`
- Immune_All_Low: `290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502`
- Adaptive QC, 30 float64 PCs, 15 exact neighbors, 1 search job, Leiden resolution 0.5, seed 0, 2 iterations.
- [Workflow](../scripts/validate_project_userflow.py) · [Recorded endpoint comparisons](../scripts/check_benchmark.py)

</details>

The offline comparison checks the input RNA digest, unchanged input, retained
count and order, partition, MS4A1 totals and export/reopen flags. Next GEM also
checks ID-aligned broad, subtype and MS4A1 fingerprints. Investigate mismatches
in that order; check versions and model hashes before interpreting label changes.
This is not a speed comparison or a guarantee about other inputs.

## 2. Cross-platform partitions · 跨平台聚类

Separate paired runs on Apple Silicon and x86_64 Linux, content baseline
`62d724b2`. ARI compares membership after cell alignment. Fixed QC is a
different arm from the desktop runs above.

| Library | QC | Retained | Clusters | Adjusted Rand index |
| --- | --- | ---: | ---: | ---: |
| Hao L1 | Adaptive | 13,391 | 13 | 1.0 |
| Hao L1 | Fixed | 13,714 | 16 | 1.0 |
| Hao E2L1 | Adaptive | 10,890 | 16 | 1.0 |
| Hao E2L1 | Fixed | 11,398 | 16 | 1.0 |
| Next GEM | Fixed | 4,323 | 12 | 1.0 |

The 53,716 retained rows include repeated QC arms, not independent cells.
Neighbor connectivity agreed; coordinate and edge-weight digests differed.
两平台在五组对照中的分群一致，不代表浮点中间量逐位相同。重复质控组不能当成独立样本。

## 3. Annotation and filtering · 注释与质控偏倚

[ADTnorm protein reference](https://github.com/yezhengSTAT/ADTnorm/tree/142ac08274083a91bf27a8c437042ad2447a4f5f/data),
Hao day zero, five broad classes. Calculate ratios per donor, then average
the eight donors equally. Later visits are not extra donors.

| QC | Correct / retained labeled | Correct / original labeled |
| --- | ---: | ---: |
| Adaptive | 96.51% | 93.99% |
| Fixed | 96.20% | 95.99% |

Adaptive QC increased retained accuracy by 0.31 percentage points but reduced
end-to-end recovery by 2.00 points. Pooled dendritic-cell recall was 120/172
under adaptive QC. Review exclusions by sample and lineage. Protein gating is
a reference, not error-free truth. No claim about subtypes or other tissues.

仅看留存细胞会高估完整流程的表现。自适应质控在留存细胞上略优，但若把过滤掉的
有标签细胞也算入分母，命中率反而低 2 个百分点。请按供体和细胞类型检查被排除的群体。
该对照不证明跨组织、亚型或临床准确性。详见[方法与限制](ANNOTATION_RELIABILITY.md#cross-platform-check)。

## 4. Joint analysis · 多文库联合分析

Mac, local engine, two runs per arm. Unlike section 3, subset the Hao data to
day zero **before** QC. Load L1 (4,516 cells) and E2L1 (3,752) as separate
samples, join donor and ADT-derived labels by cell ID, and use the sample as
the batch. These are eight distinct donors, four per library with no overlap.
Adaptive QC (5 MAD) flagged 221 cells; disabling just the upper RNA limits
rescued 42. In the default arm, Scrublet tested 8,047 cells and flagged 17.
All three workflows retained the same 8,030 cells and 18,933 genes.

| Workflow | Leiden clusters | Same class | Cross-library within class |
|---|---:|---:|---:|
| Uncorrected PCA | 18 | 98.08% | 3.89% |
| Harmony | 17 | 97.82% | 25.37% |
| BBKNN graph | 15 | 97.32% | 57.28% |

Use the defaults through PBMC reference annotation (30 dimensions, Leiden 0.5,
seed 0). Count nonzero directed connectivity entries without weighting; keep
edges with both endpoints in the 6,985 protein-labeled cells. The final column
conditions on the two classes being equal. These descriptive graph measures
are not accuracy estimates. The same per-cell broad and subtype calls were
recovered across arms; partitions repeated within each arm. The reference
classifier does not use these graphs. The RNA upper-limit comparison stops
at preview and is not a fourth clustering run.

按细胞编号核对后，三条路径留存的细胞、参考模型大类和亚型完全相同；每条路径两次运行的分群
结果一致。表内两列比例分别表示有蛋白标签的邻接边中同类的比例，以及同类边内跨文库的比例。
供体与文库混杂，BBKNN 又主动构造跨批次邻域，不能仅凭混合比例选择方法或声称校正更准确。
上限开关对照只做到质控预览。此处先取第 0 天再质控，与先过滤完整文库的结果不能直接比较。

Granja regression: PBMC (7,228 retained) and bone marrow (6,103 retained)
matched prior per-cell clusters and both label levels after ID alignment.
Both lacked matched mitochondrial genes; MT% was unavailable, not zero.
All 321 marrow B-cell lineage calls remained distinct from B cells.
这是回归一致性检查，不代表参考模型在骨髓中的准确率。详见[亚型对照](PBMC_REFERENCE.md)。
