# scAtelier benchmarks · 真实数据基准

[Three-way v0.3.0-beta comparison and limitations / 三方逐细胞核对与局限](ACCEPTANCE_030.md).
The redacted `validation.json` records a run; it is not a reusable project configuration.
脱敏的 `validation.json` 是运行记录，不能直接当作项目配置使用。

## Reading the results · 如何解读

| Question / 问题 | Evidence / 证据 | What not to infer / 不能推断 |
| --- | --- | --- |
| Does the desktop reproduce saved results? 桌面结果可复现吗？ | Two public PBMC inputs × two QC policies; ID-aligned checks below. 两个数据集、两套质控，按细胞核对。 | Agreement is not label accuracy. 一致不代表正确。 |
| Does filtering spare every lineage? 过滤是否无偏？ | [Paired exclusions and multi-tag review](CROSS_PLATFORM_REVIEW.md) · [QC and graph sensitivity](REFILTER_GUARD.md) | Multi-tag calls are proxies; some doublets remain. 标签不是完整真值，仍有漏检。 |
| Do immune labels transfer to new tissue? 注释能否迁移？ | [Myeloid endpoints](ENDPOINT_CONSENSUS.md) · [Panel coverage](LINEAGE_SCOPE.md) · [Granulocyte sorts](LOW_RNA.md) | These annotation-only checks do not test upstream cell loss. 单独注释不能反映上游损失。 |
| Can I trust the assistant? 助手能否直接采信？ | [Local records vs external reasoning](RESEARCH_EVIDENCE.md) · [Claim review](LABEL_AND_CLAIM_REVIEW.md) | A verified count does not validate a model's interpretation. 核实计数不能证明解释正确。 |

**An example of a trade-off.** In six held-out RNA datasets (112,135 profiles),
matches to author-labeled mature neutrophils went from 323 to 749 of 1,963.
Muscle contributed 406 of the 426 additional matches. The milk panel lacked
critical genes (0/835 both). There were 15 additional monocyte/macrophage
conflicts, 14 on replay after a safeguard. In a separate protein-sort check
the first blind comparison was unchanged at 51/103. The later 79/103 is a
development replay. [Study-level results, definitions and limitations](LOW_RNA.md).

**如何权衡：** 六组留出 RNA 数据共 112,135 个细胞，作者标注的成熟中性粒细胞匹配数从
323/1,963 增至 749/1,963，新增的 426 个匹配中有 406 个来自骨骼肌。乳汁面板缺少关键基因，
两次均为 0/835。新增单核或巨噬细胞冲突 15 个，追加保护后回放为 14 个。
另一次独立蛋白分选盲测仍为 51/103，后续 79/103 属于开发回放。不能合并报告为通用准确率。

<details>
<summary>Additional studies and methods · 其他研究与方法</summary>

[Cross-platform follow-up · 跨平台复核](CROSS_PLATFORM_REVIEW.md) covers
19 captures, paired predictions and actual exclusions. See the earlier
[protein and sample-tag checks · 蛋白和样本标签验证](PROTEIN_REVIEW.md)
for the protein contrasts and study-specific reference construction.

[Independent checks · 独立参考与交叉验证](CROSS_CHECKS.md) covers scaled QC,
doublet candidates and DC2. [Local review](DECISION_REVIEW.md)
documents raw MAD and multi-tissue scoring. The desktop regression below
separates current defaults from the historical upper-limit policy.

[Cross-input workflow and annotation](GENERALIZATION.md) compares the new and
legacy panels, including donor-level variation and a separate on-demand run.

See [atlas review](IMMUNE_TRANSFER.md) for withheld calls, protein and paired-receptor
checks and the difference between blind tests and replay.
See also [rare immune review](RARE_IMMUNE.md) for paired, per-cell checks of
the optional human immune annotation mode. Those cohorts test S10 only.
The [myeloid benchmark](MYELOID.md) separates held-out RNA labels, paired
protein proxies, sorted populations and development controls.

[Quick start](../README.md) · [中文入门](README.zh-CN.md) · [Methods](ANNOTATION_RELIABILITY.md) · [Scale](MILLION_CELL_VALIDATION.md)

</details>

## 1. Desktop regression · 桌面流程复现

Use the [v0.3.0-beta source](https://github.com/raindrew/scAtelier/archive/refs/tags/v0.3.0-beta.zip). Original baselines recorded on
Apple Silicon macOS 27.2.1, Python 3.13.13, [pinned dependencies](../packaging/macos/requirements.txt).
The original baseline used `91a8966`; comparisons use the same stored targets. The old `b0d47f8` default was called
`adaptive` then; the modern replay is `strict_adaptive`. Current `adaptive` scales
MAD for exclusion bounds and flags high RNA for review instead of removing
cells on that evidence alone. No QC override is sent for the default run.
Qt events exercise
real controls, not a physical mouse. Both are single libraries: QC, doublet calls,
filtering, normalization, cell cycle, **skip** batch correction, Leiden, markers,
annotation, export, reopen and gene search. The second dataset uses RNA only.

Inputs: [PBMC 3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)
(32,738 genes; built-in markers) and [Next GEM PBMC 5k](https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_protein_v3_nextgem/5k_pbmc_protein_v3_nextgem_filtered_feature_bc_matrix.h5)
(33,538 genes; both CellTypist immune models).

| Dataset | QC profile | Imported | Retained | Clusters | MS4A1 > 0 |
| --- | --- | ---: | ---: | ---: | ---: |
| PBMC 3k | default | 2,700 | 2,642 | 8 | 412 |
| PBMC 3k | legacy | 2,700 | 2,528 | 6 | 397 |
| Next GEM PBMC 5k | default | 5,527 | 4,326 | 12 | 404 |
| Next GEM PBMC 5k | legacy | 5,527 | 4,238 | 10 | 397 |

MS4A1 counts are finite, positive normalized expression among retained cells.
They are not B-cell counts. Both profiles were rerun independently in Chinese
and English. Within each profile, input IDs, QC, doublet calls (including missing),
retention, clusters, phase, cell labels, Next GEM subtypes and MS4A1 calls matched
cell by cell. Next GEM predictions and scores also matched the direct CellTypist
API (score tolerance 1e-6 absolute, plus NumPy's relative tolerance). This checks
integration, not biological accuracy.

| Input | Both retained | Default only | Legacy only | Cluster ARI on shared cells | Broad labels changed | Subtypes changed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PBMC 3k | 2,524 | 118 | 4 | 0.937 | 15 | n/a |
| Next GEM PBMC 5k | 4,227 | 99 | 11 | 0.893 | 0 | 6 |

Compare the two QC profiles by input ID. Label changes and adjusted Rand index
(ARI) use their intersection, not all input cells. No shared cell changed MS4A1
positivity. Different inputs to downstream steps can change calls in either direction.

请使用 `v0.3.0-beta` 源码和随附基准。默认流程不覆盖界面选择；历史回放用
`strict_adaptive` 模拟旧版 `adaptive`。当前规则调整了 MAD 阈值，并把单纯高 RNA
改为提示复核。每种策略用中英文界面各跑一次，按细胞编号核对后，质控、双细胞判定、
留存、分群、周期、注释和 MS4A1 阳性均一致。跨策略比较时，前表列出各自总数；
后表按顺序列出共同保留、仅默认保留、仅历史保留、共同细胞分群一致性及大类和亚型变更数。
两组共同保留细胞的 MS4A1 阳性状态均无变化。分群一致性和模型直调一致性不代表注释准确率。

### Reproduce · 复现

Use the [manual Mac environment](INSTALL.md#english) with
`.venv` active, from the repository root. Obtain the files from 10x under
their terms. Check the original downloads with `shasum -a 256` before extracting
PBMC 3k. Keep data, output and screenshots outside the repository.
Only the second test needs [both trusted reference models](PBMC_REFERENCE.md).
Use new output paths and the sample names below. Replace the two input paths.

请先按[手动安装步骤](INSTALL.md#中文)激活环境，核实下载校验值并解压第一份数据。
第二组要预先准备两套可信参考模型。替换输入路径，保留样本名，使用尚不存在的输出目录。
前两组命令检查当前默认流程，后两组检查历史回放。可追加 `--language en` 再用新目录复测。
报告可能含本地信息和项目数据，请勿上传。

```bash
python scripts/validate_project_userflow.py --input /path/to/filtered_gene_bc_matrices/hg19 \
  --sample-name public_pbmc3k --output "$HOME/check-pbmc3k"
python scripts/check_benchmark.py pbmc3k "$HOME/check-pbmc3k/validation.json"

python scripts/validate_project_userflow.py --input /path/to/nextgem.h5 \
  --sample-name public_cite5k --pbmc-reference --output "$HOME/check-nextgem"
python scripts/check_benchmark.py nextgem "$HOME/check-nextgem/validation.json"

python scripts/validate_project_userflow.py --input /path/to/filtered_gene_bc_matrices/hg19 \
  --sample-name public_pbmc3k --qc-method strict_adaptive --output "$HOME/check-pbmc3k-legacy"
python scripts/check_benchmark.py pbmc3k "$HOME/check-pbmc3k-legacy/validation.json" --profile legacy

python scripts/validate_project_userflow.py --input /path/to/nextgem.h5 \
  --sample-name public_cite5k --pbmc-reference --qc-method strict_adaptive --output "$HOME/check-nextgem-legacy"
python scripts/check_benchmark.py nextgem "$HOME/check-nextgem-legacy/validation.json" --profile legacy
```

The [checker](../scripts/check_benchmark.py) uses the selected [baseline](PBMC_BASELINES.json),
never a best match. Regenerate old reports lacking these fields. `validation.json`
records the actual QC method, applied parameters (including seeds), environment
(Python, OS, architecture, package versions, numeric thread settings, checkout
commit and tracked changes; null outside Git), input and model hashes, and
ID-sorted SHA-256 digests. Cluster IDs and the label-independent partition
are checked separately. Intermediate floating-point graph weights are diagnostic.
The [regression workflow](../.github/workflows/pbmc.yml) runs weekly, on demand
and on relevant PRs. It checks downloads before use and publishes no project files.

校验器默认只认当前基准，历史结果须指定 `--profile legacy`。缺字段的旧报告需重新生成。
`validation.json` 记录实际 QC、参数与随机种子、系统和软件包版本、提交与修改状态
（无 Git 时为空）、输入和模型摘要、按细胞编号排序的摘要。簇编号与不依赖编号的分区分开核对。
新步骤的 `step_results` 保存运行时环境，导出参数时见 `parameters.json`；
旧步骤不会补写。每周、手动或相关 PR 自动复测两种策略，下载先验校验值，不上传项目。

<details>
<summary>SHA-256 and analysis settings · 校验值与参数</summary>

- PBMC 3k archive: `847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5`
- Next GEM H5: `0730b09648e7179316657e99e955dd0a079e5f4244b6a0912cb79a3bafb8809c`
- Immune_All_High: `a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448`
- Immune_All_Low: `290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502`
- Both profiles: 30 float64 PCs, 15 exact neighbors, 1 search job, Leiden resolution 0.5, seed 0, 2 iterations.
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
