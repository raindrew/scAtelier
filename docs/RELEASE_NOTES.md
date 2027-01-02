# scAtelier v0.3.0-beta

[Download source ZIP / 下载源码](https://github.com/raindrew/scAtelier/archive/refs/tags/v0.3.0-beta.zip) · [Install or upgrade / 安装升级](INSTALL.md) · [Benchmarks / 真实数据基准](BENCHMARK.md) · [Changes](../CHANGELOG.md)

## English

**Source-only research prerelease for Apple Silicon Macs.** Use native
Python 3.13 and the supplied macOS constraints. The app reports `0.3.0b1`.
No signed app, binary installer, external model weights or study matrices
are attached. This release is not for clinical decisions.

### What changed since v0.2.0-beta

- **Before filtering**, review which populations might be lost, which
  cells were not tested for doublets and which labels change when the
  [neighborhood graph is rebuilt](REFILTER_GUARD.md). Priority flags are
  not instructions to delete cells.
- **When labels disagree**, inspect [individual evidence](LABEL_RELIABILITY.md)
  and [sample-level support](SAMPLE_REVIEW.md). Optional human immune
  atlas review compares monocyte and macrophage states and can withhold
  assignments. [SCimilarity mapping](EMBEDDING_ATLAS.md) is optional and
  uses a separate download. Review [probe coverage](LINEAGE_SCOPE.md) first.
- **For sparse granulocyte signals**, inspect the original label and the
  [additional reference](LOW_RNA.md) together. The gain on six held-out
  RNA studies was concentrated in skeletal muscle. There were new conflicts
  with monocyte/macrophage labels. A separate protein-sort blind test did
  not improve (51/103); the later 79/103 is a replay, not a new blind test.
- **For reproducibility**, review restored analyses after cancellation,
  compare the [two PBMC datasets](BENCHMARK.md) under default and historical
  QC, and check [assistant claims](LABEL_AND_CLAIM_REVIEW.md) against local
  records. The optional AI assistant remains experimental. No new model
  quality claim is made.

**Upgrade:** Back up the project and original inputs, then launch from the
newly extracted folder. Old desktop shortcuts and environments do not
automatically update. The Mac constraints pin Pillow 13.1.0 with no prior
exception. Read [security and privacy](../SECURITY.md) before enabling
external services. Review [attribution and model terms](../THIRD_PARTY_NOTICES.md).

## 中文

**仅面向 M 系列 Mac 的科研源码预发布版。** 使用原生 Python 3.13 及随附依赖约束。
应用内版本为 `0.3.0b1`。不提供签名应用、二进制安装包、外部模型权重或研究原始矩阵，不用于临床决策。

### 相比 v0.2.0-beta

- **过滤前**，检查哪些细胞群容易损失、哪些细胞没有双细胞预测，以及[重建邻接图](REFILTER_GUARD.md)后注释是否变化。优先复核不代表应当删除。
- **注释冲突时**，按[细胞](LABEL_RELIABILITY.md)和[样本](SAMPLE_REVIEW.md)复核证据。可选的人免疫图谱复核比较单核与巨噬细胞状态，证据不足时可以暂缓标注。先检查[探针覆盖](LINEAGE_SCOPE.md)；[SCimilarity](EMBEDDING_ATLAS.md) 默认关闭，需要另行下载。
- **粒细胞信号较弱时**，对照原始标签与[补充参考](LOW_RNA.md)。六组留出 RNA 数据的改善主要来自骨骼肌，同时新增了一些单核或巨噬细胞冲突。独立蛋白分选盲测未改善（51/103），后续 79/103 是回放，不是新盲测。
- **复核结果时**，查看取消后的分析恢复、[两组 PBMC 的新旧质控对照](BENCHMARK.md)，并用本地记录核对[助手提出的科研判断](LABEL_AND_CLAIM_REVIEW.md)。AI 助手仍属实验性功能，本版没有新的模型质量结论。

**升级：** 先备份项目及原始输入，再从新解压的源码目录启动。旧桌面入口及环境不会自动更新。
Mac 依赖固定为 Pillow 13.1.0，不再使用旧版例外。启用联网功能前请阅读[安全和隐私说明](../SECURITY.md)及[第三方引用与模型条款](../THIRD_PARTY_NOTICES.md)。
