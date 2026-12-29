# scAtelier 0.1.0 · macOS research beta

[Install from source](../README.md) · [中文安装说明](README.zh-CN.md) · [Known limitations](../CHANGELOG.md)

This is a **source-only** preview for Apple Silicon Macs. Use Python 3.13
with the included macOS constraints. No signed app, binary installer or online AI
service is required. The source includes scAtelier-fitted coefficients and
aggregate reference profiles, not raw study matrices or CellTypist weights.
See [reference sources and attribution](../THIRD_PARTY_NOTICES.md).

**Reanalysis:** the updated pair model may change individual doublet
calls. Use a new branch and compare the filter decisions. The priority
queue is for review, not automatic removal. See the [paired audit](CROSS_PLATFORM_REVIEW.md).

**复跑提示：** 双细胞评分已更新。请在新分支复跑，对照过滤记录核查实际删除项。
优先复核不等于确认双细胞。模型可能大量漏检，尤其是自动阈值覆盖率低的文库。

- Double-click `scatelier.command` to set up a user-local environment and try
  the optional demo. See [real-data checks and reproduction steps](BENCHMARK.md).
- Explore 10x or AnnData in English or Simplified Chinese. Save a project,
  compare analysis branches and recover prior results after a failed rerun.
- Check QC, inspect a UMAP, search for genes and review candidate cell types
  against markers. Try `scatelier demo "$HOME/scatelier-demo"` after installation.
- Review the [methods, optional dependencies and validation scope](FEATURES.md).
  Synthetic examples demonstrate the workflow. Agreement with an annotation
  backend is not independent biological validation. Sampled reference mapping
  is not full-dataset clustering.

Before trying an existing project, back up the **entire** project and its
original data. A results ZIP alone cannot restore an analysis. Use only trusted
inputs. Please report bugs with a synthetic example and remove sensitive details.
See [security and privacy](../SECURITY.md). For research only.

## 中文摘要

本版为 Apple Silicon Mac 的科研测试版，仅提供源码，不含签名安装包。推荐使用 Python 3.13。
源码含 scAtelier 拟合的系数及汇总参考特征，不含研究原始矩阵。可选的 CellTypist 权重需另行下载。
详见[参考资料与署名](../THIRD_PARTY_NOTICES.md)。
双击 `scatelier.command` 安装到用户目录，可选本地模拟项目。另见[真实数据基准与复现步骤](BENCHMARK.md)。项目支持保存、分支对照和失败恢复。
升级前请备份整个项目及原始输入。模拟数据与参考模型一致性检查均不能替代独立的生物学验证，不用于临床决策。

See the [clustering reproducibility check](ANNOTATION_RELIABILITY.md#cross-platform-check)
and [dependency advisory](../SECURITY.md). Review prior cluster-based results on a new
branch if you rerun clustering with the updated PCA precision and neighbor search.

请阅读[聚类复验范围](RELEASE_READINESS.md)与[已知依赖风险](../SECURITY.md)。
主成分精度和近邻搜索方式已更新，在新分支重跑时请重新复核按簇计算的结果。
