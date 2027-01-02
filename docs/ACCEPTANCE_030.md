# v0.3.0-beta cross-check / 三方逐细胞核对

This is a retrospective replay of public research data, not a new blinded
validation or a release. Separate **reproducibility**, **agreement with an
external proxy**, and **post-fix regressions**. The reference data were
not inputs to filtering or annotation. No individual records are published.

这是已有公开研究数据的回放，不是新盲测或新版发布。分别报告原版一致性、
与外部标签的符合情况及修复后回归。外部标签仅供评估，不用于决定去留或注释。

## Matching / 匹配

Compare tag `v0.3.0-beta` (`e179839`) on macOS arm64 with two independent
Linux x86-64 reports. Match unique dataset, capture and original cell ID,
including suffixes, before QC; use the study IDs for plate data. Reject
duplicates and count unmatched keys before restricting to retained cells.
Treat missing outputs as unavailable, not negative. See [benchmark inputs
and parameters](BENCHMARK.md), [protein contrasts](PROTEIN_REVIEW.md) and
[sorted data](LOW_RNA.md). Desktop replay uses Qt test events, not physical clicks.

| Input | Original cells | Evidence |
| --- | ---: | --- |
| PBMC 3k | 2,700 | All three, default and legacy |
| Next GEM PBMC 5k | 5,527 | All three, default and legacy |
| GSE284727 Po4C4 | 7,786 | All three, default |
| GSE284727 Po1C3 | 11,984 | Mac and one Linux report |
| GSE149938 | 7,643 | Mac and the other Linux report, annotation only |

The common inputs total **16,013**, not 35,640. No missing or extra cell
keys or mismatched QC, doublet, retention or final label decisions for the
matched default runs. Cluster memberships agreed (ARI 1); cluster numbers
and UMAP coordinates need not match. The four PBMC runs retained 2,642 /
2,528 and 4,326 / 4,238. All 72,000 cluster-gene rows aligned. Scores,
log fold changes, detection fractions and both p-values agreed within
absolute 1e-7 and relative 1e-6 tolerances. This is not bitwise identity.

三方共有 16,013 个输入，另两组只能两方核对。按原始编号匹配，不能用行号、
聚类数字或 UMAP 坐标代替。在相同流程下，三组默认结果的去留、双细胞判定和最终
标签均一致。一次 PBMC 3k 界面测试使用不同注释方法，产生 2,032 个标签文本差异；
同方法复跑后 2,642 个保留细胞全部一致。一次界面测试有 4 个双细胞分数差异，
未改变判定。Po4C4 的细胞周期在两版 Scanpy 下默认和固定阈值分别有 4 和 26 个差异；
以双精度单独计分后，本机复跑与对应云端记录一致，不改主表达矩阵。

## Accuracy and selection / 准确性和选择偏倚

Next GEM protein contrast: 5,234 assigned and 293 indeterminate. Of those
assigned, QC excluded 1,066 and doublet filtering another 76. Default PBMC
annotation matched 3,934/4,092 retained (96.14%; macro F1 0.942), but only
3,934/5,234 original (75.16%). There were 15 Unknown calls among retained
assigned cells. A high model score is not calibrated correctness. The
immune transfer comparison matched 3,943/4,092. QC alone removed 923/3,041
T-like versus 83/1,371 monocyte-like cells.

在 Po4C4 和 Po1C3 的单标签 NK 样细胞中，自适应 QC 分别排除 43/137 和
121/487，固定阈值为 22/137 和 58/487，均不含后续双细胞排除。两组蛋白
DC2 样细胞分别为 17 和 38 个；默认多组织注释仅给大类，其中分别有 13 和 0 个
被标为树突细胞。Po1C3 有 33 个未知，4 个单核，1 个已排除。小样本蛋白门控
不是确诊亚型。RNA 谱系提示仅用于比较分支，不能直接证明误删。

## Tag sensitivity / 双细胞交叉核对

Use the same HTO-only input, mapped tags, seed 42 and 0.99 quantile.
Changing Seurat CLR margin alone changed 1,351/7,786 and 1,529/11,984
reference assignments. Reversing the two tag-order conventions within
each margin changed none. Compare each reference separately, excluding
Negative and unassigned labels. The following denominators are **tested**
cells of each tag class; default RNA calls only.

| Capture | CLR margin | Multi-tag not called | Single-tag removed by doublet filter |
| --- | ---: | ---: | ---: |
| Po4C4 | 1 | 1,279/1,587 | 48/5,574 |
| Po4C4 | 2 | 918/1,194 | 76/5,482 |
| Po1C3 | 1 | 2,320/2,335 | 0/7,908 |
| Po1C3 | 2 | 1,328/1,342 | 1/8,587 |

多标签漏检仍高。单标签冲突不是证实的误删。同标签双细胞和环境信号都可能干扰。
在 Po1C3、margin 1 下，若再删除所有候选，将多排除 367 个多标签和 82 个单标签；
其中优先复核子集分别为 80 和 8。此结果不支持默认扩大删除范围。新交叉表把
未检测、未命中、实际排除和优先复核分开；质控复核投影不算作共表达检出。

## Post-fix replay / 修复后回放

On GSE149938, the optional [rare review](RARE_IMMUNE.md) changed 300/7,643
labels (295 in the neutrophil group including precursors and 5 in NK).
Mature sorted granulocyte matches rose from 1/103 to 79/103; other-lineage
conflicts rose from 18/5,229 to 23/5,229. Of the remaining mature cells,
23 were called monocytes and one fibroblasts. On Next GEM the change
affected 0/4,326 rare-review labels. Do not pool precursors or unresolved
cells with the mature positives or count them as negatives.

修复后仅在符合条件的人免疫通用稀有复核中增加粒细胞证据。成熟分选细胞符合数
提高，但增加了 5 个 NK 冲突。默认流程未因此改判。上述改善来自回放，
不能推断其他组织、疾病或测序平台有同等表现。
