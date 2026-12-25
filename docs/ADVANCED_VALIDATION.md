# 多样本设计、污染校正与大数据浏览

日期：2026-11-02。本轮不建远程仓库、不发表、不构建签名发行包。

最终检查：实际项目目录中 129 项自动化测试全部通过；核心代码、测试和新增验证脚本
静态检查通过。中英文正式界面均完成全量浏览、基因高亮、非空画布和正常退出检查。
两份分析项目已重开，供者列、配对、分组及细胞类型参数恢复正确。

## 用户入口

- 多样本：项目设置支持 CSV，必需列 `sample,path,group,donor`。一行代表独立捕获，
  同一供者可有多行。可增加年龄、批次等协变量列及每行 `raw_data_path`。
- 差异表达：选择患者/供者列、两组和细胞类型；同一个体跨条件时勾选配对。
  协变量和不完整配对处理收在高级选项，默认不静默删除配对。
- 污染校正：QC 的“环境 RNA 污染校正（可选）”，在过滤/标准化之前运行。
  必须使用同一捕获的未过滤滴矩阵；只有 filtered 数据时明确拒绝，不伪造校正。
- 大数据：超过 512 MB 的单个 H5AD 默认按需打开；从注释或亚群页进入交互浏览。
  大于等于 50,000 个细胞使用本地 WebGL，不抽样；搜索基因后其余细胞显示灰色。
  初次读取 CSR 基因仍需扫描磁盘，后台执行；最近 8 个查询缓存。CSC 可直接按列读取。

样本表例子（路径可相对 CSV）：

```csv
sample,path,group,donor,age,raw_data_path
P1_core,core_filtered.h5,core,P1,52,core_raw.h5
P1_peri,peri_filtered.h5,peri,P1,52,peri_raw.h5
P2_core,p2_core_filtered.h5,core,P2,60,p2_core_raw.h5
P2_peri,p2_peri_filtered.h5,peri,P2,60,p2_peri_raw.h5
```

配对模型中，年龄若在同一供者内不变，通常与供者项冗余；不要重复添加。
细胞级补充注释 CSV 的第一列须为精确细胞 ID，覆盖所有输入细胞，按 ID 合并而非行顺序。

## 真实数据结果

### 10x PBMC1k / SoupX

使用 [10x 官方 1k PBMC v3 数据集](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
的 raw 与 filtered H5，官方许可为 CC BY 4.0，单一健康供者的 1,222 个细胞。

- SoupX 1.6.2 自动估计 rho = 0.01，固定随机种子 0。
- 总 counts 从 9,235,144 降至 9,142,408，扣除 92,736（约 1.004%）。
- 保留 `counts_original`，校正值为非负整数，未增加任何基因/细胞的 counts。
- 自动重新计算 QC，1,222 个细胞全部保留在预览中，140 个被标记待复核。
- 保存每细胞污染比例、背景谱、方法版本、日志及汇总；失败不提交部分校正。
- 这证明真实原始/过滤矩阵匹配和校正链路可用，不证明污染真值或校正后注释准确率。
  多捕获路径隔离有防护测试，本轮真实 SoupX 数据仅覆盖一个捕获。

## 可追溯与重开

按需项目保留原 H5AD 和元数据 CSV 的外部路径；移动这些文件后需重新指定来源。

复查脚本：`scripts/validate_advanced_workflows.py`、`scripts/validate_large_browser.py`。
所有输入在运行前后核对 SHA-256；不写入原始文件。配对统计使用真实 PyDESeq2，
没有声称与 R DESeq2 做了独立数值一致性验证。

## 依据

- [SoupX 官方实现](https://github.com/constantAmateur/SoupX)：自动估计失败时不强制接受。
- [PyDESeq2 官方示例](https://pydeseq2.readthedocs.io/en/stable/auto_examples/plot_minimal_pydeseq2_pipeline.html)：公式设计与显式 contrast。
- [AnnData 稀疏磁盘接口](https://anndata.readthedocs.io/en/stable/generated/anndata.io.sparse_dataset.html)。
- [Plotly 性能说明](https://plotly.com/python/performance/)：Scattergl / WebGL。
- [Qt QWidget 样式所有权](https://doc.qt.io/qt-6/qwidget.html#setStyle)：不把临时样式对象交给不持有它的窗口。
