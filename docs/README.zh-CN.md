# scAtelier 中文入门

[English](../README.md) · [真实数据基准](BENCHMARK.md) · [功能与验证范围](FEATURES.md) · [已知限制](../CHANGELOG.md) · [参与开发](../CONTRIBUTING.md)

scAtelier 是面向 Mac 的单细胞 RNA 测序分析桌面软件。你可以从 10x 或 H5AD 数据开始做质控、聚类、标记基因分析和细胞注释，也可以在同一张图上搜索基因，复核自动注释。界面和页内指南支持简体中文和英语。

**Apple Silicon Mac 科研源码测试版。** 本地分析无需账号，不用于临床决策。请先阅读[尚未修复的 Pillow 公告和隐私说明](../SECURITY.md)。

![在模拟项目中搜索 MS4A1，表达细胞高亮，其他细胞显示为灰色](workspace-demo.png)

## 安装与第一次运行

1. 在 M 系列 Mac 上安装[原生 Python 3.13](https://www.python.org/downloads/macos/)，预留至少 4 GB 空间，首次约下载 660 MB。
2. 选择 **Code → Download ZIP**，核实来源后解压，移到准备长期保留的位置，双击 **`scatelier.command`**。
3. 在终端输入 **y** 并回车确认安装。之后可选择创建桌面入口、打开模拟项目。直接回车表示拒绝当前选项。

助手只在当前用户的 `~/Library/Application Support/scAtelier` 下创建分析环境，不改系统 Python。失败后重新双击即可重试，旧环境会保留。桌面入口依赖原源码目录，请勿移动或删除它。此入口是脚本，不是签名应用；若被 macOS 拦截，先核实来源并查看下方手动步骤，不要关闭系统保护。

<details>
<summary>手动安装（使用独立的 .venv 环境）</summary>

下载并解压源码，或克隆仓库。在“终端”输入 `cd` 和一个空格，把含有 `pyproject.toml` 的文件夹拖入终端并回车。逐行运行：

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt ".[full]"
python -m pip check
scatelier demo "$HOME/scatelier-demo"
scatelier studio "$HOME/scatelier-demo"
```

手动安装后，下次在源码目录运行 `.venv/bin/scatelier studio` 即可。依赖检查通过不代表没有安全风险。

</details>

## 试用演示项目

1. 如果安装时已生成演示，请在 **首页 → 打开项目** 中选择已有项目。否则，在首页点击 **用 720 个模拟细胞体验分析**，选择保存位置。软件会新建独立的 `scAtelier Demo` 文件夹并打开 MS4A1 高亮图，不覆盖已有目录。
2. 进入 **聚类与降维**（Cluster & Embed），在顶部搜索 `MS4A1`，再试 `CD3D` 和 `LYZ`。切换基因时，应看到高亮的细胞群随之变化。
3. 打开 **寻找标记基因** 和 **细胞注释**，对照多个标记基因检查候选标签。单个基因表达不能独立证明细胞类型。

演示从 720 个模拟细胞开始，表达模式是预设的。演示不执行双细胞去除和批次校正。它只用来熟悉操作，不能衡量真实数据的注释准确率。

分析自己的数据时，**下一步** 只切换页面，不自动执行分析。质控和双细胞检测只做标记，**细胞过滤** 才会排除细胞。首页显示实际保留和排除数量，展开 **分析记录** 可查看步骤和输出位置。

在分析页打开 **AI 助手 → 解读结果**，或直接问“如何解读质控结果？”。
解读在本机读取运行记录，无需 API 密钥，也不重新运行分析。
搜索基因后，可对照表达值大于零的细胞与其余有读数的细胞中，最常见标签各占多少。
这是已有标签的分布，不是注释准确率。

## 真实数据表现

桌面默认使用自适应质控（`adaptive`）。复现历史结果时，才选择严格自适应（`strict_adaptive`）。

| 数据 | 质控 | 导入 | 保留 | 簇数 | MS4A1 阳性 |
| --- | --- | ---: | ---: | ---: | ---: |
| 10x PBMC 3k | 当前默认 | 2,700 | 2,642 | 8 | 412 |
| 10x PBMC 3k | 历史回放 | 2,700 | 2,528 | 6 | 397 |
| 10x Next GEM PBMC 5k（RNA） | 当前默认 | 5,527 | 4,326 | 12 | 404 |
| 10x Next GEM PBMC 5k（RNA） | 历史回放 | 5,527 | 4,238 | 10 | 397 |

这些 M 系列 Mac 对照验证的是可复现性，不是注释准确率。MS4A1 阳性不等于 B 细胞。另一次 8 位供体对照发现，自适应质控提高了留存细胞的注释准确率，但也会过滤掉更多原本可正确注释的细胞。详见[基准、复现步骤和适用边界](BENCHMARK.md)。

`main` 分支会在新步骤中记录执行环境和分析参数。勾选参数导出后，可在结果 ZIP 的 `parameters.json` 中查阅。旧项目未记录的环境不会用当前版本倒填。

## 项目与参考注释

也可将一个项目文件夹或其中的 `project.scatelier` 拖入窗口。在系统目录对话框中输入路径后，先按回车进入目录，再选择。内存分析的每个分支通常保留最新和过滤前的检查点；旧运行记录中的中间检查点可能已清理。比较不同参数前，先创建分支以保留当前状态。

使用两套 PBMC 参考模型时，可切换细胞大类、亚型和逐细胞明细。得分上限只筛选视图，导出仍包含当前表的全部行。模型得分不是校准概率，请复核稀有标签和版本警告。旧项目需在分支中重跑相应步骤才能生成新增图表。双细胞预测为空表示未检测或无有效结果，不代表单细胞。

<details>
<summary>Linux 测试环境</summary>

桌面版的目标平台仍是 macOS。Linux 测试需要图形桌面，不要使用 Mac 的依赖约束文件。先在源码目录运行第一行，只检查、不安装。若提示缺少编译器或 Python 头文件，补齐后重新检查，再继续。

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

Debian 13 自带的 Python 3.13 可通过 apt 补装 `build-essential python3.13-dev python3.13-venv`。图形界面可能还需要 `libegl1 libopengl0 libxkbcommon-x11-0 libxcb-cursor0`，中文字体可安装 `fonts-noto-cjk`。编译环境检查通过不代表图形界面已经可用。

可用 `scatelier studio /path/to/project.scatelier` 打开可信的本地项目。
Linux 用户如需双击打开，可在已安装的环境中运行 `scatelier register-desktop`（需要 `xdg-utils`），
再在文件管理器的“打开方式”中选择 scAtelier。仅注册当前用户的启动项和文件类型，不强制更改默认程序。移动环境后需重新注册。

</details>

## 常见问题

| 现象 | 处理 |
| --- | --- |
| 找不到 `python3.13` | 安装 Python 3.13 后重新打开终端。用 `python3.13 -c "import platform; print(platform.machine())"` 确认输出为 `arm64`。 |
| 安装时报编译器缺失 | 运行 `xcode-select --install`，完成安装后重试依赖安装和检查。 |
| 下载超时 | 双击安装助手重试。若用手动方式，在同一终端重试依赖安装，之后重新运行 `python -m pip check`。 |
| 找不到 `scatelier` | 双击安装不需要输入命令。若用手动方式，确认当前目录包含 `.venv`，重新运行 `source .venv/bin/activate`。 |
| 演示目录已存在 | 直接打开原来的项目，或换一个未使用的文件夹名。创建演示不会覆盖已有目录。 |
| 进度暂时停在某一步 | 首次运行时部分计算库会初始化。若出现错误，查看终端最后的错误信息或页内运行记录。 |

## 使用自己的数据

质控预览分开显示低值、高值和无效值。同一细胞可能命中多项，“仅因 RNA 高值标记”是去重后的细胞数。可在分支中关闭总计数与基因数上限，对比后再决定是否过滤。模型训练环境与本机版本的差异单独提示，不等于细胞注释失败。

结果归档默认随参数快照生成 `Methods.zh-CN.md` 和 `Methods.en.md`，覆盖已记录的导入至注释步骤，不代写全部下游分析。请核对警告、补充实验设计和引用，旧项目缺失字段标为 `?`。压缩包中的其他文件可能含标识符，分享前请检查。

- 在首页新建单独的项目文件夹，在 **项目设置** 导入 10x 文件夹、10x HDF5 或 H5AD。保留原始计数和样本、供者对应关系。先检查质控结果，再决定过滤阈值。
- 比较不同参数前，先保存分析分支。换电脑或升级前，备份整个项目文件夹和原始输入。按需读取模式还依赖外部源文件；结果 ZIP 不能替代项目备份。
- 老项目若没有过滤前的检查点，需回到过滤前的分支或重新导入原始数据。无法验证来源的参考分群请在新项目中重算。
- 默认使用[跨组织标记集](GENERALIZATION.md)做探索性注释。可在“按簇复核”查看首选、备选和分差，尤其注意 T 与 NK、树突细胞与单核细胞。低分差会保留为未判定。
- [人 PBMC 参考注释](PBMC_REFERENCE.md)另需可信来源的模型。人免疫细胞可选[稀有类型复核](RARE_IMMUNE.md)，查看树突细胞、肥大细胞和浆细胞的标签变更与冲突。该模式可能增加误报，默认关闭。
- 在稀有类型复核中可选[组织参考](MYELOID.md)，比较 DC2、单核细胞和巨噬细胞。来源不确定时保留“通用”。一个独立肺队列中 DC2 精确率仅为 59%，请复核巨噬细胞标记。
- [逐细胞核对](PAIRED_VALIDATION.md)：对照 Linux 和 macOS，列明患病组漏注、固定基因数下限造成的损失和双细胞补检的误报代价。
- [DC2 证据复核](DC2_AUDIT.md)：查看有分歧或可能漏注的细胞。复核不会改写标签，不能把分歧直接当成误注，也不要只保留高支持组。
- [交叉验证](CROSS_CHECKS.md)与[分组实测](SENSITIVITY.md)：保守保护和跨组织复核均为可选。双细胞联合判定默认过滤，**混合拟合新增的判定除外**。此类细胞、复核候选和仅提示项默认保留。是否实际移除以过滤记录为准。
- [蛋白和样本标签验证](PROTEIN_REVIEW.md)：17 个患病样本文库。最后 8 个文库中，DC2 蛋白阳性命中从 83/95 到 84/95，双细胞未新增命中。并非独立供体验证，不能据此推断对其他组织普遍有效。
- [跨平台复核](CROSS_PLATFORM_REVIEW.md)：扩展到 19 个文库，双细胞仍有大量漏检。“优先复核”是普通候选的子集，默认保留。单文库完成标准化即可直接聚类。
- SoupX、CellChat 等 R 工具需另外安装。大数据的[抽样参考与投影](MILLION_CELL_VALIDATION.md)不等于全细胞聚类。
- 默认离线帮助不需要账号。PubMed 检索另需确认联网发送检索词。启用外部 AI 后，问题和项目上下文可能发送给服务商。请先阅读[隐私说明](../SECURITY.md)。不要在反馈中上传患者资料、密钥、私人路径、完整项目或未脱敏日志。

研究中请记录版本或提交编号、分析参数和参考资源，并引用 [scAtelier](../CITATION.cff) 及实际使用的算法。项目代码采用 [MIT 许可](../LICENSE)，[第三方依赖与资源](../THIRD_PARTY_NOTICES.md)各自的许可仍然适用。
