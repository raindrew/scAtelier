# scAtelier 中文入门

[English](../README.md) · [功能与验证范围](FEATURES.md) · [已知限制](../CHANGELOG.md) · [参与开发](../CONTRIBUTING.md)

scAtelier 是面向 Mac 的单细胞 RNA 测序分析桌面软件。你可以从 10x 或 H5AD 数据开始做质控、聚类、标记基因分析和细胞注释，也可以在同一张图上搜索基因，复核自动注释。界面和页内指南支持简体中文和英语。

**科研测试版，仅提供源码。** 推荐使用 Apple Silicon Mac 和原生 ARM64 Python 3.13。不是双击即可安装的签名应用，未验证 Intel Mac 或所有 macOS 版本，不用于临床决策。

![在模拟项目中搜索 MS4A1，表达细胞高亮，其他细胞显示为灰色](workspace-demo.png)

## 安装与第一次运行

下载并解压源码，或克隆仓库。在“终端”输入 `cd` 和一个空格，把含有 `pyproject.toml` 的文件夹拖入终端并回车。逐行运行：

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt ".[full]"
python -m pip check
scatelier demo "$HOME/scatelier-demo"
scatelier studio
```

首次安装约需下载 660 MB 的依赖。看到 `No broken requirements found` 表示依赖关系完整，不代表已排除安全风险，详见[已知安全公告](../SECURITY.md)。演示本身在本地完成，无需 R、模型、外部数据或 API 密钥。

1. 选择 **首页 → 打开项目**（Home → Open Project），在个人主目录中选择刚生成的 `scatelier-demo` 文件夹。
2. 进入 **聚类与降维**（Cluster & Embed），在顶部搜索 `MS4A1`，再试 `CD3D` 和 `LYZ`。切换基因时，应看到高亮的细胞群随之变化。
3. 打开 **寻找标记基因** 和 **细胞注释**，对照多个标记基因检查候选标签。单个基因表达不能独立证明细胞类型。

演示从 720 个模拟细胞开始，表达模式是预设的，质控后细胞数会减少。演示不执行双细胞去除和批次校正。它只用来熟悉操作，不能衡量真实数据的注释准确率。

**下次启动：** 回到同一个源码目录，运行 `.venv/bin/scatelier studio`。不必重新安装，也不必再次生成演示。

也可将一个项目文件夹或其中的 `project.scatelier` 拖入窗口。在系统目录对话框中输入路径后，先按回车进入目录，再选择。内存分析的每个分支通常保留最新和过滤前的检查点；旧运行记录中的中间检查点可能已清理。比较不同参数前，先创建分支以保留当前状态。

使用两套 PBMC 参考模型时，可切换细胞大类、亚型和逐细胞明细。得分上限只筛选视图，导出仍包含当前表的全部行。模型得分不是校准概率，请复核稀有标签和版本警告。旧项目需在分支中重跑相应步骤才能生成新增图表。双细胞预测为空表示未检测或无有效结果，不代表单细胞。

## Linux 测试环境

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

## 常见问题

| 现象 | 处理 |
| --- | --- |
| 找不到 `python3.13` | 安装 Python 3.13 后重新打开终端。用 `python3.13 -c "import platform; print(platform.machine())"` 确认输出为 `arm64`。 |
| 安装时报编译器缺失 | 运行 `xcode-select --install`，完成安装后重试依赖安装和检查。 |
| 下载超时 | 保留现有环境，在同一终端运行 `python -m pip install --timeout 120 --retries 5 -c packaging/macos/requirements.txt ".[full]"`，完成后重新运行 `python -m pip check`。 |
| 找不到 `scatelier` | 确认当前目录包含 `.venv`，重新运行 `source .venv/bin/activate`。 |
| 演示目录已存在 | 直接打开原来的项目，或换一个未使用的文件夹名。创建演示不会覆盖已有目录。 |
| 进度暂时停在某一步 | 首次运行时部分计算库会初始化。若出现错误，查看终端最后的错误信息或页内运行记录。 |

## 使用自己的数据

- 在首页新建单独的项目文件夹，在 **项目设置** 导入 10x 文件夹、10x HDF5 或 H5AD。保留原始计数和样本、供者对应关系。先检查质控结果，再决定过滤阈值。
- 比较不同参数前，先保存分析分支。换电脑或升级前，备份整个项目文件夹和原始输入。按需读取模式还依赖外部源文件；结果 ZIP 不能替代项目备份。
- 老项目若没有过滤前的检查点，需回到过滤前的分支或重新导入原始数据。无法验证来源的参考分群请在新项目中重算。
- [人 PBMC 参考注释](PBMC_REFERENCE.md)另需可信来源的模型；SoupX、CellChat 等 R 工具需另外安装。大数据的[抽样参考与投影](MILLION_CELL_VALIDATION.md)不等于全细胞聚类。
- 默认离线帮助不需要账号。PubMed 检索另需确认联网发送检索词。启用外部 AI 后，问题和项目上下文可能发送给服务商。请先阅读[隐私说明](../SECURITY.md)。不要在反馈中上传患者资料、密钥、私人路径、完整项目或未脱敏日志。

研究中请记录版本或提交编号、分析参数和参考资源，并引用 [scAtelier](../CITATION.cff) 及实际使用的算法。项目代码采用 [MIT 许可](../LICENSE)，[第三方依赖与资源](../THIRD_PARTY_NOTICES.md)各自的许可仍然适用。
