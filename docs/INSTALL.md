# Install scAtelier v0.3.0-beta · 安装指南

[English](#english) · [中文](#中文) · [Release notes / 版本说明](RELEASE_NOTES.md) · [Privacy / 隐私](../SECURITY.md)

## English

**Source only, for research.** Use an Apple Silicon Mac with native
[Python 3.13](https://www.python.org/downloads/macos/), internet access for setup,
and at least 4 GB free for the installer (about 660 MB of downloads).
Keep separate space for projects and checkpoints. Intel and other Python
versions are outside this Mac installation test.

1. Get the [v0.3.0-beta source ZIP](https://github.com/raindrew/scAtelier/archive/refs/tags/v0.3.0-beta.zip) from
   [raindrew/scAtelier](https://github.com/raindrew/scAtelier/releases/tag/v0.3.0-beta).
   Verify the source and extract into a permanent, writable folder. Do not install over an older copy.
2. Double-click **scatelier.command** and type **y** followed by Return to install.
   A desktop shortcut and synthetic demo are optional. Return alone declines a prompt.
   Leave Terminal open while installing. The helper uses an isolated environment in
   `~/Library/Application Support/scAtelier`; it does not replace system Python.
3. Check **Help → About** for **0.3.0b1**. On Home, create the demo in a fresh
   location. Search **MS4A1** on **Cluster & Embed**, then close and reopen the
   project folder. [Walkthrough](../README.md#explore-the-demo).

**Upgrading:** Quit the old version and back up the whole project, including
branches, checkpoints and separately stored inputs. Open a copy first. Keep
on-demand sources accessible. Launch from the new source folder: an existing
desktop shortcut may still point to the old one. Do not move its target.
The helper preserves the previous environment if installation fails.
To revert, use the matching source and an untouched project backup. Do not
expect old results to acquire new evidence or parameters without a rerun.

**Troubleshooting:** This is not a signed Mac application. If blocked, check
the source and your organization's policy; never disable macOS protections.
For a trusted copy you may use the manual steps below instead. If compilation
fails for missing tools, install Apple's Command Line Tools with
`xcode-select --install`. Check network and disk space before retrying the
helper. For a manual install retry the failing pip step with
`--timeout 120 --retries 5`. Never share raw logs or projects publicly.

## 中文

**仅提供科研测试版源码。** 使用 M 系列 Mac 和[原生 Python 3.13](https://www.python.org/downloads/macos/)。
安装需要联网，首次下载约 660 MB，至少预留 4 GB；项目和检查点另计。Intel Mac 和其他 Python 版本不在这套安装验收范围内。

1. 从 [GitHub 发布页](https://github.com/raindrew/scAtelier/releases/tag/v0.3.0-beta)
   下载 [v0.3.0-beta 源码 ZIP](https://github.com/raindrew/scAtelier/archive/refs/tags/v0.3.0-beta.zip)。核实来源，解压到准备长期保留且可写的新文件夹，不覆盖旧版。
2. 双击 **scatelier.command**，输入 **y** 并回车安装。可选桌面入口和模拟项目，直接回车表示拒绝。安装时请勿关闭终端。
   独立环境在 `~/Library/Application Support/scAtelier`，不会替换系统 Python。
3. 在 **帮助 → 关于** 核对 **0.3.0b1**。从首页在新位置创建模拟项目，进入 **聚类与降维** 搜索 **MS4A1**，
   再关闭并重新打开项目文件夹。[演示步骤](README.zh-CN.md#试用演示项目)

**升级与回退：** 退出旧版，备份整个项目（包括分支、检查点）及外部输入，先打开副本。
按需读取的原文件须保持可访问。请从新版源码文件夹启动；已有桌面入口可能仍指向旧版，不要移动其目标目录。
安装失败时助手保留原环境。回退请使用相应旧源码和未改动的备份。旧结果不会自动补上新版证据或参数，建议在新分支重跑。

**安装失败：** 这是脚本，不是签名应用。若被拦截，先确认来源和所在机构要求，不要关闭系统保护。
可对可信源码使用下方手动步骤。若提示缺少编译工具，可运行 `xcode-select --install` 安装 Apple 命令行工具。
检查网络和空间后重新双击。手动安装超时可给失败的 pip 安装命令增加 `--timeout 120 --retries 5` 后重试。
不要公开原始日志和项目。

## Manual alternative · 手动安装（二选一）

Run in the folder containing `pyproject.toml`. Choose a **new** demo path.
在包含 `pyproject.toml` 的解压目录运行。演示项目路径必须尚不存在。

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade "pip>=26.2"
python -m pip install -c packaging/macos/requirements.txt ".[full]"
python -m pip check
scatelier --version
scatelier demo "$HOME/scatelier-demo-v030"
scatelier studio "$HOME/scatelier-demo-v030"
```

Next time: `.venv/bin/scatelier studio` in the same directory.
下次在同一目录运行该命令即可打开桌面。

Local demo and core analysis need no API key. Optional model downloads, R
packages, PubMed and external AI involve separate network access. Consult
[privacy](../SECURITY.md) and [third-party terms](../THIRD_PARTY_NOTICES.md) first.
本地演示和基础分析无需密钥。可选的模型下载、R 包安装、PubMed 和外部 AI 会联网，
请先查看隐私和第三方条款，勿发送受限数据。
