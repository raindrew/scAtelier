# Security and research privacy

scAtelier is a research beta. There is no supported stable release or
guaranteed patch schedule. Fixes are developed on `main`.

Do not post vulnerabilities, exploit details, tokens, patient information,
project archives, or unredacted logs in public issues or pull requests.
When the GitHub repository offers **Security > Report a vulnerability**,
use that private form. If the form is unavailable, request a private contact
without revealing any details. No public reporting inbox is configured yet.

In a private report, include the affected version or commit, platform,
expected and observed behavior, impact, and a minimal synthetic example.
Remove API keys, local paths, sample identifiers and sensitive metadata.
If a credential has been disclosed, revoke or rotate it at the provider.

The Checks workflow runs a checksum-pinned Gitleaks CLI against the history
reachable from the tested revision, with values redacted in logs. This is a
post-push check, not push protection. Inspect staged changes before sending
them to GitHub. A passing scan cannot rule out private research information.

## Research data

Only open projects, plugins, reference models and datasets from trusted sources.
Model deserialization may execute code. Project folders, backups and exported
results can contain cell identifiers, sample labels, local paths and free text.
Keep them outside source control. Use synthetic or public data in CI and issues.

The demo and offline guidance do not require a provider account. When using an
external AI provider, the request may contain your question, recent conversation
history, project name, cell type labels, metadata column names, step summaries,
quality flags and recent results. These can reveal study details even without a
count matrix. Check the provider, endpoint, retention policy and your study's
data-use rules first. Do not send identifiable or restricted data.

Changing the provider clears the manually entered key. Plans cannot configure
external AI destinations. Switching projects or branches clears the assistant
transcript. Project summaries filter obvious local paths, not all identifiers.
The PubMed search is a separate network action: the desktop asks before sending
the displayed query to NCBI, even when using the offline helper. Optional model
downloads and R package installation also need network access.

The assistant analysis step can save prompts and replies inside a local project.
The standard result snapshot retains only its status. Step and retry diagnostics
are summarized as counts in the snapshot. Never assume that copied
files, metadata, optional scripts, logs or prior exports are anonymous.

## Known dependency advisory (2026-12-29)

The Apple Silicon constraints include Pillow 13.0.0. GitHub lists
[GHSA-rr9w-vmjp-9cg9](https://github.com/advisories/GHSA-rr9w-vmjp-9cg9)
for ImageMath integer operations without listing a patch. The
[Pillow maintainer advisory](https://github.com/python-pillow/Pillow/security/advisories/GHSA-rr9w-vmjp-9cg9)
names 13.1.0 as fixed, but the [PyPI release index](https://pypi.org/project/pillow/#history)
did not offer that version at review time. The pinned version remains affected.
The application source has no direct use of ImageMath. This does not rule out
indirect exposure, including through extensions. Avoid untrusted images and
plugins. Recheck the upstream advisory before release and retest a fixed build
when available. This finding has not been suppressed in the audit.

### Source beta decision

**CVE-2026-137940 remains open.** This is risk acceptance, not a fix.
Only the 0.1.0 research source beta may proceed with this exact pin, finding
and visible warning. The standard command `python scripts/check_dependencies.py`
still fails. The Checks workflow opts into `--source-beta` on branches and
the exact `v0.1.0-beta` tag; other version tags use the strict check.
This is not approval for a stable release, binaries or a visibility change.

Keep the repository alert open and monitor GitHub and PyPI daily. Reassess
**before 2027-01-31 UTC**. The exception fails closed on expiry, missing
coverage, additional findings, severity above medium, changed version range,
published patch information, a newer non-yanked stable release, unavailable
upstream checks or direct ImageMath references in application Python sources.
When a fix appears, review it, update the constraints and inventory together,
remove the exception and rerun the strict audit, clean installation,
image/export checks and real-data workflows. Never dismiss the alert to pass CI.

**中文：** 当前固定版本仍受影响，暂未发现应用直接调用相关接口，但不排除间接风险。
仅对 0.1.0 科研源码测试版限时接受此风险，保留告警，持续跟进修复。只使用可信的图片、
插件、模型和项目。请勿在公开反馈中附上密钥、原始数据、项目目录或未脱敏的日志。
