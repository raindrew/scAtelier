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

The demo, local result explanations and cross-step reviews do not require a model
account. The optional connection test sends a fixed sample action, not project
data or chat history. The test may incur usage charges. It does not run the action.

For [supported calculations](docs/RESEARCH_EVIDENCE.md), the desktop assistant
answers direct numerical questions locally by default. With a provider configured,
supported project questions asking for interpretation (including natural follow-ups
such as "Where did my cells go?") can send the current question and fixed choices
of measurements. This route sends no recorded values. For explicit external count
blocks, `/ask` or `问模型：` sends the question, manual and local arithmetic instead.
Neither route sends previous turns or a project summary, nor adds the exchange
to model history. Both transmit what you type. Unsupported questions may use
ordinary chat. These limits do not cover the separate analysis module.

For ordinary desktop chat, a model request includes the software manual, your question,
up to six recent model conversation messages (1,000 characters each), counts,
step identifiers/status, focused and latest results and a cross-step review.
The input profile is restricted to fixed categories for species, assay type
and count availability. It does not include custom labels or sample identifiers.
The automatic summary uses recorded aggregates, including short numeric mixed
cluster IDs, not the count matrix, barcodes, project name, free-text logs, file
paths, metadata columns or cell labels. Your own messages and previous replies
can still include such information. Even aggregates can reveal study details.
The chat input rejects some common credential formats before displaying them.
This cannot recognize every secret. Enter keys only in the Home settings key
field and rotate any key exposed in a chat or issue.
Check the provider, endpoint, retention policy and your study's data-use rules
first. Do not send identifiable or restricted data. A local Ollama endpoint
does not guarantee that its selected model is actually served offline.

The key entered on Home is session-only. Changing the provider clears it.
Plans cannot configure
external AI destinations. Switching projects or branches clears the assistant
transcript. A project revision change clears model history before the next turn.
The PubMed search is a separate network action: the desktop asks before sending
the displayed query to NCBI, even when using the offline helper. Optional model
downloads and R package installation also need network access.

The optional [transfer evaluation](docs/ASSISTANT_TRANSFER.md) has a separate
explicit live mode for two providers. Keep data, local response text and its
unblinding key outside version control. Never use private projects as fixtures.

The separate assistant analysis step (s20_llm) can construct different prompts
with metadata and save prompts and replies inside a local project. The desktop
chat summary limits above do not apply to that step.
The standard result snapshot retains only its status. Step and retry diagnostics
are summarized as counts in the snapshot. Never assume that copied
files, metadata, optional scripts, logs or prior exports are anonymous.

## macOS dependency update (2026-12-30)

The Apple Silicon constraints now pin PyArrow 26.0.1 for
[GHSA-9v8h-qqgm-4m35](https://github.com/advisories/GHSA-9v8h-qqgm-4m35).
Existing environments are not patched by a source checkout alone. After
updating, rerun the macOS installer or update PyArrow in the environment you use.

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
Only the two explicitly reviewed research source betas may proceed with this exact
pin, finding and visible warning. The standard command `python scripts/check_dependencies.py`
still fails. The Checks workflow opts into `--source-beta` on branches and
the exact `v0.1.0-beta` (0.1.0) and `v0.2.0-beta` (0.2.0b1) tags;
other version tags use the strict check. Mismatched package and tag versions
cannot use this exception. The original expiry is unchanged.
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
仅对 v0.1.0-beta 和 v0.2.0-beta 科研源码测试版限时接受此风险，原到期日不延长。
保留告警，持续跟进修复。只使用可信的图片、
插件、模型和项目。请勿在公开反馈中附上密钥、原始数据、项目目录或未脱敏的日志。
