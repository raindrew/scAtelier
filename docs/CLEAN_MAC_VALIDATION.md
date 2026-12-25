# Standalone macOS Installation Checks

Reviewed: 2026-11-11. GitHub/macOS target only; no App Store work or publication.

## Scope

The owner returned evidence from an M2 Pro MacBook Pro with 16 GB RAM and
macOS 26.6.2. Core desktop functionality was exercised on the independent
machine after the owner allowed the app to open. The system blocked the separate
diagnostic launcher, so the empty-environment self-check did not run there.
The second Mac already had development tools; a clean OS and default
Gatekeeper launch remain unverified. See [M2 Pro acceptance](M2PRO_ACCEPTANCE.md).

`scripts/validate_clean_install.py` creates a fresh copied `.app`, user HOME,
configuration/cache locations and working directory. It launches the actual
compiled executable with an allowlisted environment and only system directories
on PATH: no inherited Python/Conda paths, model keys or personal app settings.
It runs the offline synthetic scientific workflow and optional native WebGL
render/pixel check. Frozen self-check verifies that key scientific/GUI modules
originate inside the bundle, not in the developer's installed packages.

The driver compares all installed/source bundle file hashes and checks symlinks.
Application execution must not modify its installed bundle. A read-only
Gatekeeper assessment is recorded separately; rejection of an ad-hoc local build
is not hidden or converted into notarization approval. No security controls are
disabled, no signing/notarization is requested, and nothing is uploaded.

```bash
python scripts/validate_clean_install.py \
  --app /absolute/path/to/scAtelier.app \
  --output /tmp/scatelier-fresh-install-check --with-gui
```

The driver requires a fresh output directory. Completed evidence and screenshots
are archived under `validation_runs/2026-11-09-runs/final/clean_install/`.
Inspect `complete`, `self_check`, `gatekeeper` and `fresh_os_or_other_mac_tested`
separately. A module registry check is not a functional validation of every
advanced backend, a paid LLM connection or optional external R installation.
If Gatekeeper assessment times out, it is recorded as `not_completed` rather
than approved. Successful functional checks remain distinct from that unresolved
platform-trust assessment and from an unperformed clean-OS acceptance.

The current compiled inspection bundle requires Apple Silicon and macOS 15 or
newer: its Qt 6.11 native bindings declare that floor. This was found by auditing
the actual Mach-O load commands, not inferred from the bootloader alone. The app
previously advertised macOS 12 incorrectly; its Info.plist floor is now 15.0.
This is a binary requirement, not proof that macOS 15 has already been tested.
The source package's possible compatibility with other dependency builds is separate.

An owner-operated offline kit is stored at
`validation_runs/2026-11-09-runs/final/clean_mac_kit/`. It includes the exact app,
public PBMC counts, checksums, a system-shell launcher requiring no Python install,
and a short manual workflow checklist. The launcher rejects older macOS/Intel,
uses fresh user/cache directories, records basic hardware/OS without serial
numbers, and runs the actual frozen self-check when the OS permits it. No remote
access or passwords are required. The returned manual workflow does not
substitute for the blocked independent-machine automated check.

## Remaining Clean-Mac Acceptance

On an independent supported Apple Silicon Mac or clean guest OS:

1. Download/copy the exact app artifact with a recorded hash and follow its actual
   first-launch/Gatekeeper prompts without globally disabling platform security.
2. Start without a developer Python/Conda installation or personal settings;
   verify the native main window, white/glass controls and bilingual layout.
3. Create a project, import the public sample, perform the core workflow, review
   markers/name cells, export, quit/reopen and move the project folder.
4. Verify failed reruns preserve valid results and that read-only inputs remain
   unchanged. Check resource use and the oldest claimed macOS version.
5. Record external R/model/network requirements and tested hardware explicitly;
   do not imply Intel/all macOS compatibility without those tests.

This separates practical local evidence from an unperformed external acceptance.
It does not change the separate artifact-specific third-party distribution review.
