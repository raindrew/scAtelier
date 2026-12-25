# Packaging configuration for scAtelier desktop builds

This directory contains platform-specific PyInstaller specs and helper scripts.

Source distributions use an explicit project-file allowlist, not a dump of the
working folder. Temporary installation apps, validation outputs and user datasets
must not appear in the source archive. Verify the archive contents before sharing.

## macOS

The distribution target is GitHub source and, optionally, a macOS app attached to
GitHub Releases. Mac App Store submission/review is out of scope. Source sharing
does not require an Apple certificate. Direct app downloads still need Gatekeeper
launch testing and actual bundled-dependency review; signing/notarization is a
separate distribution choice, not a reason to start an App Store workflow.
Only the tested Apple Silicon environment is currently validated; do not label a
release as supporting Intel/all macOS versions without corresponding evidence.
The current inspection bundle requires macOS 15 or newer because its bundled
Qt 6.11 bindings have that native deployment target. Its Info.plist declares 15.0;
the bootloader's older target is not the whole app's compatibility floor. Recheck
the actual native components when changing the build environment. This declaration
does not substitute for testing the oldest supported OS.

Run from the repository root in an activated development environment:

```bash
python -m pip install pyinstaller
python scripts/third_party_inventory.py --include-r --strict \
  --output docs/THIRD_PARTY_INVENTORY.json --bundle-dir build/third_party_licenses
python -m PyInstaller --noconfirm packaging/macos/scatelier.spec
```

Use a fresh license-bundle directory. The specification verifies its original
texts/checksums and current inventory before including it in the local app.
`SCATELIER_LICENSE_BUNDLE` can point to a bundle collected elsewhere.

Output: `dist/scAtelier.app`, a local inspection artifact, not a cleared
public release. By default PyInstaller uses local ad-hoc signing on Apple Silicon.
For a separate distribution build, a maintainer with a valid certificate can supply
`SCATELIER_CODESIGN_IDENTITY` (full Developer ID Application identity in Keychain).
This does not submit the app for notarization. Verify nested signatures, hardened
runtime behavior, the notarized artifact and a fresh Mac download separately.
Check actual bundled native/Chromium components and applicable
license/source/relinking obligations before distributing it. See
`docs/PROVENANCE_AND_DISTRIBUTION.md`; metadata/text collection is not clearance.

For private ZIP inspection copies, archive only freshly built files, without
embedding Finder/resource-fork sidecars from the build workspace. Verify the
bundle's bytes, internal symlinks and local signature after extraction, rather
than relying on file checksums alone. Retain normal macOS security checks when
transferring or opening the copy. The M2 Pro return showed that two extracts
can have matching file contents but different signature integrity, and that
an unsigned diagnostic script can be blocked separately from the app.

The specification uses PyInstaller 6's one-folder app layout, collects every
scAtelier analysis module and citation resource, and preserves scientific package
metadata needed by runtime version checks. Source files needed by cached Numba
functions are loaded from external source files (`py` collection), not merely
copied beside PYZ code with relative filenames. The latter can fall through to
Numba's user-wide cache and fail even when `NUMBA_CACHE_DIR` is writable. Validate
from an unrelated working directory with fresh writable caches. In a restricted
shell, set `PYINSTALLER_CONFIG_DIR` to a writable temporary directory as well.
Unrelated optional GPU/notebook stacks are not absorbed
from the development environment unless they belong to the declared dependency
closure. Before building, the notice bundle is rechecked against the currently
installed versions and original license texts, not just a previous inventory.

After building, run the actual executable from an unrelated working directory:

```bash
dist/scAtelier.app/Contents/MacOS/scAtelier --self-check --with-gui \
  --output /tmp/scatelier-desktop-diagnostics
```

Use a new output directory. Self-check loads all built-in modules, verifies
bibliography/R adapter resources and distribution metadata, runs QC/normalization/
PCA/Leiden/UMAP on synthetic counts, and optionally renders a small native WebGL
view. The view must contain highlighted-cell pixels away from the color bar;
a JavaScript acknowledgment alone is not success. Diagnostics are written
progressively and remain explicitly incomplete if the process aborts. User
projects, online models and external R analyses are not used.

## Optional R integration

The desktop app uses the user's system R only when an optional SoupX/CellChat backend
is selected; that R installation and its packages are not copied into the app.
Both preflight and analysis use R's normal user library, the scAtelier user library
(`~/.scatelier/R/library`) and any explicit `SCATELIER_R_LIBS` search paths.
When R is available but SoupX dependencies are missing, the QC action offers an
opt-in install from CRAN into the scAtelier library (binary packages on macOS).
The app checks the packages in a new R process before reporting success.
Declining the install does not change the project or block ordinary QC.
DPT/PAGA trajectory inference and scTenifold virtual knockout use
their Python implementations. Local inspection apps have been built and tested;
they are not publicly released or approved for redistribution. This configuration
does not upload anything to GitHub or to an Apple service.
