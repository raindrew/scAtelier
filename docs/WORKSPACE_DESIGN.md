# Workspace Design And Product Identity

## Design Rules

This is a native Qt desktop workspace, not a landing page or a skin of another
desktop product. The new control-layer material and stylesheet are implemented
within scAtelier. They take hierarchy and restraint from Apple's public
[materials guidance](https://developer.apple.com/design/human-interface-guidelines/materials),
not Apple artwork or proprietary rendering code. This is **glass-inspired**, not
an implementation of Apple's native Liquid Glass blur/refraction/compositor.

- Keep plots and tables opaque white with dark text. Parameter fields use a
  high-opacity white fill. A static painted backdrop is shared across the window;
  a cached softened copy is sampled inside each panel, with a sharper, displaced
  edge, inset highlights and contact shadows. No desktop pixels are captured.
- Use a shared translucent treatment for navigation, the project toolbar,
  the parameter inspector, the assistant and the action strip. The inspector
  and assistant share the same space. Never layer material over data.
- Short task-oriented labels, 20 reachable navigation entries, no decorative
  version label, redundant sidebar separator, oversized status card or hero title.
- A single Run action, Stop only while running, a thin progress track and an
  explicit text state. Each page restores its own completed/warning/failed/ready
  state instead of inheriting the previous page's progress.
- Home starts with create/open and project/branch state. Provider/API/runtime
  settings remain behind the existing settings disclosure.
- Method-specific annotation controls only appear for the relevant method.
  Choices require explicit mouse/keyboard selection; wheel protection remains.
- Parameter explanations, defaults and ranges are available in the Guide and
  tooltips/accessibility descriptions instead of repeated paragraphs under fields.
- Opening/closing the assistant preserves its conversation. A visible close
  control synchronizes with its toolbar toggle.
- The toolbar search opens the current whole-data embedding. The cluster page
  shares coordinates between map and group counts. Expression is read from
  log-normalized values when available, otherwise from the active matrix.
  Finite positive values are highlighted, not interpreted as cell identities.
  Changing point display, selecting a cluster and searching do not write to the
  project. The saved-figure view continues to open the original output.
  After annotation, a single table selector offers cell type and reference
  subtype when present. Counts refer to the current query, not cluster votes.
- At 50,000 cells and above the map uses the existing WebGL viewer. Smaller
  projects use a white Matplotlib canvas with optional cluster labels.
- Cell Explorer combines cluster selection/naming and hides an empty reviewed-name
  list. Existing reviewed data keys remain readable; renaming a widget does not
  invalidate saved annotations or grant authorship over an algorithm.
- Compact decimal display preserves all configured precision (0.05, not 0.050000).
- Global white palette includes detached dialogs and list views. Layout minimum
  constraints and required scrolling keep a whole result plot visible at small sizes.
- Read system reduce-transparency/increase-contrast flags on launch. The toolbar
  and View menu share one setting. No motion/refractive animations are used.

Normal foreground/secondary/accent text colors meet 4.5:1 against white in focused
tests. Disabled controls are not presented as active commands. Native screenshot
checks are required; style declarations alone do not establish readability.

## Sources and verification

The visual controls use Qt and include Lucide icons with their original
[notices](../THIRD_PARTY_NOTICES.md). The design is not an Apple product
or an assertion of affiliation. See the [synthetic walkthrough](../README.md)
and the GUI regression tests for reproducible examples.
