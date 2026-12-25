# R scripts for scAtelier

This directory contains standalone R scripts called via subprocess.
They are maintained separately from the Python analysis engine.

## Scripts

### `cellchat_v2.R`
CellChat v2 communication inference with multi-subunit complex support.
- Input: normalized human-symbol expression CSV, encoded-group metadata CSV,
  output directory, optional seed/minimum cells/bootstrap count
- Uses the human protein database and CellChat's own complex-aware workflow.
- Output: communication probabilities, pathways, per-pathway centrality, resource
  definitions, backend settings/version and the CellChat object.
- The R object contains sampled normalized expression. Review privacy and database
  licensing before sharing; it is not a matrix-free summary.

Trajectory analysis and virtual knockout are implemented in Python and do not
depend on placeholder R scripts.
