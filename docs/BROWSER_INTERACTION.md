# Browser Mode And Query Reliability

Date: 2026-11-04. Local development only; no publication or distribution build.

## Changes

The existing Clusters and Expression controls now switch the displayed view without
clearing the selected gene or cached expression. Both views keep the chosen cluster
and viewport. Matplotlib restores data limits after redraws; WebGL keeps its existing
scene and viewport identity. Expression is disabled until a valid gene is selected.

Naming a cluster updates the saved name, selected-cluster label and current view,
without discarding the gene highlight or automatically choosing a different cluster.
Clearing the input or using the clear icon returns to cluster colors. An invalid or
ambiguous query removes the old highlight and reports the problem instead of leaving
the previous gene's result looking like a successful new query. Missing quick markers
also report their failure rather than doing nothing.

The search debounce is stopped on explicit submission. In a dialog, Return is
handled by the focused input: gene search or cluster naming. Other command buttons
are not implicit defaults, preventing Return in Search from also activating Clusters.

## Background Reads

Query, cached vector and displayed mode have separate lifetimes. An expression read
finishing while Clusters is selected caches its vector but does not redraw Expression
or change the selected cluster. Returning to Expression reuses that vector.

A different gene displays a gray loading view with an explicit loading title, not
the previous gene's positive cells. Loading does not claim zero expression. A failed
read shows an unavailable title and can be retried. Each data load advances a generation;
late results/errors from a prior load cannot be applied even when the object and gene
name are unchanged. Reads still coalesce to the active request and latest pending one.
Result signals connect to the widget directly with the generation attached.

No new controls, analysis pages, algorithms or dependencies were added. Existing
installed CJK font families are used as Matplotlib fallbacks in this viewer so Chinese
titles and hints do not render as missing-glyph boxes on the validated Mac. This does
not install fonts or establish CJK coverage on a clean machine.

## Checks

`tests/gui/test_browser_modes.py` covers mode round trips, cached-vector identity,
selected-cluster preservation, zoom, naming, input clearing, invalid quick markers,
loading, read failures/retry, late results across same-object reloads, and Return-key
behavior inside a real QDialog. Existing queue, gene-highlight and annotation-state
tests remain in the suite.

For an interactive example use the [synthetic walkthrough](../README.md). The browser is a review tool; expression alone does not establish a cell type.
