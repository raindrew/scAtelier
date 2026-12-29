# DC2, doublet review and actual exclusions

**Research source beta, not unattended filtering.** In 19 captures the updated
doublet model flagged 12,006 of 55,412 multi-tag cells (21.7%). Its default
filter removed 11,975 of those and 5,439 of 199,222 single-tag cells.
These tags are proxies, not definitive doublet or singlet labels.

**中文摘要：** 旧版 Mac 与 Linux 的 DC2 逐细胞结果摘要一致，但双细胞候选有
16 个标记不同，Po1C3 有 2 个细胞的最终判定互换。新版在同一台 Mac 的两种浮点
计算设置下重放一致；尚未在独立 Linux 机器复测新版。19 个文库中仍有大量漏检。
新增优先复核 735 个候选，其中多标签 624 个、单标签 111 个，默认全部保留。
优先复核是既有候选的子集，显式开启移除候选时会一并移除。单标签冲突不能直接算作误删。
用新分支复核过滤前后的逐细胞记录，勿按预期比例强行删除。

## What was compared

- [Original study inputs, tag processing and protein gates](PROTEIN_REVIEW.md).
  Added TALL10 and TALL11 from [GSE234610](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234610)
  with five tags per capture, downloaded separately on Mac and checked
  against the Linux input hashes. Series total: 135,432 myeloma and
  147,783 T-ALL barcodes. Both additions are from the same study.
- Source `7b39dd6`: independent Linux x86-64 and macOS arm64 runs.
  Recomputed the Mac field hashes from original local outputs, not the
  copies in the returned report. Per capture, sort by unique string
  cell_id, hash the UTF-8 single-column CSV with header and LF endings,
  blank missing values. The first 17 captures matched on 207/215 checks
  including row counts, ID sets and **96/96** annotation checks.
  The two extra captures matched on 12/14 doublet checks. All primary
  Scrublet calls matched. The Linux handoff contained hashes, not raw rows.
- [GSE284727](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284727):
  12 captures. All 36 protein comparisons across three gate settings
  agreed on the paired metrics. For the central gate, DC2 hits were
  223/261 at `64d4abb` and 226/261 at `7b39dd6`, with 30 conflicts in
  23,376 negative contrasts both times. Of 14 additions, 11 were outside
  the contrasts; 765 of 1,021 total DC2 calls were unscored. This is not
  a population-wide accuracy estimate. The last eight-capture split is
  reported separately in the original checks. The current change does
  not alter the DC2 model. Filtering can change downstream cell sets.
  Missing panels and older model serialization warnings remain visible.

## Reproducing the discrepancy

Using the same Mac inputs, matching Linux numerical package versions
(NumPy 2.5.5, SciPy 1.18.1, scikit-learn 1.10.0) and switching to
OpenBLAS did not resolve the old differences. In an isolated diagnostic
build of scikit-learn's tree criterion with floating-point contraction
disabled, the old pipeline reproduced **every** Linux call digest for
the eight affected captures. This identifies a reproducible sensitivity
to split arithmetic, not proof of the exact Linux compiler configuration.
The difference counts below come from comparing the matching replay to
the original Mac rows. No hash was used to guess a cell identity.

Po1C3 had 13 positive calls on each system, but one multi-tag cell was
replaced by another. That changes two default retention decisions.
The other seven captures differed only in candidate membership. An
explicit request to remove candidates can propagate those differences.
Changes across fields overlap and should not be summed.

**Fix:** `pair-trees-v3` uses squared-error Extra Trees on 0/1 targets,
retaining square-root feature sampling, folds and seeds. Binary variance
is half the Gini impurity. A different split calculation avoids the
observed sensitivity of weighted Gini comparisons at ties. The leaf mean
remains a synthetic-pair fraction, not a calibrated clinical probability.
No custom compiled dependencies are shipped. Old calls are not rewritten.

Replayed all 19 captures with the two calculation settings on Mac, reusing
frozen primary, simulation and co-expression evidence and fitting the new
pair trees, repeat fits and applicable mixture review. Replay CSVs matched
byte for byte. Fresh S03 runs from RNA matched the replayed primary, joint,
mixture, candidate and final decisions. This is **not** an independent Linux
run of the revised commit. The v3 release trades three net multi-tag hits
for improved repeatability here; it is not a recall improvement.

## Filter checks

Isolated S04 from QC by marking every input as passing QC. Verified exact
retained IDs and order, exported decisions and reason presence for 19 x 4
runs (default, mixture removal, primary only, filtering off). Review-only
priority did not drive exclusions. No change to the default single-tag
conflict count from the old Mac version. Seven default decisions changed
relative to that version: five previously removed multi-tag cells retained,
two previously retained multi-tag cells removed. There were also 28,581
negative/unassigned barcodes, of which 1,632 were removed by default.

| Capture | Cells | v2 candidate differences | v2 hits / multi | v3 hits | Default multi removed | Default single removed / single | Priority multi, single |
|---|---:|---:|---:|---:|---:|---:|---:|
| Po1C1 | 10698 | 0 | 38 / 2539 | 38 | 15 | 2 / 7774 | 55, 7 |
| Po1C2 | 12318 | 0 | 204 / 2525 | 204 | 204 | 51 / 9175 | 0, 0 |
| Po1C3 | 11984 | 4 | 13 / 2691 | 12 | 12 | 0 / 8808 | 105, 10 |
| Po2C4 | 20879 | 1 | 17 / 2447 | 17 | 9 | 6 / 12871 | 122, 39 |
| Po2C5 | 14918 | 0 | 20 / 2552 | 19 | 19 | 2 / 11816 | 139, 29 |
| Po2C6 | 14991 | 4 | 566 / 2479 | 566 | 566 | 171 / 11496 | 0, 0 |
| Po3C1 | 8889 | 1 | 30 / 2671 | 29 | 29 | 3 / 6090 | 88, 9 |
| Po3C2 | 5504 | 0 | 99 / 2145 | 99 | 99 | 7 / 3325 | 0, 0 |
| Po3C3 | 4735 | 1 | 11 / 1699 | 11 | 11 | 0 / 2912 | 41, 3 |
| Po4C4 | 7786 | 0 | 304 / 1733 | 304 | 304 | 45 / 5898 | 0, 0 |
| Po4C5 | 11703 | 1 | 491 / 4394 | 491 | 491 | 34 / 7019 | 0, 0 |
| Po4C6 | 11027 | 0 | 479 / 2930 | 479 | 479 | 96 / 7598 | 0, 0 |
| TALL5 | 18991 | 0 | 888 / 2086 | 888 | 888 | 351 / 13997 | 0, 0 |
| TALL6 | 19288 | 0 | 1297 / 2907 | 1297 | 1297 | 511 / 14265 | 0, 0 |
| TALL7 | 24140 | 0 | 1730 / 3865 | 1730 | 1730 | 814 / 16181 | 0, 0 |
| TALL8 | 27732 | 0 | 2543 / 4767 | 2543 | 2543 | 2394 / 17674 | 0, 0 |
| TALL9 | 22870 | 0 | 2601 / 4527 | 2601 | 2601 | 834 / 17537 | 0, 0 |
| TALL10 | 17790 | 3 | 668 / 3912 | 668 | 668 | 115 / 13384 | 0, 0 |
| TALL11 | 16972 | 1 | 10 / 2543 | 10 | 10 | 3 / 11402 | 74, 14 |

**Reading the table:** for RNA inference, no ADT or tag features
were supplied. Priority means a remaining candidate with pair score
at least 0.75 and simulated percentile at least 75 in a capture where
under 10% of simulations exceeded the automatic threshold. The cutoff
is a review heuristic, not an estimate of real sensitivity. Candidate
counts are not added to predicted hits. These criteria were evaluated
on already inspected data, not a new blind benchmark.

To compare versioned S03 results for the same input after the original
tag construction, use:

```sh
python scripts/check_protein_review.py before/doublet_cell_scores.csv after/doublet_cell_scores.csv tags.csv --refit
```

The default-exclusion comparison in that command assumes all cells pass
QC. The priority comparison is a hypothetical union for review only.
For an actual analysis inspect `cell_filter_decisions.csv` by cell ID.
Same-tag multiplets can look like singlets; multiple tags may also have
other causes. Do not infer true error rates from these checks alone.
