# Paired validation: Linux and macOS

**版本范围**：逐细胞跨平台核对针对 db42032d。下列修复后的结果来自本机 Mac，
不是新版 Linux 验收。患病组仍有明显漏注；双细胞联合补检会增加误报。复核候选不计为阳性。

## What matched

Compared the same source and model digests, then joined by unique cell ID,
not file order. No missing or extra IDs. Compared stored external Linux
results with local Mac results; not an independent audit of the remote host.

- [Colon immune](DC2_AUDIT.md): all 152,509 broad and myeloid labels,
  audit states and both tail ranks matched, as did all 2,317 focused rows.
  CellTypist continuous outputs differed by up to 1.99e-7, so the files
  were not byte-identical. Old sklearn training-version warnings remain.
- [Kang PBMC](GENERALIZATION.md): reran default adaptive QC, not the prior
  guarded run. All 29,065 QC decisions, Scrublet calls, joint calls, candidates
  and final retention flags matched. Pair scores differed for 13,211 tested
  cells (max absolute difference 0.0233); eight watch-only flags differed.
  No watch flag was a removal criterion. Even a one-cell change in QC input
  can change other cells' fitted scores. Compare identical input sets first.
- Both captures had MT genes but zero MT counts. All 194 QC exclusions were
  due to the fixed 200-gene floor, not additional adaptive exclusions.
  The Linux retention table's 16 Wilson intervals and both captures'
  simulation percentiles were independently checked on their own numerical
  inputs. The Linux metadata join left 313 extra cells unlabeled.

## Changes and limits

### Annotation

For matched blood, gut and lung, dc2-consensus-v2 adds a second path to
[the earlier rule](SENSITIVITY.md#dc2). Only unresolved myeloid labels
with no prior rare rule qualify. Require three DC2 tissue votes, myeloid
fine prediction, at least two core, two presentation and two myeloid
markers, fewer than four monocyte hits, no competing or exclusion hits.
In lung cells with three or more resident markers require CD1C or CD1E.
No donor, disease, study or author label is an input. Cross-tissue mode
remains v1. The separate boosted-tree review is unchanged and never votes.

Paired S10 reruns on the 16 [review inputs](DC2_AUDIT.md#paired-checks),
with author or proxy labels. Rows below are counts, not independent trials.

| Input | Cells | Reference DC2 | TP before / after | FP before / after |
|---|---:|---:|---:|---:|
| Crohn samples | 20,818 | 460 | 143 / 146 | 38 / 38 |
| Normal samples in that study | 131,691 | 3,099 | 1,720 / 1,754 | 389 / 401 |
| Pelka held-out donors | 6,169 | 464 | 316 / 319 | 132 / 136 |
| Other gut subsets | 30,807 | 1,406 | 670 / 679 | 162 / 166 |
| Lung studies | 129,881 | 5,161 | 2,536 / 2,544 | 367 / 367 |
| Breast, nodes and blood | 33,419 | 552 | 419 / 419 | 287 / 287 |

Across the Crohn study recall rose from 52.35% to 53.39%, precision
fell from 81.35% to 81.23%. In diseased samples recall rose from 31.09%
to 31.74%; only two of five donors gained calls. Of 314 remaining misses,
113 were called macrophages and 86 monocytes. The additional 37,454 lung
cells in the sensitivity checks had no net label changes after the lung
guard. These are development and regression comparisons: thresholds were
reviewed against these cohorts, donor overlap exists, and labels differ by
study. None of this establishes transfer to a new disease or a new platform.

### QC and reference coverage

In GSE96583 batch 2, the source metadata adds a suffix to repeated barcodes.
The local check used the capture plus barcode and verified a one-to-one match
against the stored reference. Only nine of 29,065 type labels were missing.
Never strip suffixes generally. The application warns about incomplete
reference coverage instead of guessing labels. QC decisions ignore them.

QC now distinguishes a missing MT gene set from zero MT counts throughout
a capture. Neither is evidence to protect low-RNA cells. The latter skips MT
filtering and low-RNA protection in that capture, and blocks requested MT
regression. Across eight inputs (112,006 cells), the guarded rerun differed
by one Kang cell. The two captures now retain 28,871 cells before doublets.
Among megakaryocyte labels, 38/166 control and 35/180 stimulated cells
failed the gene floor. All 73 had >90% hemoglobin counts. This is a
selection disparity, not proof all those cells were viable or misclassified.
The retention table separates gene-floor-only exclusions and counts
protected cells as failures of the fixed-only comparator.

### Doublets and workflow

Pair-trees-v2 uses canonical sparse order, double precision and seven-decimal
projection rounding before tree fitting. This limits numerical noise without
promising equal results across libraries or platforms. Joint-v3 retains the
[earlier recovery gates](SENSITIVITY.md#doublets) and combined 1% cap.
When <1% of simulations exceed the automatic cutoff, at least 1,000 real
and 1,000 simulated scores exist and simulation AUC is at least 0.80,
an observed score at or above both observed P98 and simulated P95 can
qualify at pair score 0.85. If the extended set exceeds 1%, keep only the
original stricter rule. Never split tied blocks to meet a quota. Manual
thresholds bypass this review. Candidates and watch flags remain separate.

- Kang control: 694/1,598 tagged doublets and 277 tagged singlets called,
  unchanged. Stimulated: 30 to 43 of 1,571 tagged doublets, 8 to 10 tagged
  singlets. Of the 1,564 QC-passing stimulated doublets, 1,521 were still
  missed. Demuxlet tags are incomplete, not biological ground truth.
- [Benchmark](CROSS_CHECKS.md#doublets): refitted five matrices (pbmc-ch,
  pdx-MULTI, HMEC-rep-MULTI, pbmc-2ctrl-dm, mkidney-ch; 71,240 rows).
  Matched doublets increased from 1,001 to 1,009 and tagged singlets
  called from 327 to 328. Eleven more stored score replays (96,999 rows)
  had no decision changes; they do not test refitting. Do not pool these
  with Kang. The earlier and current calls include the no-cutoff fallback.
- A targeted CLI run now schedules detection when the requested filter needs
  it, and reports step warnings. A fresh Kang project reached S04 in one
  command with 27,783 cells retained. The GUI regression checks background
  coverage over an area instead of a font-dependent single pixel.
