# Immune lineage checks and MT review / 免疫细胞与线粒体复核

For the additional multi-seed check **after** these rules, see
[partition stability / 分群稳定性](PARTITION_REVIEW.md).

For the default workflow, see [QC sensitivity without refitting /
不重新拟合的质控敏感性复核](STABLE_REVIEW.md). The opt-in rerun below is separate.

**Use the default first.** Compare a separate branch before relaxing QC.
Check thresholds, doublets and unassigned clusters, not just the number
of retained cells. This is an exploratory RNA rule, not diagnostic
classification, a CD8 subtype caller or a validated bias correction.

**建议先用默认流程。** 自适应质控只提示候选，不自动放行。另建分支试用
“自适应 + 线粒体复核”后，请对照双细胞阈值和未注释簇。多保留不代表
更准确。本轮对 CD8 蛋白阳性细胞的 T 大类识别改善，不能据此确认 CD8 亚型。
肺组织作者标签的一致性提高，但骨髓瘤单核蛋白对照没有净改善。

## What changes / 判定依据

Only multi-tissue cluster scoring uses `lineage-v2`. It uses detected RNA
features, not the validation labels. Review the original calls, counts and
conflicts in `lineage_review.csv` and exact rules, coverage and matched
features in `lineage_rules.json`. Interpret cluster majorities as summaries.
Manual and reference-model predictions are outside this rule.

- Cytotoxic effectors alone do not establish NK. Require repeated CD3D/G
  and T support co-detection (at least five cells and 10% of the cluster)
  before extending T support. Check innate and opposing NK markers.
- For initial monocytes, compare resident and uptake programs with recruitment.
  Require measurable opposing panels. Multiple complement subunits alone
  cannot grant a new override. Strong monocyte or DC anchors constrain
  these changes. Positive monocyte/macrophage near ties already called
  Unknown are marked for review, not assigned.
- `qc_mt_candidate` identifies cells failing only the adaptive MT threshold.
  Within each QC group require at least 500 finite MT percentages, nonzero
  raw MAD and Q3 minus median at least 1.25 times raw MAD. The optional
  `adaptive_mt` ceiling is the smallest of the user limit, 15%, and median
  plus the MAD distance times 1.4826 times (Q3 minus median). Require
  at least 500 genes, genes/counts ≥0.60, ≥750 non-MT counts, no high RNA
  flag and HB ≤20% when measured. These are heuristics, sensitive to depth
  and chemistry. `qc_mt_kept` records QC admission, not final retention.
  Check `mt_review_cap` in `qc_thresholds.csv` and the filter decisions.
  Distinct from the existing low-RNA mode. Never infer cell-type loss
  solely from post-QC labels.

仅多组织簇评分启用新规则。杀伤信号不能单独区分 T 与 NK，需检查同簇
重复出现的 CD3 和 T 支持信号，以及相反的先天免疫证据。髓系复核对照
驻留、吞噬与募集信号；原本未分配的单核/巨噬近似平分只提示，不强行命名。
每个细胞可回查原判、调整依据及冲突。复核仅适用于线粒体比例右偏、其余
条件合格的文库内候选，不突破用户上限。请分开查看质控放行和最终保留。

## Paired Mac comparison / 逐细胞验证

Base `140c299` vs candidate, Python 3.13.13 on Apple Silicon. 19 inputs,
204,416 RNA barcodes. Steps 01–10 with defaults, no batch correction.
Skip droplet detection for the four atlas subsets, two Smart-seq2 inputs
and the artificial B/monocyte pool. Compare by exact ID within input;
no study, protein, hash or receptor labels in prediction. Default QC
pass flags, retained IDs (191,312) and cluster assignments were identical.
1,235 broad calls changed. The inputs include revisited studies, **not**
19 independent cohorts. No claim of external blind accuracy.

Each row counts matches among reference-positive retained cells; Unknown
is a miss. Inputs include losses. Count CD8 as broad T, monocyte-derived
macrophages as macrophages, and plasma as B lineage. Do not mix proxy types.

| Evidence | Input | Retained | Base matches | New matches |
|---|---:|---:|---:|---:|
| Myeloma CD8 protein → T | 4,956 | 4,885 | 4,596 | 4,685 |
| Myeloma other T gate | 2,468 | 2,418 | 2,285 | 2,306 |
| Myeloma NK protein | 1,733 | 1,311 | 1,192 | 1,192 |
| Myeloma monocyte-like protein | 2,696 | 2,529 | 2,402 | 2,402 |
| Myeloma resident-like protein | 94 | 77 | 61 | 62 |
| NSCLC paired T receptor | 1,461 | 1,445 | 1,300 | 1,315 |
| NSCLC paired B receptor | 1,386 | 1,366 | 1,328 | 1,328 |
| Healthy PBMC paired T receptor | 4,648 | 4,391 | 4,365 | 4,365 |
| Healthy PBMC paired B receptor | 869 | 812 | 807 | 807 |
| Lung atlas monocyte-derived macrophages | 5,789 | 5,623 | 2,388 | 2,713 |
| Lung atlas alveolar/interstitial macrophages | 22,380 | 21,937 | 19,445 | 19,464 |
| Lung atlas monocytes | 3,669 | 3,524 | 3,302 | 3,310 |
| Lupus CD8 → T, study singlets | 2,042 | 2,005 | 590 | 867 |
| Lupus NK, study singlets | 1,993 | 1,972 | 1,929 | 1,927 |
| Breast tumor T, study labels | 7,686 | 7,669 | 6,723 | 6,899 |

- [GSE284727](PROTEIN_REVIEW.md), 62,927 cells in six CITE-seq captures.
  Po2C5, Po4C4, Po1C1 and three further captures Po1C2, Po3C2, Po4C5.
  In the latter three, CD8 → T rose from 2,107 to 2,147/2,242; NK stayed
  497/568 and monocytes fell from 1,065 to 1,064/1,147. These are extra
  libraries, not independent patients. One missing hash was unscored.
  Across six, CD8 → NK fell from 252 to 163; monocyte matches gained two
  and lost two. Scaling positive and exclusion cutoffs together to 0.9×
  and 1.1× changed the retained CD8 denominator to 5,678 and 4,058;
  respective gains were 94 and 81. The monocyte gains were one each.
- [10x NSCLC 5′](https://www.10xgenomics.com/datasets/nsclc-tumor-5-gene-expression-1-standard-2-2-0)
  and [healthy PBMC 5′](https://www.10xgenomics.com/datasets/human-pbmc-from-a-healthy-donor-10-k-cells-v-2-2-standard-4-0-0):
  use matched filtered RNA and B/T filtered contig annotations. T → NK
  in NSCLC fell from 59 to 44. No paired receptor is **not** an NK label.
  These are positive checks, not precision on every cell.
- [Study and control inputs](DECISION_REVIEW.md): HLCA Lafyatis/Rojas,
  Misharin/Budinger, Jain/Misharin and Krasnow; Kang, Wu and Tabula Muris;
  [sorted pools](LABEL_AND_CLAIM_REVIEW.md). RNA-derived study labels
  are not orthogonal truth. Lung monocyte-derived matches gained 329
  and lost four, improving in 12 of 24 donor groups; the rest tied.
  300 net gains came from Lafyatis/Rojas. All eight lupus donors gained
  CD8 matches, but two lost one NK match each. Three of four breast
  specimens improved. Both sorted pools and both mouse inputs had no
  changes, including the unresolved 48 mouse spleen macrophage/NK conflicts.

## Selection cost / 选择性损失

Six-capture optional rerun: 138 of 2,696 monocyte proxies failed default
QC (78 only adaptively), versus 130 with MT review. Six additional
admissions came from Po2C5, two from Po1C2. On the unchanged
[earlier gate](LABEL_AND_CLAIM_REVIEW.md) in Po2C5 and Po4C4, monocyte
exclusions fell from 84 to 77 of 1,010, T exclusions from 9 to 5 of 2,119.
Do not combine the two definitions. NK loss was also substantial:
394 to 380 of 1,733 on the six-capture gate.

**Important adverse effects:** of 201 newly admitted cells, 157 had
singlet hashes, 17 doublet hashes and 27 negative hashes. Re-estimating
doublets and reclustering changed other cells too. Final retention
54,903 → 55,150 (350 gained, 103 lost); retained doublet hashes
12,658 → 12,728; Unknown 565 → 2,298. Monocyte matches **fell** to
2,387 and NK to 1,159. Hashes are imperfect proxies. No candidates
in NSCLC; the optional run was unchanged there. Do not select this
experimental mode by retained count alone.

六份文库中，单核代理标签的质控损失从 138/2,696 降到 130/2,696，仅两份
文库有改善。重跑双细胞检测和聚类后，多留了 70 个哈希双细胞，未注释从
565 增至 2,298，单核匹配反而少了 15 个。默认不开启放行，不能宣称已消除偏倚。
外部 RNA 标签与蛋白代理标签证据等级不同，仍需更多独立组织与供体验证。

## Repeat / 复查

With the package installed, run once per capture and version. Use matching
exports from the same default scoring workflow. Keep all cell tables local.
For GSE284727, prepare cell-by-192 ADT counts and a hash CSV with
`HTO_classification.global`, first column cell ID. Within capture, subtract
each antibody median from log2(count+1), then the within-cell median. Use
hash singlets with exactly one qualifying group. Pair = both ≥1.5 and
at least one ≥2.5. CD3/CD5 with CD8 ≥1.5 is the CD8 subset. NK uses CD56
with CD335 or CD94, both CD3 and CD5 <1.5. Monocyte-like uses CD14/CD64
with CD206 and CD169 <1.5; resident-like CD206 with CD163 or CD169.
For receptors require cell, high confidence, full length and productive
flags, paired TRA/TRB or IGH with IGK/IGL, and no opposing chain. Ignore
otherwise eligible IDs outside RNA (412 NSCLC, 28 PBMC).

```bash
python scripts/check_lineage_context.py --qc qc_cell_metrics.csv \
  --decisions cell_filter_decisions.csv --calls lineage_review.csv \
  --protein adt.csv hash.csv
# For 10x V(D)J, replace the last option with:
# --receptors t_filtered_contig_annotations.csv b_filtered_contig_annotations.csv
```

逐文库、逐版本运行。质控表和过滤表覆盖所有输入，注释表只含留存细胞，
按完整编号核对。无哈希、受体缺失或冲突都不据此推断细胞身份。
