# QC sensitivity without refitting / 不重新拟合的质控敏感性复核

See [partition stability and optional refitting / 分群稳定性与可选复测](PARTITION_REVIEW.md)
for the subsequent comparison. This page describes the original sensitivity analysis.

Start with default adaptive QC, automatic per-library doublet detection,
recommended filtering with doublet removal, Leiden and multi-tissue cluster
scoring. In **Annotation → QC sensitivity**, compare the actual count with
the hypothetical count by library and type. **Excluded cells** lists the
individual votes and conflicts. No new switch is required. If no eligible
capture was scored, there is no new table. Absence of suggestions is not
evidence of absence of bias.

先用默认流程。在**细胞注释 → 质控敏感性**按文库和类型比较主分析计数与
假设补回后的计数，在**排除细胞复核**查看提示和冲突。导入时可用第一列为
细胞 ID 的完整元数据表提供 `HTO_classification.global`，不按行号匹配。
无标签时只能看 RNA 提示。无复核表不代表没有偏倚。两张表均不会修改主分析、
差异分析或导出的正式细胞标签。若主动选择“自适应 + 线粒体复核”，则是
[另一种会重新拟合的试验性模式](LINEAGE_CONTEXT.md#selection-cost--选择性损失)，
请在独立分支比较。

## Interpretation

- `stable_review.csv`: within each input, join on exact `cell_id`.
  `qc_excluded` is not a negative Scrublet call. A suggestion describes
  the closest RNA neighborhood, not a validated label. The Boolean
  `sensitivity_only` is true only for a supported RNA vote and a **Singlet**
  sample tag. **Doublet** tags are conflicts. Missing, unrecognized or
  **Negative** tags provide no support. Labels are case-insensitive.
- `stable_composition.csv`: `primary` counts retained cells. The hypothetical
  total `sensitivity_only = primary + tag_supported` is a scenario, not an
  estimate corrected for missingness. Never pool it with observations.
  Hashes can miss same-sample doublets. They do not establish cell type.
  Tag agreement is required **by construction**, not a specificity test.
  Keep cell-level exports and checkpoints private: they contain IDs.
- A cell type absent from the core cannot receive a vote. Small libraries,
  rare types, injury and altered states may be especially underrepresented.
  Review independent measurements, donor coverage and QC failure reasons.

## Rules: stable-mt-v1

1. Require the same QC and doublet library key. Use only adaptive MT-only
   failures inside the fixed limits, MT ≤15%, ≥500 genes, genes/counts
   ≥0.35, ≥750 non-MT counts and HB ≤20% if measured. This is not the
   narrower opt-in admission mask `qc_mt_candidate`.
2. Keep all failures outside the fit. Require ≥500 QC passes, ≤1,000
   queries per capture, automatic Scrublet without fallback or threshold
   warning, tested pair review and simulation AUC ≥0.75. Use the maximum
   of the three existing pair-tree projections (`qc_pair_max`), not a
   probability. Require <0.10. Do not score weak runs as low risk.
3. Use retained, tested same-library anchors without doublet, candidate,
   watch or high-RNA flags and cross score <0.5. Require ≥500; cap at
   20,000 after ID sorting and seeded sampling (42). Normalize to 10,000
   and log1p. Rank by anchor variance, excluding MT, ribosomal and HB
   genes. Split 200–1,600 variable genes alternately across two panels.
   Each uses 24-component truncated SVD, unit-length rows and 15 nearest
   neighbors. Require nonzero projection and a positive 15th distance
   within the anchor 95th percentile (up to 512 anchors, self excluded).
4. Cache indices, not excluded expression profiles. Recheck cell order,
   library identity and unique neighbors. Re-vote on current labels and
   clusters. Both panels must agree on one assigned (cluster, type) pair
   with ≥12/15 each, including unknowns in the denominator. The panels are
   correlated, not independent replicates. Tags enter only after voting.

## Paired check against ae121b2 / 逐细胞核对

Apple Silicon, Python 3.13.13. Steps 01–10, defaults without batch correction.
Skip S03 and turn off doublet removal for the HLCA subset and two Smart-seq2
inputs. For tagged captures align hashes by ID, leaving unmatched values
unavailable. No protein gate, receptor, author type or donor label is used
for prediction. Compare ordered QC and retention flags, available doublet
status, calls, Scrublet and pair scores, threshold summaries, graph digests,
Leiden and broad labels. **All matched** across 218,321 input barcodes;
188,003 retained, including 6,747 Unknown. Same-machine regression, not
cross-platform proof. Capture subsets overlap prior studies and patients.

| Inputs | Input cells | Retained | Unknown | Queries | RNA votes | Singlet tag | Doublet tag |
|---|---:|---:|---:|---:|---:|---:|---:|
| Myeloma, six development captures | 62,927 | 54,903 | 565 | 622 | 137 | 93 | 22 |
| Myeloma, three additional captures | 30,753 | 26,836 | 642 | 431 | 32 | 28 | 2 |
| T-ALL, three additional captures | 69,593 | 54,993 | 3,777 | 1,685 | 113 | 46 | 44 |
| Eight controls without hash input | 55,048 | 51,271 | 1,763 | 15 | 1 | 0 | 0 |

- [Tagged studies and preprocessing](PROTEIN_REVIEW.md): GSE284727 Po2C5,
  Po4C4, Po1C1, Po1C2, Po3C2, Po4C5; then Po2C6, Po3C3, Po4C6 and
  GSE234610 TALL5, TALL8, TALL9 after fixing thresholds. Retained doublet
  hashes remained 12,658, 5,354 and 4,907 respectively: **22,919 of
  34,376** across the tagged inputs. No increase, but substantial residual
  disagreement. Do not use RNA votes alone: TALL9 had 20 doublet tags
  among 29 votes.
- [Independent checks and gates](LINEAGE_CONTEXT.md#repeat--复查):
  among 121 singlet-tagged myeloma suggestions, only 21 met one of the
  prespecified protein gates. Development: 9/9 monocyte, 3/4 T, 3/3 NK,
  1/1 resident-like matches. Additional captures: 1/1 monocyte and 3/3 T.
  One T proxy was suggested as monocyte. Only 10 of 140 adaptive MT-only
  monocyte proxies and 3 of 254 NK proxies entered the scenario. This
  does not establish precision over all suggestions or justify admission.
  No matching type panel was used for T-ALL.
- Controls: 10x NSCLC 5′ (paired T/B receptor positives), PBMC 3k and
  Next GEM PBMC 5k; [Wu breast tumors, HLCA Jain/Misharin lung, Kang lupus
  blood, Tabula Muris spleen and pancreas](DECISION_REVIEW.md). These check
  non-interference, not correction on new tissues. See also the
  [prior refit comparison](LINEAGE_CONTEXT.md#selection-cost--选择性损失):
  +70 retained doublet tags and +1,733 Unknown in six development captures.

20 组输入，218,321 个细胞。默认分析保留 188,003 个，未注释 6,747 个，均未改变。
283 条 RNA 提示中 167 条有单细胞标签，68 条与双细胞标签冲突，另 48 条缺乏标签
支持。骨髓瘤的 140 个仅因自适应 MT 被排除的单核蛋白代理中，10 个得到同类提示，
其中新增文库仅 1 个。不代表消除了选择性损失，也不代表降低了双细胞漏检率。
