"""Bilingual drafts from recorded analysis outcomes, never current UI defaults."""

import math
import re

from scatelier import __version__
from scatelier.engine.shared import doublet_review, state_mapping
from scatelier.engine.shared.reference_labels import MODEL_NAMES

_VERSION = r"[0-9][0-9a-zA-Z.+-]{0,39}"


def _record(value):
    return value if isinstance(value, dict) else {}


def _number(value):
    if type(value) in (int, float) and abs(value) < 1e20 and math.isfinite(value):
        return str(value) if isinstance(value, int) else f"{value:.8g}"
    return "?"


def _version(value):
    return value if isinstance(value, str) and re.fullmatch(_VERSION, value) else "?"


def _choice(value, options):
    return value if isinstance(value, str) and value in options else "?"


def render_methods(snapshot, installed, *, lang):
    """Only emit known names, numeric summaries, versions and fingerprints."""
    def tr(en, zh):
        return zh if lang == "zh" else en

    steps = snapshot["step_results"]

    def result(key):
        row = _record(steps.get(key))
        if key in snapshot["completed_steps"] and row.get("status") in ("success", "warning"):
            if key == "s10_annotation" and "reliability" in _record(row.get("artifacts")):
                from .shared.annotation_advice import merge_annotation
                merged = merge_annotation(row)
                if merged.get("reliability") is None:
                    return {}
            return _record(row.get("artifacts"))
        return {}

    def nums(record, *fields):
        return tuple(_number(record.get(field)) for field in fields)

    lines = [
        tr("# Methods (draft)", "# 实验方法（草稿）"),
        tr("Core workflow and supported gene panels, based on saved results. Verify warnings, study design, downstream analyses and citations before use. ? = not recorded.",
           "据已保存结果整理核心流程和支持的基因面板。使用前请核对警告，补充研究设计、下游分析和文献。? 表示未记录。"),
    ]
    fingerprints = []

    def fingerprint(label, digest):
        if isinstance(digest, str) and re.fullmatch("[a-f0-9]{64}", digest):
            fingerprints.append(f"- {label}: `{digest}`")

    source = result("s01_load")
    if source:
        cells, genes, samples, donors = nums(source, "n_cells", "n_genes", "n_samples", "n_donors")
        lines.append(tr(f"scAtelier loaded {cells} cells and {genes} features ({samples} inputs; {donors} distinct donor labels).",
                        f"scAtelier 载入 {cells} 个细胞和 {genes} 个特征（{samples} 份输入，{donors} 个不同的供体标签）。"))

        profile = _record(source.get("input_profile"))
        if profile.get("libraries") is not None:
            groups = _number(profile["libraries"])
            lines.append(tr(f"Distinct sample labels: {groups}. These need not represent independent donors.",
                            f"样本分组数：{groups}。样本分组不一定代表独立供体。"))
    ambient = result("s02_ambient")
    if "ambient_removed_counts" in ambient:
        libs, removed = nums(ambient, "ambient_libraries", "ambient_removed_counts")
        lines.append(tr(f"SoupX removed {removed} ambient counts across {libs} libraries before QC was recalculated.",
                        f"使用 SoupX 在 {libs} 个文库中共扣除 {removed} 个环境 RNA 计数，随后重新计算质控指标。"))

    qc = ambient if "n_flagged" in ambient else result("s02_qc")
    if qc:
        total, flagged, groups, mads, high = nums(qc, "n_cells_before", "n_flagged", "qc_groups", "qc_n_mads", "qc_high_rna_only")
        lines.append(tr(f"QC preview flagged {flagged} of {total} cells in {groups} groups without removing cells.",
                        f"在 {groups} 个分组中预览质控，{total} 个细胞中有 {flagged} 个被标记，此步未剔除细胞。"))
        if qc.get("qc_method") in {"low_rna", "adaptive", "adaptive_mt", "adaptive_raw", "strict_adaptive"}:
            lines.append(tr(f"Groups of at least 20 cells used {mads} median absolute deviations from the median (log1p counts and gene counts, upper tail of mitochondrial percentage; fixed bounds for zero dispersion).",
                            f"不少于 20 个细胞的组以中位数为中心、{mads} 倍中位绝对偏差识别离群值（总计数和基因数取 log1p，线粒体比例只看上侧；离散度为零时沿用固定界限）。"))
        elif qc.get("qc_method") == "manual":
            lines.append(tr("QC used fixed thresholds.", "质控使用固定阈值。"))
        if qc.get("qc_method") in {"low_rna", "adaptive", "adaptive_mt"} and "qc_mad_scale" in qc:
            n = _number(qc.get("qc_boundary_review"))
            lines.append(tr(f"Exclusion used normal-consistent MAD (1.4826 times raw MAD) within fixed limits. Compared with raw MAD, {n} borderline cells passed QC. High-RNA review used raw MAD.",
                            f"在固定界限内按正态尺度缩放 MAD（原始值的 1.4826 倍）筛查。相比原始 MAD，另有 {n} 个边界细胞通过质控。高 RNA 提示仍用原始 MAD。"))
        if qc.get("qc_method") == "adaptive_mt":
            mt = _number(qc.get("qc_mt_kept"))
            lines.append(tr(
                f"Experimental MT review admitted {mt} cells failing only the adaptive MT bound. Groups required at least 500 finite values and Q3 minus median ≥1.25 raw MAD. The review used that upper spread in place of MAD, capped at 15% and the user limit. Candidates required ≥500 genes, genes/counts ≥0.60, ≥750 non-MT counts, no high RNA flag and HB ≤20% if measured.",
                f"试验性线粒体复核放行了 {mt} 个仅超出自适应 MT 界限的细胞。每组需至少 500 个有效值，且上四分位数与中位数之差 ≥1.25 倍原始 MAD。以该差值替代 MAD 复核，不超过 15% 和用户上限。要求基因数 ≥500、基因数/总计数 ≥0.60、非线粒体计数 ≥750、无高 RNA 标记，有 HB 数据时 HB ≤20%。"))
        elif qc.get("qc_method") == "adaptive" and qc.get("qc_mt_candidates"):
            mt = _number(qc["qc_mt_candidates"])
            lines.append(tr(f"{mt} potential MT review candidates remained flagged. No MT rescue was applied.",
                            f"{mt} 个线粒体复核候选仍被标记，未因候选身份放行。"))
        if qc.get("qc_lineage_candidates"):
            n = _number(qc["qc_lineage_candidates"])
            lines.append(tr(
                f"RNA proxy screen: {n} MT-only exclusions met a same-library peer MAD bound (≥150 peers, ≤18% MT and within fixed limits). No cell was restored at QC. Proxies are not independent labels.",
                f"RNA 特征分组：{n} 个仅线粒体超限的细胞符合文库内同组 MAD 界限（至少 150 个同组细胞，MT ≤18% 且满足固定阈值）。质控未补回细胞。分组不是独立标签。"))
        if qc.get("qc_method") == "low_rna":
            n = _number(qc.get("qc_low_rna_kept"))
            if qc.get("qc_mt_kept"):
                mt = _number(qc["qc_mt_kept"])
                lines.append(tr(
                    f"For skewed MT% (≥25% zeros, upper-half deviation >2 times MAD), {mt} additional cells passed complexity checks and an upper-half MAD bound capped at 10% and the user limit.",
                    f"MT 分布偏斜时（零值 ≥25%、上半侧偏差大于两倍 MAD），另有 {mt} 个细胞通过复杂度及上半侧 MAD 检查，未超过 10% 及用户上限。"))
            lines.append(tr(
                f"After thresholding, low-RNA review retained {n} cells missing only the default counts (300–499) or gene (150–199) floor in groups of 100+ cells. Both adaptive lower bounds, genes/counts ≥ 0.12, MT ≤ 10% and HB ≤ 20% when measured were required.",
                f"初筛后，低 RNA 保护保留 {n} 个仅低于一项默认下限的细胞（总计数 300–499 或基因数 150–199）。分组至少 100 个细胞，满足两项自适应下限、基因数/总计数 ≥ 0.12、MT ≤ 10%，有 HB 数据时须 ≤ 20%。"))
        if qc.get("qc_method") in {"low_rna", "adaptive", "adaptive_mt", "adaptive_raw"} and "qc_rna_review" in qc and qc.get("cap_high_rna"):
            n = _number(qc["qc_rna_review"])
            lines.append(tr(f"Adaptive RNA upper outliers were reviewed separately; {n} passed QC pending review. Only explicit RNA ceilings excluded high values.",
                            f"自适应 RNA 上侧离群值单独标记，{n} 个通过质控、待复核。仅显式 RNA 上限排除高值。"))
        elif qc.get("cap_high_rna") is False:
            lines.append(tr("No upper limits were applied to counts or detected genes.", "总计数和检测基因数均不设上限。"))
        elif qc.get("cap_high_rna") is True:
            lines.append(tr(f"Upper limits on counts or detected genes alone flagged {high} distinct cells.",
                            f"仅因总计数或检测基因数超过上限而被标记的细胞共 {high} 个（去重后）。"))
        if qc.get("qc_reference_cells") is not None:
            available, total = nums(qc, "qc_reference_cells", "n_cells_before")
            lines.append(tr(f"Pre-QC reference labels were available for {available}/{total} cells.",
                            f"质控前有可用参考标签的细胞为 {available}/{total} 个。"))
        if qc.get("qc_retention_interval") == "wilson95":
            lines.append(tr("Reference-group pass rates include descriptive within-sample 95% Wilson intervals, not donor-level estimates.",
                            "参考组通过率附样本内 95% Wilson 区间，仅用于描述，不代表供体间变异。"))
        if qc.get("qc_zero_mt_libraries"):
            zero = _number(qc["qc_zero_mt_libraries"])
            lines.append(tr(f"MT counts were zero throughout {zero} libraries; MT filtering and low-RNA protection were skipped there.",
                            f"{zero} 个文库的线粒体计数全为零，这些文库未使用线粒体过滤和低 RNA 保护。"))
        elif qc.get("qc_mt_available") is False:
            lines.append(tr("Mitochondrial percentage was unavailable and not used.", "线粒体比例不可用，未参与质控。"))
        bounds = []
        for metric, label in (("total_counts", tr("Counts", "总计数")), ("n_genes_by_counts", tr("Genes", "基因数")),
                              ("pct_counts_mt", "MT%")):
            limits = _record(_record(qc.get("qc_ranges")).get(metric))
            values = []
            for key, side in (("lower", tr("lower", "下限")), ("upper", tr("upper", "上限"))):
                pair = limits.get(key)
                if isinstance(pair, list) and len(pair) == 2:
                    values.append(side + " " + "–".join(dict.fromkeys(map(_number, pair))))
            if values:
                bounds.append(f"- {label}: " + ", ".join(values))
        if bounds:
            if qc.get("qc_mt_kept") or qc.get("qc_low_rna_kept"):
                heading = tr("Initial limits before review (see qc_thresholds.csv):",
                             "复核前的初筛阈值范围（详见 qc_thresholds.csv）：")
            else:
                heading = tr("Effective limits across groups (see qc_thresholds.csv):", "各组实际阈值范围（详见 qc_thresholds.csv）：")
            lines.append(heading + "\n\n" + "\n".join(bounds))
        fingerprint("QC RNA", qc.get("rna_sha256"))

    dbl = result("s03_doublets")
    if dbl and "tested_cells" in dbl:
        tested, predicted, rate = nums(dbl, "tested_cells", "total_doublets", "expected_doublet_rate")
        if dbl.get("review_version") in ("joint-v2", "joint-v3"):
            joint = dbl["review_version"]
            raw, recovered, watch = nums(dbl, "scrublet_calls", "doublet_recovered", "doublet_watch")
            lines.append(tr(
                f"Scrublet scored {tested} cells (expected doublet fraction {rate}). Of {predicted} doublet calls, {raw} were primary and {recovered} joint ({joint}). A further {watch} watch-only flags were not filter criteria.",
                f"Scrublet 对 {tested} 个细胞评分（预期双细胞比例 {rate}）。共判定 {predicted} 个双细胞，含原始判定 {raw} 个、联合判定 {recovered} 个（{joint}）。另 {watch} 个仅提示，不作为过滤依据。"))
            if dbl.get("cross_cells"):
                lines.append(tr(
                    "With <1% simulations above the automatic cutoff, recovery required ≥1,000 cells, simulation AUC ≥0.75, scores ≥ observed P98 and simulated P75, pair score ≥0.90 and a recovery fraction ≤1%.",
                    "自动阈值下模拟超阈值不足 1% 时，补检要求文库至少 1,000 个细胞、模拟 AUC ≥0.75、分数不低于实测 P98 和模拟 P75、配对分数 ≥0.90 且补检占比 ≤1%。"))
                if joint == "joint-v3":
                    lines.append(tr(
                        "At simulated P95 or above, pair support could decrease to 0.85 with ≥1,000 simulations and AUC ≥0.80. The other gates and combined 1% cap still applied.",
                        "分数达到模拟 P95、模拟数 ≥1,000 且 AUC ≥0.80 时，配对分数下限可降至 0.85，保留其他条件和合计 1% 上限。"))
            if dbl.get("coex_version") == "coex-v1" and dbl.get("coex_cells"):
                scored, extra = nums(dbl, "coex_cells", "coex_recovered")
                lines.append(tr(
                    f"Unexpected within-library gene co-detection (coex-v1) scored {scored} cells. An alternative path added {extra} joint calls from candidates at or above the simulated median (≥1,000 observed and simulated each, AUC ≥0.80, additional cap 0.25%, combined cap 1%). For <10% simulations above the automatic cutoff, minimum simulated percentile/pair score/co-expression percentile were 75/0.90/98; below 1% an alternative was 50/0.70/99.75.",
                    f"另对 {scored} 个细胞计算文库内异常共表达（coex-v1），联合判定中有 {extra} 个来自此路径。分数不低于模拟中位数、实测与模拟各至少 1,000 个、AUC ≥0.80（额外上限 0.25%，合计上限 1%）。模拟超自动阈值不足 10% 时，模拟百分位、配对分数、共表达百分位下限分别为 75、0.90、98；不足 1% 时也可为 50、0.70、99.75。"))
            if dbl.get("refit_version") == "refit-v1" and dbl.get("refit_cells"):
                scored, extra = nums(dbl, "refit_cells", "refit_recovered")
                lines.append(tr(
                    f"Repeated pair fits (refit-v1; seeds 42, 73, 109) scored {scored} cells and added {extra} joint calls. Residual candidates required all scores ≥0.85, simulated P60, co-expression P95, simulation AUC ≥0.75, ≥1,000 observed and simulated each and <10% simulations above the automatic cutoff (additional cap 0.25%, combined 1%).",
                    f"重复配对拟合（refit-v1；种子 42、73、109）覆盖 {scored} 个细胞，补检 {extra} 个。剩余候选须三次均 ≥0.85、模拟 ≥P60、共表达 ≥P95、模拟 AUC ≥0.75，实测与模拟各至少 1,000 个，模拟超自动阈值不足 10%（新增上限 0.25%，合计 1%）。"))
            if dbl.get("mix_version") == "profile-mix-v1" and dbl.get("mix_cells"):
                scored, extra = nums(dbl, "mix_cells", "mix_recovered")
                lines.append(tr(
                    f"Two-profile fitting (profile-mix-v1) scored {scored} cells and added {extra} joint calls. With <1% simulated coverage and AUC ≥0.80, residual candidates required simulated P75, co-expression and mixture gain P95, and all three pair scores ≥0.75 (additional cap 0.25%, combined 1%). Gain compares a pair of expression centroids with the best single cosine fit.",
                    f"双表达谱拟合（profile-mix-v1）覆盖 {scored} 个细胞，补检 {extra} 个。模拟超阈值不足 1% 且 AUC ≥0.80 时，剩余候选要求模拟 ≥P75、共表达和混合拟合增益均 ≥P95、三次配对分均 ≥0.75（新增上限 0.25%，合计 1%）。增益为两个表达中心混合后相对最佳单中心的余弦相似度提升。"))
            if dbl.get("fallback_libraries"):
                fallback, cells = nums(dbl, "fallback_calls", "fallback_cells")
                lines.append(tr(
                    f"Of these joint calls, {fallback} were in libraries without a Scrublet cutoff ({cells} cells; ≥1,000 observed and simulated scores each, AUC ≥0.80, simulated P75 floor, pair score ≥0.85, ≤5% called).",
                    f"其中 {fallback} 个来自无 Scrublet 阈值的文库（共 {cells} 个细胞；实测与模拟均至少 1,000 个、AUC ≥0.80、分数不低于模拟 P75、配对分数 ≥0.85、判定占比 ≤5%）。"))
        else:
            lines.append(tr(f"Scrublet tested {tested} cells (expected doublet fraction {rate}) and predicted {predicted} doublets.",
                            f"Scrublet 对 {tested} 个细胞进行检测（预期双细胞比例 {rate}），预测双细胞 {predicted} 个。"))
        if dbl.get("cross_cells"):
            cells, candidates = nums(dbl, "cross_cells", "doublet_candidates")
            pair = dbl.get("cross_model", "pair-trees-v1")
            if pair not in ("pair-trees-v1", "pair-trees-v2", doublet_review.VERSION):
                pair = "?"
            if pair == doublet_review.VERSION:
                lines.append(tr("Pair scores used squared-error Extra Trees on binary targets with square-root feature sampling.",
                                "配对评分采用二元目标、平方误差和平方根特征抽样的极端随机树。"))
            lines.append(tr(f"Within-library three-fold synthetic-pair Extra Trees review ({pair}) covered {cells} cells and flagged {candidates} additional candidates (simulation AUC >= 0.70, Scrublet score at least the simulated median and pair score >= 0.50). These were separate from primary calls.",
                            f"文库内三折留出模拟配对极端随机树复核（{pair}）覆盖 {cells} 个细胞，另标记 {candidates} 个候选（模拟区分 AUC ≥ 0.70、Scrublet 分数不低于模拟中位数且配对分数 ≥ 0.50），与主判定分开记录。"))
        if dbl.get("simulated_ranks"):
            lines.append(tr("Doublet scores were ranked against simulations within each library (midranks, ≥100 nonconstant simulated scores); these percentiles are not probabilities.",
                            "双细胞分数与文库内模拟分数比较（至少 100 个且不全相同，平分取中间秩），百分位不代表概率。"))
        if dbl.get("threshold_review_libraries"):
            n = _number(dbl["threshold_review_libraries"])
            lines.append(tr(f"Threshold review flagged {n} libraries (<1% simulated or >30% observed above cutoff).",
                            f"{n} 个文库需复核阈值（模拟分数超过阈值不足 1% 或实测超过 30%）。"))
        if dbl.get("low_coverage_libraries"):
            libraries, count = nums(dbl, "low_coverage_libraries", "priority_candidates")
            lines.append(tr(f"In {libraries} libraries with <10% simulated scores above the automatic cutoff, {count} candidates were prioritized (pair score ≥0.75, simulated percentile ≥75). Priority alone did not remove cells.",
                            f"{libraries} 个文库中超过自动阈值的模拟分数不足 10%，优先复核 {count} 个候选（配对分数 ≥0.75、模拟百分位 ≥75）。优先级本身不导致过滤。"))

    filt = result("s04_filter")
    if filt:
        n, g, low, doublets, minimum = nums(filt, "n_after", "n_genes_after", "excluded_qc", "excluded_doublets", "min_cells_per_gene")
        if qc.get("qc_mt_kept") and "mt_review_retained" in filt:
            kept = _number(filt["mt_review_retained"])
            lines.append(tr(f"{kept} cells admitted by MT review remained after filtering.",
                            f"经线粒体复核放行的细胞中，过滤后留下 {kept} 个。"))
        if filt.get("filter_mode") == "manual":
            genes, lo, hi, mt = nums(_record(filt.get("manual_limits")), "min_genes", "min_counts", "max_counts", "max_pct_mt")
            limits = f"{lo} ≤ counts ≤ {hi}, genes ≥ {genes}" + (f", MT% ≤ {mt}" if mt != "?" else "")
            lines.append(tr(f"Filtering used manual criteria instead of preview flags: {limits}.",
                            f"过滤采用手动条件而非预览标记：{limits}。"))
        elif filt.get("filter_mode") == "qc_recommendations":
            lines.append(tr("Filtering applied the QC recommendations.", "过滤时采用质控建议。"))
        if filt.get("boundary_version") in ("boundary-v1", "boundary-v2"):
            version = filt["boundary_version"]
            tested, kept, removed = nums(filt, "boundary_tested", "boundary_retained", "boundary_removed")
            lines.append(tr(
                f"Experimental {version}: retested {tested} adaptive MT exclusions and kept {kept}; removed {removed} additional high-risk candidates. Both changes require same-library support. Primary calls did not change. A low secondary score is not a verified singlet.",
                f"试验性边界复测（{version}）：复测 {tested} 个自适应线粒体排除细胞，保留 {kept} 个，另移除 {removed} 个高风险候选。仅在同一文库两项都有依据时改变过滤。原始判定不变，复测低分不能确认单细胞。"))
            lines.append(tr(
                "Retest: MT candidates within 1.1 times the maximum passing MT%, held-out pair maximum <0.05; require a score below both the original cutoff and the retest core median. Additional exclusions required candidate status, pair score ≥0.75, simulated percentile ≥50, co-expression percentile ≥95 and gene count ≥95th percentile per library.",
                "复测：MT 候选不超过通过质控细胞 MT% 最高值的 1.1 倍，留出配对最高分 <0.05，复测分数须低于原阈值和复测核心细胞中位数。额外移除限于配对分 ≥0.75、模拟百分位 ≥50、共表达百分位 ≥95、基因数不低于文库第 95 百分位的双细胞候选。"))
            if version == "boundary-v2":
                lines.append(tr(
                    "Extension: RNA peer candidates could instead enter with held-out maximum <0.15. In expanded libraries, the gene threshold could drop to the 90th percentile only with pair score ≥0.80 and co-expression percentile ≥98.",
                    "扩展条件：RNA 同组候选可改用留出最高分 <0.15 进入复测。在扩展文库中，仅当配对分 ≥0.80 且共表达百分位 ≥98 时，基因数要求可放宽至第 90 百分位。"))
            if filt.get("graph_guard") == "refilter-guard-v1":
                a, b = nums(filt, "proposed_admissions", "proposed_removals")
                status = _choice(filt.get("graph_guard_status"), ("accepted", "blocked", "unavailable"))
                state = {"accepted": "通过并应用", "blocked": "未通过，沿用默认过滤",
                         "unavailable": "无法复核，沿用默认过滤"}.get(status, "?")
                lines.append(tr(
                    f"refilter-guard-v1: proposed {a} admissions and {b} removals. Graph review: {status}. Only accepted proposals were applied. The protocol requires seven neighbor/seed settings, independently refitted PCA and Leiden (resolution 0.5), with pooled and per-library checks. Preview labels are not validated.",
                    f"refilter-guard-v1：拟补回 {a} 个，拟移除 {b} 个。建图复核：{state}。RNA 配对预演分别重算主成分，采用七组邻居数与随机种子、Leiden 分辨率 0.5，核对总体和各文库。预演标签不是真值。"))
        if filt.get("filter_doublets") is False:
            lines.append(tr("Doublet filtering was disabled.", "未按双细胞预测过滤。"))
        elif filt.get("filter_recovered") is False:
            extra = _number(filt.get("retained_recovered"))
            lines.append(tr(f"Only primary calls were removed; {extra} joint calls were retained.",
                            f"仅按原始双细胞判定过滤，保留了 {extra} 个联合判定。"))
        if filt.get("excluded_recovered"):
            extra = _number(filt["excluded_recovered"])
            lines.append(tr(f"The doublet exclusion total includes {extra} joint calls.",
                            f"双细胞排除数中包含 {extra} 个联合判定。"))
        if filt.get("retained_mixture") or filt.get("excluded_mixture"):
            kept, excluded = nums(filt, "retained_mixture", "excluded_mixture")
            lines.append(tr(f"Among mixture calls, {kept} were retained and {excluded} were removed by doublet filtering.",
                            f"混合拟合判定中保留 {kept} 个，按双细胞过滤移除 {excluded} 个。"))
        if filt.get("filter_candidates"):
            extra = _number(filt.get("excluded_candidates"))
            lines.append(tr(f"The doublet exclusion total includes {extra} additional review candidates removed by choice.",
                            f"双细胞排除数中包含按用户选择移除的 {extra} 个额外复核候选。"))
        if _record(filt.get("doublet_tag_counts")):
            lines.append(tr(
                "HTO classifications were compared with RNA calls and actual exclusions by library after filtering, not used for selection. Check tag demultiplexing and CLR margin separately.",
                "过滤后按文库对照 HTO 标签、RNA 判定与实际排除记录，标签不参与筛选。请另行核对解复用方法及 CLR 归一化方向。"))
        if filt.get("remove_mt_genes") is True:
            lines.append(tr("Mitochondrial genes were excluded.", "去除了线粒体基因。"))
        lines.append(tr(f"After excluding {low} cells by QC and {doublets} additional predicted doublets, {n} cells and {g} genes remained (minimum cells per gene: {minimum}).",
                        f"质控剔除 {low} 个细胞，另去除 {doublets} 个预测双细胞，保留 {n} 个细胞和 {g} 个基因（每个基因至少在 {minimum} 个细胞中检出）。"))

    norm = result("s05_normalize")
    if norm:
        target, hvg = nums(norm, "target_sum", "n_hvg")
        flavor = _choice(norm.get("hvg_flavor"), ("seurat", "seurat_v3", "cell_ranger"))
        lines.append(tr(f"Counts were normalized to {target} per cell and log1p transformed. Initial highly variable gene selection ({flavor}) yielded {hvg} genes.",
                        f"每个细胞的总计数归一化至 {target} 并作 log1p 转换。首次筛选高变基因（{flavor}）得到 {hvg} 个基因。"))
    cycle = result("s06_cell_cycle")
    if cycle:
        if "Unknown" not in _record(cycle.get("phase_counts")) and cycle.get("phase_counts"):
            if cycle.get("scoring_dtype") == "float64":
                lines.append(tr("Scanpy scored S and G2/M on a double-precision expression matrix (seed 0).",
                                "Scanpy 在双精度表达矩阵上计算 S 期和 G2/M 期评分（种子 0）。"))
            else:
                lines.append(tr("S and G2/M scores were computed.", "计算了 S 期和 G2/M 期评分。"))
        keys = cycle.get("regressed")
        if isinstance(keys, list) and keys:
            terms = ", ".join(_choice(k, ("pct_counts_mt", "S_score", "G2M_score")) for k in keys)
            lines.append(tr(f"Regressed covariates: {terms}.", f"回归去除的协变量：{terms}。"))

    batch = result("s07_batch")
    if batch.get("correction_performed") is True:
        method = _choice(batch.get("batch_method"), ("Harmony", "BBKNN"))
        version = _version(batch.get("backend_version"))
        groups, features, seed = nums(batch, "n_batches", "integration_features", "random_seed")
        dims = batch.get("dimensions_used")
        pcs = "?"
        if isinstance(dims, list) and dims and all(type(v) is int and 0 <= v < 100000 for v in dims):
            pcs = f"{dims[0]+1}–{dims[-1]+1}" if dims == list(range(dims[0], dims[-1]+1)) else "?"
        lines.append(tr(f"Integration reselected {features} features (Seurat method). {method} {version} used PCs {pcs} across {groups} batches (seed {seed}).",
                        f"整合时以 Seurat 方法重新选择 {features} 个特征。对 {groups} 个批次使用 {method} {version}，选取第 {pcs} 个主成分（种子 {seed}）。"))
    elif batch.get("batch_status") == "correction_failed":
        lines.append(tr("Batch correction failed and was not applied.", "批次校正失败，未应用校正。"))
    elif batch.get("correction_performed") is False or _record(steps.get("s07_batch")).get("status") == "skipped":
        lines.append(tr("Batch correction was not applied.", "未应用批次校正。"))

    clustering = result("s08_clustering")
    graph = _record(clustering.get("clustering"))
    if graph:
        if graph.get("single_capture") is True and not batch:
            lines.append(tr("One capture was clustered without batch correction.",
                            "单文库直接聚类，未应用批次校正。"))
        rep = _choice(graph.get("representation"), ("BBKNN", "X_pca", "X_harmony"))
        if rep == "BBKNN":
            lines.append(tr("Clustering reused the BBKNN graph.", "聚类直接复用 BBKNN 邻接图。"))
        else:
            dims, k = nums(graph, "n_pcs", "n_neighbors")
            search = _choice(graph.get("search"), ("sklearn_exact", "scanpy_auto"))
            lines.append(tr(f"The neighbor graph used {dims} dimensions of {rep} (k={k}, {search}).",
                            f"基于 {rep} 的 {dims} 个维度构建近邻图（k={k}，{search}）。"))
        res, iterations, seed, dist, spread = nums(graph, "resolution", "iterations", "seed", "umap_min_dist", "umap_spread")
        count = _number(clustering.get("n_clusters"))
        lines.append(tr(f"Leiden (igraph, resolution {res}, {iterations} iterations) yielded {count} clusters. UMAP used min_dist={dist} and spread={spread}. Both used seed {seed}.",
                        f"Leiden（igraph，分辨率 {res}，迭代 {iterations} 次）得到 {count} 个簇。UMAP 使用 min_dist={dist}、spread={spread}。两步随机种子均为 {seed}。"))
        for name in ("cell_order", "features", "coordinates", "edges", "weighted_graph", "partition"):
            fingerprint(name, graph.get(name + "_sha256"))
    elif "reference_model" in clustering:
        lines.append(tr("Cells were projected onto a reference.", "细胞投射至参考空间。"))

    markers = result("s09_markers")
    settings = _record(markers.get("marker_settings"))
    if settings.get("method") == "wilcoxon" and settings.get("corr_method") == "benjamini-hochberg":
        genes, p, frac, fc = nums(settings, "tested_genes", "padj_threshold", "min_pct", "logfc_threshold")
        scope = _choice(settings.get("gene_scope"), ("all_genes", "highly_variable", "top_detected"))
        change = "|log2FC|" if settings.get("only_pos") is False else "log2FC"
        version = _version(settings.get("backend_version"))
        limits = f"BH-adjusted P ≤ {p}, {change} ≥ {fc}"
        lines.append(tr(f"Scanpy {version} compared each cluster with the rest using tie-corrected Wilcoxon tests over {genes} genes ({scope}), with Benjamini–Hochberg correction per cluster. Reporting required {limits} and within-cluster detection fraction ≥ {frac}. These exploratory markers are not donor-level tests.",
                        f"Scanpy {version} 对各簇与其余细胞进行并列秩校正的 Wilcoxon 检验，共检验 {genes} 个基因（{scope}），在每个簇内采用 Benjamini–Hochberg 校正。报告条件为校正后 P ≤ {p}、{change} ≥ {fc}、簇内检出比例 ≥ {frac}。此为探索性标记分析，不是供体层面的组间检验。"))
        if settings.get("filter_genes") is True:
            lines.append(tr("Gene-name filters were applied after testing.", "检验后再按基因名过滤。"))
        fingerprint("marker genes", settings.get("tested_gene_sha256"))
    elif markers.get("gene_scope") == "skipped_single_cluster":
        lines.append(tr("Marker testing was skipped (one cluster).", "仅一个簇，未检验标记基因。"))

    ann = result("s10_annotation")
    if ann:
        from .shared.label_agreement import agreement_note
        method = _choice(ann.get("method"), ("score_cluster", "score_cell", "apply", "celltypist",
                                             "pbmc_reference", "rare_immune", "immune_transfer"))
        names = {"score_cluster": tr("cluster marker scores", "按簇标记评分"),
                 "score_cell": tr("per-cell marker scores with cluster voting", "逐细胞标记评分后按簇投票"),
                 "apply": tr("cluster mapping", "簇映射"), "celltypist": "CellTypist",
                 "pbmc_reference": tr("CellTypist (PBMC, broad and subtype predictions)", "CellTypist（PBMC 大类及亚型预测）"),
                 "immune_transfer": tr("CellTypist with experimental atlas review", "CellTypist 联合跨组织图谱复核（实验性）"),
                 "rare_immune": tr("CellTypist with experimental human immune review", "CellTypist 联合人免疫细胞标记复核（实验性）")}
        unknown = _number(ann.get("unassigned_cells", _record(ann.get("composition")).get("Unknown")))
        label = names.get(method, "?")
        lines.append(tr(f"Annotation: {label}. Unassigned cells: {unknown}. Verify predicted labels independently.",
                        f"细胞注释：{label}。未分配细胞：{unknown}。预测标签需独立复核。"))
        if comparison := agreement_note(ann, tr):
            lines.append(comparison)
        if ann.get("partition_version") == "partition-review-v1":
            changed, conflicts, disputed = nums(ann, "partition_changes", "partition_conflicts", "partition_disputed")
            lines.append(tr(
                f"Partition review v1: {changed} labels changed across all review stages. Retained original calls: {conflicts} marker conflicts and {disputed} other disagreements. Not an accuracy estimate.",
                f"分群复核 v1：各复核阶段共调整 {changed} 个标签。另有 {conflicts} 个标记冲突和 {disputed} 个其他分歧，保留原判。这不是准确率。"))
            lines.append(tr(
                "Five two-iteration Leiden runs on the same graph (seeds 13/37/71/101/137; resolution factors 0.8/0.9/1/1.1/1.2). Only T/NK and monocyte/macrophage pairs; ≥4 votes and cell markers, or for Unknown, three votes, two abstentions and ≥3 markers. Opposing anchors can veto changes (lineage_rules.json). Original clustering retained.",
                "同一邻接图运行五次 Leiden（每次迭代两轮，种子 13/37/71/101/137，分辨率倍数 0.8/0.9/1/1.1/1.2）。仅限 T/NK 和单核/巨噬细胞对，一般要求 ≥4 票和细胞自身标记，未分配细胞也可在三票、两次弃权且 ≥3 个标记时复核。竞争谱系标记可否决调整（见 lineage_rules.json）。保留原分群。"))
            lines.append(tr(
                "On the original graph, myeloid changes were restricted to Unknown with ≥2 target anchors and none from the competing type.",
                "在原图上，髓系仅补判未定细胞，要求同向锚定标记至少两个，另一方为零。"))
            if ann.get("neighborhood_version") == "neighborhood-v1":
                n = _number(ann["neighborhood_changes"])
                lines.append(tr(
                    f"Neighborhood review v1: {n} of the changes used cell markers and RNA proxies in ≥4/12 and ≥10/30 nearest neighbors on the original coordinates, excluding self, with ≤1 opposing proxy. These nested checks are correlated.",
                    f"邻域复核 v1：其中 {n} 个调整基于自身标记和原坐标近邻的 RNA 特征（排除自身，同向至少 4/12 且 10/30，反向至多 1 个）。两个邻域并不独立。"))
            if ann.get("graph_version") == "graph-consensus-v1":
                n, low, high = nums(ann, "graph_changes", "graph_low", "graph_high")
                lines.append(tr(
                    f"Graph consensus v1: {n} additional changes within T/NK or monocyte/macrophage, included above. Exact graphs on saved coordinates (neighbors/seed 13/151, 20/157, 26/163), same Leiden resolution, two iterations. Cell support: {high} high, {low} low. Ordinal evidence, not a calibrated probability.",
                    f"跨图共识 v1：T/NK 或单核/巨噬细胞内进一步调整 {n} 个，已计入上文。在原坐标重建精确近邻图（邻居数/种子 13/151、20/157、26/163），Leiden 分辨率不变，迭代两轮。高支持 {high} 个，低支持 {low} 个。证据等级不是校准概率。"))
                if ann.get("graph_reference") is True:
                    lines.append(tr(
                        "CellTypist Immune_All_Low (no cluster voting), score ≥0.75, gap ≥0.25, ≥2 graphs and cell markers. T receptor exception requires all three. The model uses the same RNA and is not independent ground truth.",
                        "CellTypist Immune_All_Low 不作簇投票，分数至少 0.75、差值至少 0.25，需至少两图和自身标记支持。T 受体例外要求三图全票。同一份 RNA 的模型预测不是独立真值。"))
                    fingerprint("Immune_All_Low", ann.get("graph_reference_sha256"))
                else:
                    lines.append(tr("Graph-only changes required three concordant graphs and cell markers, without an external model.",
                                    "跨图共识步骤仅在三图一致且自身标记支持时调整，未使用外部模型。"))
                if ann.get("cell_version") == "cell-first-v1":
                    proposed, changes = nums(ann, "cell_proposals", "cell_changes")
                    lines.append(tr(
                        f"Cell-first v1: {proposed} cell-intrinsic RNA proposals; {changes} changes included above. Within T/NK or macrophage to monocyte, graph majority was not required. Unknown needed two votes. Prior corrections were protected. An enabled reference had to agree.",
                        f"逐细胞判定 v1：自身 RNA 候选 {proposed} 个，调整 {changes} 个，已计入上文。T/NK 间或巨噬转单核无需多数图同意，未分配需两票。保留此前改判；启用参考时必须一致。"))
        if ann.get("stable_version") == "stable-mt-v1":
            queries, suggested, tagged, conflicts = nums(
                ann, "stable_queries", "stable_suggested", "stable_tagged", "stable_conflicts")
            lines.append(tr(
                f"Stable MT sensitivity (stable-mt-v1): {queries} adaptive MT-only exclusions screened; {suggested} RNA suggestions, {tagged} singlet tags, {conflicts} doublet tags among suggestions. Only singlet-tagged suggestions contributed to hypothetical counts. Primary cells, graph and annotations were unchanged.",
                f"线粒体敏感性复核（stable-mt-v1）：筛查 {queries} 个仅因自适应 MT 被排除的细胞，得到 {suggested} 个 RNA 提示，其中 {tagged} 个带单细胞标签，{conflicts} 个带双细胞标签。只有带单细胞标签的提示用于假设计数。主分析细胞、邻接图和注释均未改变。"))
            lines.append(tr(
                "Queries required MT ≤15%, ≥500 genes, genes/counts ≥0.35, ≥750 non-MT counts, HB ≤20% if available and maximum held-out pair score <0.10. Two disjoint variance-ranked panels, each with 24 SVD components, required ≥12/15 same-library neighbors agreeing on the same cluster and assigned type. Hash tags do not certify cell type.",
                "候选条件为 MT ≤15%、≥500 个基因、基因数/计数 ≥0.35、非 MT 计数 ≥750、有 HB 时 HB ≤20%，三次外推配对分均 <0.10。按方差分成两组不重叠基因，每组 24 个 SVD 分量，各须至少 12/15 个同文库邻居支持相同簇和已分配类型。哈希标签不能确认细胞类型。"))
        if method in {"score_cell", "score_cluster"}:
            preset = _choice(ann.get("marker_set"), ("multi_tissue", "canonical", "sc_subtype", "schwannoma_major", "immune_focused", "custom"))
            if preset != "?":
                lines.append(tr(f"Marker panel: {preset}.", f"标记集：{preset}。"))
                fingerprint("Marker panel", ann.get("marker_sha256"))
            if preset == "multi_tissue" and method == "score_cluster":
                lines.append(tr("Exploratory calls required two markers each detected in at least 5% of cells with cluster z ≥ 0.25. Mean z was weighted by the square root of mean detection and the fraction of requested markers detected. Relative margins below 10% were left unassigned.",
                                "探索性注释要求至少两个标记各自在簇内检出率达 5% 且簇均值 z 分数 ≥ 0.25。平均 z 分数按平均检出率的平方根和标记集检出覆盖率加权，前两名相对差距不足 10% 时不分配。"))
        version = ann.get("lineage_version")
        if version in ("lineage-v1", "lineage-v2"):
            revised, conflicts = nums(ann, "lineage_revised", "lineage_conflict")
            isolated = _number(ann.get("lineage_isolated"))
            review = (str(int(conflicts) + int(isolated))
                      if conflicts.isdecimal() and isolated.isdecimal() else "?")
            lines.append(tr(f"{version.capitalize()} checked per-cell T/NK and DC/monocyte/macrophage evidence and screened AT2/erythroid calls for majority macrophage evidence (lineage_rules.json). {revised} revised; {conflicts} conflicting calls retained for review. Cluster summaries require a strict majority.",
                            f"以 {version} 逐细胞核对 T/NK 和树突/单核/巨噬细胞标记，另检查肺泡 II 型及红系簇的巨噬细胞多数证据（lineage_rules.json）。调整 {revised} 个，冲突保留原判 {conflicts} 个。簇汇总需过半数支持。"))
            if version == "lineage-v2":
                lines.append(tr("Additional checks used cluster-supported CD3 co-detection with opposing innate signals, and resident versus recruitment programs. Unassigned monocyte/macrophage ties were flagged for review only. T calls do not establish CD8 identity.",
                                "另核对簇内 CD3 共检出及相反的先天免疫信号、驻留与募集信号。单核与巨噬分数接近的未分配判定仅提示复核。T 大类不等于已确认 CD8 亚型。"))
            lines.append(tr(f"Uncertain calls retained: {review} ({conflicts} conflicts and {isolated} isolated signals).",
                            f"保留原标签待复核共 {review} 个（冲突 {conflicts} 个，孤立信号 {isolated} 个）。"))
            if ann.get("lineage_limited_panel"):
                limited = _number(ann.get("lineage_limited_panel"))
                lines.append(tr(f"Separately, {limited} cells had limited marker coverage.",
                                f"另有 {limited} 个细胞标记覆盖不足。"))
        if method == "pbmc_reference":
            lines.append(tr("Models scored cells independently. Subtype calls were withheld for unassigned broad labels. Observed pairs were not used to relabel cells.",
                            "两套模型分别逐细胞打分。未获大类标签的细胞不报告亚型，未用观察到的组合改写标签。"))
        elif method == "immune_transfer" and ann.get("transfer_version") == "immune-transfer-v1":
            changed, rejected = nums(ann, "transfer_changed", "transfer_rejected")
            lines.append(tr(
                f"Immune-transfer-v1 used Immune_All_High/Low and human lung atlas predictions (doi:10.1038/s41591-023-02327-2) on the same RNA, without cluster voting. Compared with rare immune review, {changed} assignments changed and {rejected} were withheld. Scores are not calibrated accuracy. See reference_model.json and celltypist_evidence.csv.",
                f"免疫图谱复核 v1 在同一份 RNA 上使用 Immune_All_High/Low 和人肺图谱（doi:10.1038/s41591-023-02327-2），不做聚类投票。相对稀有类型复核，调整 {changed} 个、另拒识 {rejected} 个。模型分数不等于准确率，详见 reference_model.json 和 celltypist_evidence.csv。"))
            if ann.get("axis_version") == "myeloid-axis-v1":
                fingerprint("myeloid-axis-v1", ann.get("axis_sha256"))
                n, revised, conflicts, low, temp = nums(
                    ann, "axis_scored", "axis_revised", "axis_conflict", "axis_insufficient", "axis_temperature")
                lines.append(tr(
                    f"Myeloid-axis-v1 used five cohorts and temperature scaling on held-out donor/sample groups (T={temp}). "
                    f"Monocyte/macrophage states: {n} scored, {revised} revised. DC conflicts ({conflicts}) and cells "
                    f"with insufficient evidence ({low}) retained their labels. RNA position is not pseudotime; "
                    "support describes the reference proposal, not final label accuracy.",
                    f"髓系状态模型 myeloid-axis-v1 使用五组参考数据，在留出的供体或样本组上做温度校准（T={temp}）。"
                    f"单核与巨噬状态评分 {n} 个，改判 {revised} 个。树突证据冲突 {conflicts} 个、证据不足 {low} 个，均保留原判。"
                    "RNA 状态不是拟时序；支持度针对参考倾向，不是最终标签的准确率。"))
                if "reliability" in ann:
                    from .shared.annotation_advice import verify
                    if verify(ann):
                        audit = ann["reliability"]
                        fingerprint(audit["version"], audit["sha256"])
                        if screen := audit.get("lineage"):
                            limited = sum(ann["composition"].values()) - screen["supported"]
                            lines.append(tr(
                                f"Lineage-scope-v1 reviewed receptor, granule and competing mononuclear RNA "
                                f"programs before transfer. {screen['granulocytes']} granulocyte assignments; "
                                f"{screen['withheld']} immune calls withheld on structural evidence "
                                f"(included in total withholding); {limited} cells with limited marker panels. "
                                f"{screen['review']} granulocyte signals and {screen['sparse']} sparse myeloid "
                                "calls were flagged for review only. Panel coverage uses the input feature list "
                                "per library where available, not measured protein.",
                                f"谱系复核 lineage-scope-v1 在图谱转移前比较受体、颗粒和单核吞噬细胞 RNA 标记。"
                                f"判为粒细胞 {screen['granulocytes']} 个，因结构细胞信号暂不采用免疫标签 "
                                f"{screen['withheld']} 个（已计入拒识总数），{limited} 个细胞的检查面板覆盖有限。"
                                f"另有 {screen['review']} 个粒细胞信号和 {screen['sparse']} 个髓系证据稀少的标签仅提示复核。"
                                "有分文库基因清单时分别评估覆盖，不代表蛋白实测。"))
                        if extra := audit.get("granulocyte_reference"):
                            fingerprint(extra["version"], extra["sha256"])
                            scored, added, withheld = nums(extra, "scored", "revised", "withheld")
                            lines.append(tr(
                                f"The depth-augmented RNA detection model scored {scored} eligible cells "
                                "(lower bound for missing features). "
                                f"With marker checks and support >=0.90 it accounted for {added} granulocyte "
                                f"updates ({extra['limited']} with limited receptor coverage); extended non-immune "
                                f"programs withheld {withheld} labels. Both are "
                                "subsets of the preceding totals. Support is not a calibrated probability.",
                                f"经模拟测序深度变化训练的 RNA 检出模型为 {scored} 个细胞评分，缺测时取下界。"
                                f"经标记核对且支持度 ≥0.90，改判粒细胞 {added} 个（受体面板受限 {extra['limited']} 个）；"
                                "扩展的非免疫信号使 "
                                f"{withheld} 个标签暂缓采用。两项均已计入前述总数，支持度不是校准概率。"))
                        if fit := audit.get("embedding"):
                            fingerprint(fit["version"], fit["sha256"])
                            matched, switched, added = nums(fit, "matched", "switch", "provisional")
                            if fit["matched"] + fit["distant"] + fit["ambiguous"]:
                                fingerprint("SCimilarity SAIL", fit["encoder"])
                                lines.append(tr(
                                    "SAIL extended SCimilarity (Heimberg et al., doi:10.1038/s41586-024-08411-y) "
                                    "mapped log1p CP10K profiles to donor centroids (>=10,000 panel genes, >=400 "
                                    "detected, >=70% RNA retained, cosine >=0.93, class gap >=0.015, second donor "
                                    f">=0.90 above competing classes). {matched} matched; after the axis step, "
                                    f"{switched} myeloid switches and {added} provisional assignments with RNA support. "
                                    "Conflicting marker programs and incomplete panels can prevent revisions. "
                                    "Similarity does not estimate label accuracy.",
                                    "使用 SAIL 扩展版 SCimilarity（Heimberg 等，doi:10.1038/s41586-024-08411-y），"
                                    "将 log1p CP10K 映射到供体参考中心（面板至少 10000 个基因，检出至少 400 个，"
                                    "保留至少 70% RNA，余弦相似度至少 0.93，类别差至少 0.015，另一供体至少 0.90 且高于竞争类别）。"
                                    f"匹配 {matched} 个，状态轴复核后，结合 RNA 证据改判髓系 {switched} 个，暂定补注 {added} 个。"
                                    "标记冲突或探针覆盖不足时可能保留原判，相似度不代表准确率。"))
                            else:
                                lines.append(tr("SCimilarity skipped: insufficient coverage.",
                                                "覆盖不足，未执行 SCimilarity 推理。"))
                        if check := audit.get("consensus"):
                            fingerprint(check["version"], check["sha256"])
                            mono, macro, recovered = nums(check, "Monocytes", "Macrophages", "recovered")
                            lines.append(tr(
                                "Endpoint-consensus-v1 checked conflicts and unassigned candidates using four "
                                "separate RNA fits (at least 15 genes detected, mean support >=0.65, minimum "
                                ">=0.40, corroborating subtype or atlas prediction). Revisions above include "
                                f"{mono} to monocytes and {macro} to macrophages, plus {recovered} provisional "
                                "assignments from Unknown (broad score >=0.10 and <0.50, axis support >=0.60 "
                                "and >=3 votes). Old support was cleared.",
                                "跨组织模型 endpoint-consensus-v1 用四组独立拟合的 RNA 参考核对分歧和未分配候选"
                                "（至少检出 15 个基因，平均支持度至少 0.65，最低至少 0.40，且亚型或图谱预测支持）。"
                                f"上述调整含改判为单核细胞 {mono} 个、巨噬细胞 {macro} 个，另补注 {recovered} 个"
                                "未分配细胞（大类分数至少 0.10 且低于 0.50，状态支持度至少 0.60 且至少 3 票）。原支持度不再沿用。"))
                        count, paired, gate, low, shift = nums(audit, "assessed", "paired", "gate", "low", "shift")
                        lines.append(tr(
                            f"Label agreement was estimated for {count} retained monocyte/macrophage calls using "
                            f"six cancer cohorts and leave-one-cohort-out sensitivity. Of these, {paired} could "
                            f"be compared with CD163/CD206-sorted synovial RNA (GSE246421). Review priorities: "
                            f"{gate} sorted contrasts, {low} low support, {shift} tissue-sensitive. "
                            f"Support withheld for {audit['scope']:,} weak or conflicting immune profiles. "
                            "For matching broad calls, pooled support averaged the two logits. "
                            "This support audit did not change labels. It does not measure protein or accuracy.",
                            f"对 {count} 个保留的单核或巨噬标签估计参考一致性，逐一留出六个癌种评估敏感度。"
                            f"其中 {paired} 个可对照 CD163/CD206 分选的滑膜 RNA（GSE246421）。优先复核："
                            f"分选对照分歧 {gate} 个、低支持 {low} 个、对组织敏感 {shift} 个。"
                            f"另有 {audit['scope']:,} 个免疫证据弱或有冲突的细胞暂不评分。"
                            "大类标签相同时在对数几率尺度上取平均。本项未改变标签，不是配对蛋白测量或实测准确率。"))
                        if (sub := audit.get("comparison")) and sub["n"]:
                            size = sub["n"]
                            lines.append(tr(
                                f"Among {size:,} matched scored cells, mean pooled support was "
                                f"{sub['expected']/size:.1%} versus {sub['matches']/size:.1%} exact label agreement.",
                                f"{size:,} 个有参考标签和综合支持度的细胞中，平均综合支持度为 "
                                f"{sub['expected']/size:.1%}，同名一致率为 {sub['matches']/size:.1%}。"))
                        if audit.get("sample_review"):
                            lines.append(tr(
                                "Sample review v1 flagged samples with at least 20 cells and at least 10% of "
                                "cells showing dominant epithelial, stromal or vascular RNA (at least two hits).",
                                "分样本复核 v1：上皮、间质或血管标记至少检出两个且强于免疫标记的细胞"
                                "达到 20 个并占样本至少 10% 时提示核对。"))
                            if test := audit["sample_review"].get("holdout"):
                                lines.append(tr(
                                    f"Leaving each of {test['donors']:,} donors out ({test['cells']:,} paired cells), "
                                    "other donors informed score selection and a capped bias offset. "
                                    f"Donor-mean Brier loss: pooled {test['original']:.4f}, candidate "
                                    f"{test['candidate']:.4f}. Diagnostic only, no predictions replaced.",
                                    f"逐一留出 {test['donors']:,} 名供体（{test['cells']:,} 个可比细胞），"
                                    f"用其他供体选择分数并限制偏差修正幅度。供体等权 Brier 误差：原综合分 "
                                    f"{test['original']:.4f}，候选分 {test['candidate']:.4f}。仅作核对，不替换预测。"))
        elif method == "rare_immune":
            changed, conflicts = nums(ann, "rare_adjusted", "rare_conflicts")
            rule = _choice(ann.get("rare_ruleset"), ("immune-review-v1",))
            lines.append(tr(
                f"After independent broad and fine predictions, per-cell marker rules ({rule}, log1p CP10K) reassigned {changed} cells. Labels were retained for {conflicts} DC/monocyte conflicts. Subtypes were withheld on changed calls. Scores describe original predictions only. See reference_model.json for gene panels and disabled rules.",
                f"两套模型分别预测大类与亚型后，用逐细胞标记规则（{rule}，log1p CP10K）调整 {changed} 个细胞。另有 {conflicts} 个 DC 与单核证据冲突，保留原标签。变更后不沿用原亚型，分数仅代表原始预测。标记集和未启用的规则见 reference_model.json。"))
            if ann.get("granulocyte_scope") == "supported":
                revised = _number(ann.get("granulocyte_updates"))
                lines.append(tr(
                    f"Granulocyte review (receptor programs and granulocyte-reference-v1 where covered) revised {revised} named phagocyte calls. These checks reuse the same RNA.",
                    f"粒细胞复核（受体表达及检测覆盖允许时的 granulocyte-reference-v1）调整 {revised} 个已有吞噬细胞标签。各项复核使用同一份 RNA。"))
            elif ann.get("granulocyte_scope") in ("unconfirmed_species", "limited_panel"):
                lines.append(tr("Granulocyte review was skipped due to species or panel limitations.",
                                "受物种信息或检测面板限制，未执行粒细胞复核。"))
            if ann.get("state_version") == "state-map-v1":
                added = _number(ann.get("state_updates"))
                counts = _record(ann.get("state_counts"))
                uncertain, conflict, missing = (_number(counts.get(k, 0)) for k in ("uncertain", "discordant", "insufficient"))
                lines.append(tr(
                    f"Human blood mapping (state-map-v1; doi:10.1038/s41586-024-07575-x) added {added} DC2 calls with tissue and marker support (≥80% features matched, ≥20 detected per cell, family score ≥0.75, decision margin ≥1, stable in ≥7/8 gene omissions). Uncertain: {uncertain}; conflicts: {conflict}; insufficient: {missing}. Stability is not accuracy.",
                    f"人血液映射（state-map-v1；doi:10.1038/s41586-024-07575-x）与组织和标记共同支持补注 {added} 个 DC2（基因匹配 ≥80%，每细胞检出 ≥20 个，家族分数 ≥0.75，决策分差 ≥1，轮换去除基因组后至少 7/8 次一致）。不确定 {uncertain}，冲突 {conflict}，不足 {missing}。稳定性不代表准确率。"))
            if ann.get("atlas_version") == "atlas-v1":
                if ann.get("atlas_missing"):
                    lines.append(tr("Atlas mapping skipped: incomplete panel.", "图谱标记不全，跳过映射。"))
                else:
                    mapped, added = nums(ann, "atlas_mapped", "atlas_updates")
                    lines.append(tr(
                        f"Donor-balanced rank mapping (atlas-v1, 118 genes, Joseph et al., doi:10.1002/path.5751) matched {mapped} cells. Of the final DC2 calls, {added} required atlas, tissue, sorted-reference and marker agreement on unresolved cells. Spearman margins are not probabilities.",
                        f"用供体等权的秩图谱（atlas-v1，118 基因，Joseph 等，doi:10.1002/path.5751）匹配 {mapped} 个细胞。最终 DC2 中有 {added} 个由图谱、组织模型、分选参考和标记共同支持补注，仅限未定型细胞。Spearman 相关差值不是概率。"))
                    fingerprint("atlas-v1", ann.get("atlas_sha256"))
            if ann.get("precursor_version") == "precursor-v1":
                n = _number(ann.get("precursor_updates"))
                lines.append(tr(
                    f"Of the state additions, {n} required the FLT3 alternative (precursor-v1): two tissue votes, lineage checks, support ≥0.90, margin ≥2, and agreement under all eight omissions.",
                    f"血液映射补注中有 {n} 个依赖 FLT3 备选规则（precursor-v1）：至少两个组织模型、谱系检查、支持分 ≥0.90、分差 ≥2 且八次扰动全部一致。"))
            if ann.get("bridge_version") == "cross-review-v1" and not ann.get("bridge_missing"):
                n = _number(ann.get("bridge_updates"))
                lines.append(tr(
                    f"Cross-reference review (cross-review-v1) added {n} unresolved DC2 calls before optional blood mapping. At least two tissue votes, marker checks and sorted-reference or rank-atlas agreement were required. The independent audit did not vote.",
                    f"跨组织复核（cross-review-v1）在可选血液映射前从未定型细胞中补注 {n} 个 DC2。要求至少两个组织模型、标记检查以及分选参考或秩图谱支持。独立复核不参与决策。"))
            if ann.get("dc2_audit_version") == "dc2-audit-v1":
                if ann.get("dc2_audit_missing"):
                    lines.append(tr("Independent DC2 review was skipped due to missing panel genes.",
                                    "因缺少所需基因，未进行独立 DC2 复核。"))
                else:
                    values = _record(ann.get("dc2_audit_counts"))
                    a, b, c, d, e = nums(values, "supported", "ambiguous", "conflict", "insufficient", "candidate")
                    lines.append(tr(
                        f"An independent 68-gene boosted-tree review (dc2-audit-v1; Pelka et al., doi:10.1016/j.cell.2021.08.003) compared scores with both classes in separate calibration donors. Of DC2 calls, {a} were supported, {b} ambiguous, {c} conflicting and {d} insufficient. Additional candidates: {e}. Empirical tail ranks do not estimate identity probabilities. No labels changed.",
                        f"用独立的 68 基因提升树（dc2-audit-v1；Pelka 等，doi:10.1016/j.cell.2021.08.003）将分数与独立校准供体的两组参考分布比较。DC2 中支持 {a} 个、模糊 {b} 个、冲突 {c} 个、证据不足 {d} 个，另有候选 {e} 个。经验尾部占比并非身份概率，未据此修改标签。"))
                    fingerprint("dc2-audit-v1", ann.get("dc2_audit_sha256"))
            if ann.get("dc2_consensus_missing"):
                lines.append(tr("DC2 consensus was skipped due to missing markers.", "因缺少标记，未进行 DC2 一致性复核。"))
            elif ann.get("immune_tissue") == "cross_tissue":
                updates, dc2 = nums(ann, "dc2_consensus_updates", "dc2_calls")
                lines.append(tr(
                    f"Cross-tissue review (myeloid-v1, dc2-consensus-v1) added {updates} of {dc2} DC2 labels. This required CD1C, a sorted-v1 cosine margin > 0.05 and at least two of three tissue votes with lineage checks. Median DC2 support (dissent = 0) is not a calibrated probability.",
                    f"跨组织复核（myeloid-v1、dc2-consensus-v1）在 {dc2} 个 DC2 中补充 {updates} 个。需 CD1C、分选参考 sorted-v1 余弦相似度差 > 0.05、三个组织参考至少两票及谱系检查。DC2 支持分数取中位数（反对票计零），并非校准概率。"))
                fingerprint("myeloid-v1", ann.get("tissue_sha256"))
                fingerprint("sorted-v1", ann.get("sorted_sha256"))
            if ann.get("immune_tissue") in ("blood", "lung", "gut"):
                tissue = ann["immune_tissue"]
                version_tag = _choice(ann.get("tissue_version"), ("myeloid-v1",))
                updates, dc2 = nums(ann, "tissue_updates", "dc2_calls")
                lines.append(tr(
                    f"The {tissue} reference ({version_tag}, multinomial logistic regression) refined {updates} calls. Direct calls required 0.85 for DC2 and 0.95 for monocytes or macrophages with marker support. Blood does not predict macrophages. Myeloid detail includes {dc2} DC2 calls within broad DC. Scores are not calibrated probabilities.",
                    f"使用{dict(blood='外周血', lung='肺与气道', gut='肠道')[tissue]}参考（{version_tag}，多项逻辑回归）细分或调整 {updates} 个标签。直接判定需标记支持，DC2 分数至少 0.85，单核或巨噬细胞至少 0.95；血液模型不预测巨噬细胞。DC 大类中共细分出 {dc2} 个 DC2。分数未经概率校准。"))
                consensus = ann.get("dc2_consensus_version")
                if consensus in ("dc2-consensus-v1", "dc2-consensus-v2") and not ann.get("dc2_consensus_missing"):
                    n = _number(ann.get("dc2_consensus_updates"))
                    lines.append(tr(
                        f"These refinements include {n} additional DC2 labels ({consensus}) with lineage checks and ≥2 votes across blood, lung and gut models; scores below 0.85 required unanimity.",
                        f"上述调整包含 {n} 个补充 DC2（{consensus}），需谱系检查及血液、肺、肠道模型至少两票，分数低于 0.85 时需一致通过。"))
                    if consensus == "dc2-consensus-v2":
                        lines.append(tr("Unresolved myeloid calls could also be refined with unanimous votes, ≥2 core markers and no competing hits. Lung cells with ≥3 resident markers additionally required CD1C or CD1E. The audit model did not vote.",
                                        "未决髓系细胞也可在三票一致、核心标记至少两个且无竞争标记时补注。肺组织中驻留标记至少三个时还需 CD1C 或 CD1E。独立复核模型不参与投票。"))
                if tissue == "lung" and "dc2_overlap" in ann:
                    overlap, = nums(ann, "dc2_overlap")
                    lines.append(tr(
                        f"At least three resident macrophage markers were detected in {overlap} DC2 calls. This flag alone did not change labels.",
                        f"其中 {overlap} 个 DC2 检出至少三种驻留巨噬细胞标记，仅提示复核，不据此改判。"))
                fingerprint(version_tag, ann.get("tissue_sha256"))
                if ann.get("sorted_version") == "sorted-v1":
                    added, conflicts, skipped = nums(ann, "sorted_updates", "sorted_conflicts", "sorted_skipped")
                    lines.append(tr(
                        f"Of these refinements, {added} required corroboration from sorted-cell centroids (sorted-v1, DC2 cosine margin > 0.05 over monocytes and macrophages, tissue score >= 0.85 and marker support). {conflicts} discordant DC2 calls were retained; {skipped} cells lacked panel coverage. Similarity is not a probability.",
                        f"上述调整中有 {added} 个依赖分选细胞中心复核（sorted-v1，DC2 相对单核、巨噬细胞的余弦相似度差 > 0.05，组织模型分数 ≥ 0.85 且有标记支持）。保留 {conflicts} 个冲突 DC2 原判；{skipped} 个细胞标记覆盖不足。相似度不等于概率。"))
                    fingerprint("sorted-v1", ann.get("sorted_sha256"))
        models = ann.get("reference_models")
        for item in models[:3] if isinstance(models, list) else []:
            model = _record(item)
            name = _choice(model.get("model"), (*MODEL_NAMES, state_mapping.MODEL))
            v = _version(model.get("celltypist_version"))
            cutoff = _number(model.get("min_confidence"))
            trained, runtime = (_version(model.get(k)) for k in ("sklearn_training", "sklearn_runtime"))
            lines.append(tr(f"CellTypist {v}: {name}, minimum confidence {cutoff}; scikit-learn (training/runtime): {trained}/{runtime}.",
                            f"CellTypist {v}：{name}，最低置信度 {cutoff}；scikit-learn（训练/运行）：{trained}/{runtime}。"))
            fingerprint(name, model.get("model_sha256"))

    scores = result("s11_modules")
    if scores:
        scored, total = nums(scores, "n_modules", "set_count")
        method = _choice(scores.get("score_method"), ("scanpy", "aucell"))
        lines.append(tr(f"Gene scores: {method} scored {scored}/{total} gene sets per cell.",
                        f"基因集评分：使用 {method} 逐细胞评分，成功 {scored}/{total} 个基因集。"))
    panel = result("s15_genepanel")
    if panel:
        genes, figures = nums(panel, "n_genes", "n_figures")
        lines.append(tr(f"Gene expression panel: {genes} genes, {figures} figures.",
                        f"基因表达面板：{genes} 个基因，{figures} 张图。"))
    if len(lines) == 2:
        lines.append(tr("No supported recorded methods.", "暂无可供整理的分析记录。"))
    for title, packages in ((tr("Clustering environment", "聚类环境"), _record(graph.get("versions"))),
                            (tr("Export environment (not evidence of use)", "导出环境（不代表分析时使用）"),
                             {**installed, "scAtelier": __version__})):
        versions = [f"{key} {_version(packages[key])}" for key in
                    ("scAtelier", "scanpy", "anndata", "numpy", "scipy", "scikit-learn", "igraph", "pynndescent", "umap-learn", "scrublet")
                    if key in packages]
        if versions:
            lines.append(f"## {title}\n\n" + ", ".join(versions))
    if fingerprints:
        lines.append("## SHA-256\n\n" + "\n".join(fingerprints))
    return "\n\n".join(lines) + "\n"
