"""Beginner-readable analysis help for the scAtelier GUI."""

from __future__ import annotations

from dataclasses import dataclass
from html import escape

from scatelier.engine.shared.i18n import get_language


@dataclass(frozen=True)
class HelpContent:
    overview: str
    principle: str
    when_to_use: str
    outputs: str
    tips: str = ""


def _lang() -> str:
    return "zh" if get_language() == "zh" else "en"


PAGE_HELP = {
    "home": {
        "zh": HelpContent(
            "从这里创建或打开一个项目文件夹。scAtelier 会把数据、检查点、图表、表格和分析进度都保存在这个项目里，重启软件后也能继续。",
            "项目文件夹相当于一次分析的工作台：原始输入只读取，所有中间结果和导出文件写入 outputs 与 checkpoint 文件，避免结果散落。",
            "每次开始新课题、换一批样本、或继续旧分析时都先回到这里。AI 助手默认可用离线模式；接入 API Key 后可调用外部大模型。",
            "项目状态、已完成步骤、失败步骤、最新检查点、运行环境和 AI 可用性。",
            "小白建议：先 Create Project，再到 Project Setup 载入数据；不要直接覆盖旧项目文件夹。",
        ),
        "en": HelpContent(
            "Create or open the project folder here. scAtelier stores data state, checkpoints, figures, tables, and progress inside that folder so work can resume after restart.",
            "The project folder is the workspace for one analysis. Inputs are read in place; outputs and checkpoints are written to the project to keep results organized.",
            "Start here for every new study, sample batch, or resumed analysis. The AI assistant can run in offline mode by default; external LLMs need an API key.",
            "Project status, completed/failed steps, latest checkpoint, runtime readiness, and AI availability.",
            "Beginner path: Create Project, then load data in Project Setup. Avoid reusing an old project folder for a new dataset.",
        ),
    },
    "setup": {
        "zh": HelpContent(
            "把 10x、h5ad 或表达矩阵载入项目，并记录样本名与分组。载入成功后，后续所有分析都会使用项目里的 AnnData 对象。",
            "不同格式会被统一转换为 AnnData：细胞在 obs，基因在 var，表达矩阵在 X，后续步骤会在同一对象上逐步增加 QC 指标、降维、聚类和注释。",
            "只在项目刚开始或需要重新载入原始数据时使用。多样本分析时，请确保样本名和分组能反映实验设计。",
            "载入后的细胞数、基因数、样本数，以及 s01_load 检查点。",
            "常见路径：10x 文件夹、filtered_feature_bc_matrix.h5、或 .h5ad 文件。样本名建议短而稳定，例如 Tumor_01。",
        ),
        "en": HelpContent(
            "Load 10x, h5ad, or expression-matrix data into the project and record sample/group labels. Later steps use the AnnData object stored in the project.",
            "Input formats are normalized into AnnData: cells in obs, genes in var, expression in X, then QC, embeddings, clusters, and annotations are added step by step.",
            "Use this at the beginning of a project or when reloading raw data. For multi-sample work, sample and group names should match the study design.",
            "Loaded cell/gene/sample counts and the s01_load checkpoint.",
            "Typical inputs are a 10x folder, filtered_feature_bc_matrix.h5, or an .h5ad file. Use stable sample names such as Tumor_01.",
        ),
    },
    "export": {
        "zh": HelpContent(
            "归档当前分析分支的图表、细胞标签、UMAP/tSNE 坐标、参数和环境信息，便于整理结果或交给合作者。",
            "根据项目中仍有效的步骤记录收集已登记产物，按目录整理并生成文件校验值。缺失文件会警告；不会把未登记或已失效的旧结果当作当前结果。",
            "完成主要分析后使用。运行时自动识别项目与分支，通常无需调整高级选项。此包不包含表达矩阵，也不能作为项目直接重开。",
            "outputs/19-export 下独立的导出目录与 analysis_bundle.zip；内含图表、元数据、步骤状态、参数、候选引用和校验清单。",
            "保留原项目和数据。分享前检查细胞/样本标识、路径、自由文本及脚本；已知密钥字段会遮盖，但不等于完成隐私审查。引用需按实际使用的方法复核。",
        ),
        "en": HelpContent(
            "Archive the current branch's figures, tables, cell labels, UMAP/tSNE coordinates, parameters and environment for collaborators or record keeping.",
            "Collect registered artifacts of current completed steps and record file checksums. Missing files raise warnings; unregistered and invalidated outputs are not treated as current results.",
            "Use after the main analysis. Project and branch are detected automatically; advanced options usually need no changes. Expression matrices are excluded and this bundle cannot be reopened as a project.",
            "A separate export directory under outputs/19-export and analysis_bundle.zip, with results, metadata, step status, parameters, candidate citations and a checksum manifest.",
            "Keep the original project and data. Review identifiers, paths, free text and scripts before sharing. Known credential fields are redacted, not a complete privacy review. Check citations against methods actually used.",
        ),
    },
}


MODULE_HELP = {
    "s01_load": {
        "zh": HelpContent(
            "载入原始单细胞表达数据并合并样本，是所有流程的入口。",
            "读取 10x/h5ad/矩阵后生成 AnnData，并保留样本来源，后续 QC 和批次校正都依赖这些元数据。",
            "新建项目后第一步运行；如果数据已经在项目中，不需要重复运行。",
            "AnnData 对象、样本信息、s01_load 检查点。",
            "载入前先确认基因名格式和样本分组，后面会省很多事。",
        ),
        "en": HelpContent("Load raw single-cell expression data and merge samples.", "Inputs become one AnnData object with sample metadata used by QC and batch correction.", "Run first in a new project; skip if the project already has loaded data.", "AnnData, sample metadata, and checkpoint.", "Check gene names and sample groups before loading."),
    },
    "s02_qc": {
        "zh": HelpContent(
            "预览细胞质量并给出过滤建议；本页保留全部细胞和基因。",
            "adaptive 按每个样本的中位数和 MAD 标记离群细胞；manual 只使用固定阈值。UMI/基因数使用 log1p 尺度，线粒体比例只检测上尾。",
            "加载原始整数 counts 后运行，检查图中的红色细胞和样本汇总，再运行双细胞检测与细胞过滤。",
            "每细胞指标、排除原因、样本汇总、实际阈值和 QC 图；不删除数据。",
            "MAD 一般 3-5，默认 5 较宽松；MT 上限常用 10-25%，需考虑组织类型。少于 20 个细胞或 MAD 为零时使用固定阈值。",
        ),
        "en": HelpContent("Preview quality and filtering recommendations while retaining every cell and gene.", "Adaptive QC uses sample-specific median/MAD bounds on log1p counts and genes, plus an upper MT% bound. Manual QC uses fixed thresholds.", "Run on raw integer counts; review red flagged cells and sample summaries before doublet detection and filtering.", "Per-cell reasons, sample summaries, thresholds, and plots; no data are deleted.", "MAD distance commonly 3-5; default 5 is permissive. MT limits often 10-25%, depending on tissue. Samples under 20 cells or zero MAD use fixed limits."),
    },
    "s03_doublets": {
        "zh": HelpContent("识别疑似双细胞，并明确记录哪些细胞没有完成检测。", "Scrublet 模拟双细胞，用精确近邻计算分数；需要原始整数 counts。未检测不等于 singlet。", "QC 预览后按独立捕获文库运行；文库列必须对应实际捕获实验，不能使用疾病分组代替。", "逐细胞分数、预测标签、检测状态、模拟分数和文库覆盖率；虚线标记原始阈值或联合分数下限。混合拟合补检、候选和仅提示默认保留，其余联合判定默认在过滤页移除。", "expected doublet rate 常见 0.01-0.10，按上样量设置。精确近邻在大文库上可能较慢；未验证百万细胞双细胞检测。小文库会标为未检测；过滤时可明确选择不移除双细胞。"),
        "en": HelpContent("Detect doublets and explicitly track cells without a prediction.", "Scrublet simulates doublets with exact nearest-neighbor scoring and requires raw integer counts. Untested never means singlet.", "Run after QC per capture library; use actual library identities, not disease groups.", "Per-cell scores, labels, status, simulated scores and library coverage. Dashed lines show the primary cutoff or joint floor. Mixture calls, candidates and watch flags are kept by default. Other joint calls are removed at filtering.", "Expected doublet rate often 0.01-0.10; set by loading. Exact neighbors may be slower for large libraries; million-cell doublet detection is unvalidated. Tiny libraries remain untested and require an explicit decision at filtering."),
    },
    "s02_ambient": {
        "zh": HelpContent("可选：估计并扣除空滴中游离 RNA 对细胞 counts 的污染。", "SoupX 用同一捕获文库的未过滤滴矩阵估计背景谱，结合临时聚类估计污染比例。保留 counts_original，按文库分别处理。", "QC 预览之后、过滤及标准化之前。必须提供与细胞条码、基因及原始 counts 匹配的 raw_feature_bc_matrix；只有 filtered 矩阵不能校正。", "校正后的整数 counts、每文库污染比例、背景谱和重新计算的 QC；失败时不改变输入。", "默认自动估计；群体单一或污染信号弱时可能拒绝估计，不要强行提高比例。校正后请重新检查 QC，再继续过滤。"),
        "en": HelpContent("Optionally estimate and remove ambient RNA from cell counts.", "SoupX models background from matched unfiltered droplets and estimates contamination using temporary clusters. Each capture is processed separately; counts_original is preserved.", "After QC preview and before filtering/normalization. Requires a matched raw_feature_bc_matrix with identical cell barcodes, features, and original counts; filtered cells alone are insufficient.", "Corrected integer counts, per-library fractions, soup profiles, and refreshed QC. Failure leaves input unchanged.", "Automatic by default. Homogeneous samples or weak contamination may not support estimation; do not force a larger fraction. Review QC again before filtering."),
    },
    "s04_filter": {
        "zh": HelpContent("确认并应用 QC 建议，在这一步统一删除细胞和低检测基因。", "默认使用 QC 预览保存的逐样本建议；选择 manual 时才使用本页高级选项中的固定阈值。", "检查 QC 图和双细胞检测覆盖率后运行。未检测细胞不能被当作 singlet；如需保留，请关闭移除双细胞。", "过滤后的数据、保留比例和逐细胞保留/排除原因表。", "避免过度过滤，尤其是少见群体；若全部细胞或基因将被删除，软件会停止并保留原数据。"),
        "en": HelpContent("Apply reviewed QC recommendations and remove cells and low-detection genes here.", "Uses saved sample-specific QC recommendations by default. Manual mode uses the thresholds under Advanced Options.", "Review QC and doublet coverage first. Untested cells require disabling Remove Doublets or completing detection.", "Filtered data, retention statistics, and a decision/reason table for every input cell.", "Avoid losing rare populations. A filter removing every cell or gene is blocked without changing the input."),
    },
    "s05_normalize": {
        "zh": HelpContent("标准化测序深度、对数转换，并选择高变基因。", "每个细胞总量归一到 target_sum，log1p 稳定方差，高变基因用于 PCA/聚类以减少噪音。", "过滤后、细胞周期/批次/聚类前运行。", "normalized/log 数据、高变基因标签、PCA 相关输入。", "常用 target_sum=10000；HVG 通常 2000-5000，大数据可适当增加。"),
        "en": HelpContent("Normalize library size, log-transform counts, and select highly variable genes.", "Counts are scaled to target_sum, log1p stabilizes variance, and HVGs focus PCA/clustering on informative genes.", "Run after filtering and before cell-cycle, batch, and clustering.", "Normalized/log data, HVG labels, and PCA-ready input.", "Common target_sum=10000; HVGs often 2000-5000."),
    },
    "s06_cell_cycle": {
        "zh": HelpContent("计算细胞周期评分，并可回归细胞周期/线粒体影响。", "用 S 期和 G2/M 期标记基因的得分判断周期状态；回归会从表达矩阵中去除这些连续协变量的线性影响。", "当细胞周期驱动聚类而不是研究重点时使用；肿瘤增殖研究可只评分不回归。", "S 期和 G2/M 期得分、阶段标签、阶段分布图、可选回归后的矩阵。", "回归会改变下游差异表达解释，建议在结果中说明。"),
        "en": HelpContent("Score cell cycle and optionally regress cell-cycle/mitochondrial effects.", "S/G2M markers assign phase; regression removes linear effects of selected covariates.", "Use when cycling drives clusters but is not the study focus; proliferation studies may score without regression.", "S/G2M scores, phase labels, and optional regressed matrix.", "Regression affects downstream DE interpretation; document the choice."),
    },
    "s07_batch": {
        "zh": HelpContent("评估并校正样本、批次或测序轮次带来的非生物差异。", "Harmony 校正 PCA 低维表示；BBKNN 直接构建批次平衡近邻图。两者都尽量减少 batch_key 解释的技术偏移并保留真实细胞状态。", "多样本或多批次数据聚类前运行。若批次和生物分组完全重合，需谨慎解释。", "校正前后 UMAP/PCA、批次混合图和供聚类使用的表示或近邻图。", "batch_key 通常是 sample/batch；n_pcs 20-50；HVG 2000-5000。"),
        "en": HelpContent("Assess and correct non-biological sample, batch, or sequencing-run effects.", "Harmony corrects a PCA representation; BBKNN directly builds a batch-balanced neighbor graph. Both aim to reduce technical variation while preserving cell states.", "Run before clustering for multi-sample data. Be careful when batch is confounded with biology.", "Before/after embeddings and the corrected representation or neighbor graph used for clustering.", "batch_key is usually sample/batch; n_pcs 20-50; HVGs 2000-5000."),
    },
    "s07_assess": {
        "zh": HelpContent("在不重新校正、不改动后续分析的前提下，比较校正前后的三项 scIB 诊断。", "细胞类型 ASW 衡量标签分离度；批次 ASW 在每类细胞内部评估批次重叠，再对可评估类型等权平均；图连通性衡量同类细胞是否连通。三者都越高越好，但不是显著性、准确率或完整 scIB 总分。", "有已复核的细胞类型、批次标签和 PCA/Harmony 等表示后使用。不能用被测方法生成的标签证明它自己正确；批次与类型/实验条件混杂时，无法据此判定校正成功。", "前后指标、同类内批次分数、采样细胞 ID、排除记录、方法版本和对比图。评估只读，不清除聚类、注释或差异分析。", "默认最多 2000 个细胞，按类型/批次分层，前后用相同细胞；允许 100-5000，近邻默认 15。Unknown/Unresolved 和缺失标签排除并记录。BBKNN 只有图，校正后 ASW 显示不可评估；图连通性单独不能证明批次混合。不要用 UMAP/tSNE 计算这些分数。"),
        "en": HelpContent("Compare three scIB diagnostics without rerunning correction or changing downstream analyses.", "Label ASW measures cell-type separation; batch ASW measures batch overlap within each cell type, then averages evaluable types equally; graph connectivity measures same-type connectedness. Higher is better, but these are not significance, accuracy or a full scIB aggregate.", "Use with reviewed labels, batches and PCA/Harmony or other documented latent representations. Labels derived from the tested method create circular evaluation. Confounded batches/conditions cannot establish successful correction.", "Before/after metrics, within-type batch scores, sampled cell IDs, exclusions, backend versions and a comparison plot. Assessment is read-only and preserves clustering, annotation and DE state.", "Default up to 2000 cells with proportional label/batch sampling; before and after use identical cells. Allowed 100-5000, neighbors default 15. Unknown/Unresolved and missing labels are excluded with evidence. BBKNN has no corrected latent representation, so after-ASW is unavailable; connectivity alone cannot establish mixing. Do not use UMAP/tSNE scores."),
    },
    "s08_clustering": {
        "zh": HelpContent("常规模式运行 Leiden/UMAP；按需大数据模式进行参考子集分析并投影全部细胞。", "大数据模式分块处理所有原始计数并做 CP10K/log1p；只在参考子集选择高变基因、拟合非中心化 SVD、Leiden 与 UMAP，再用近邻加权投影其他细胞。不是全量 Leiden/UMAP。", "常规模式在标准化/批次处理后运行。按需模式可从原始 counts 直接开始，但不含双细胞、环境 RNA 或批次校正。", "常规图/聚类；大数据输出逐细胞 QC、参考聚类、投影、邻居一致率和可恢复模型数组。一致率不是细胞类型准确率。", "n_neighbors 10-30；维数 20-50；resolution 0.2-1.5。大数据参考默认 30000 个细胞（1000-100000）、2000 个高变基因（200-4000）；增大参考有助于覆盖稀有群但耗时更长。参考 QC 默认至少 200 基因、MT≤20%，低质量细胞保留并标记，不静默删除。"),
        "en": HelpContent("Standard mode runs Leiden/UMAP; on-demand mode fits a reference subset and projects every cell.", "Large-data mode processes all raw counts with CP10K/log1p, but fits HVGs, uncentered SVD, Leiden and UMAP only on sampled reference cells. Other cells use weighted reference-neighbor projection, not all-cell Leiden/UMAP.", "Standard mode follows normalization/batch handling. On-demand mode starts from raw counts but does not include doublet, ambient RNA or batch correction.", "Standard graphs/clusters, or all-cell QC, reference labels, projection, neighbor agreement and restorable model arrays. Agreement is not annotation accuracy.", "Neighbors 10-30; dimensions 20-50; resolution 0.2-1.5. Large-data reference: 30000 cells by default (1000-100000), 2000 HVGs (200-4000). Larger references may cover rare populations better at higher cost. Reference QC defaults to at least 200 genes and MT≤20%; low-quality cells remain explicitly labeled."),
    },
    "s09_markers": {
        "zh": HelpContent("为每个聚类寻找 marker genes，支持细胞类型复核。", "真实 Scanpy Wilcoxon 比较每群与其余细胞，结合 BH 校正后 P 值、表达比例与 logFC 筛选；多重校正仅覆盖本次实际测试的基因集。", "聚类后提供探索性 marker 证据，不代替有供者重复的条件间差异分析。", "完整排名、筛选后 marker、每群 top genes、分群与基因范围来源记录；当前结果可在交互注释中查看。", "padj 常用 0.05；min_pct 0.1-0.25；logFC 0.25-1。关闭正向限制后按 logFC 绝对值筛选，保留负向基因。默认大数据只测试 HVG/候选基因，不能当作全转录组检验。"),
        "en": HelpContent("Find cluster markers to support cell-type review.", "Actual Scanpy Wilcoxon compares each cluster against the rest, filtering by BH-adjusted p-value, expression fraction and logFC. Multiplicity correction covers only the genes actually tested.", "Exploratory cluster evidence, not a replacement for donor-replicated condition comparisons.", "Full rankings, filtered markers, top genes and grouping/gene-scope provenance. Current results are available inside interactive annotation.", "Adjusted p-value commonly 0.05; min_pct 0.1-0.25; logFC 0.25-1. Disabling positive-only uses absolute logFC and retains negative markers. The large-data default tests HVGs/candidates, not the whole transcriptome."),
    },
    "s10_annotation": {
        "zh": HelpContent("人外周血样本可选 PBMC 参考注释。其他组织请按来源选择合适的模型或标记集。", "PBMC 模式用 CellTypist 的两套人免疫参考逐细胞预测大类与亚型，不用群多数票覆盖少数细胞。稀有类型复核是实验选项，固定 0.5 阈值，结合多个标记调整大类，变更后不沿用原亚型。单核冲突保留原判。仅明确组织时选外周血、肺与气道或肠道参考。髓系细分单列 DC2，大类仍是 DC。组织模型需标记支持及分数达标（DC2 0.85、单核或巨噬 0.95），血液模型不预测巨噬。缺少权重时按需下载，表达数据在本机处理。", "适用于已分群的单细胞表达数据。标记评分是探索性方法，不是参考图谱；单一基因阳性不能证明身份。", "主图显示大类。表格菜单中的“稀有细胞复核”列出变更和冲突，两个模型的分数均不等于正确率。复核细胞可比较群内类型；搜索基因后在表格中按类型或亚型统计。逐细胞预测、分数、模型信息和群组成写入项目。", "最低模型分数 0–1，默认 0.5；低分记为 Unknown，分数并非正确率。至少两类各有 ≥3 个且占群内 ≥5% 时提示混合群，这是复核提示，不是显著性检验。"),
        "en": HelpContent("For human blood, select the PBMC reference. For other tissues choose an appropriate model or marker set.", "PBMC mode scores each cell independently with broad and fine human immune CellTypist models. Experimental rare review uses a fixed 0.5 model cutoff and multiple markers. It clears subtypes on changed calls and keeps DC labels for DC/monocyte conflicts. Keep General unless the tissue matches. Tissue review requires markers and a minimum score of 0.85 for DC2 or 0.95 for monocytes and macrophages. Blood does not predict macrophages. Myeloid detail separates DC2 within broad DC.", "Use clustered expression data. Marker scoring is exploratory; one positive gene does not establish identity.", "The plot shows broad labels. Rare cell review lists changes and conflicts. Neither model score estimates accuracy. Review cells for within-cluster counts. The gene table groups by type or subtype. Cell-level evidence and model metadata are saved with the project.", "Minimum model score: 0 to 1, default 0.5. Low scores remain Unknown. Scores are not calibrated accuracy. Mixed flags require two known labels each with at least 3 cells and 5% of the cluster; they are review prompts, not tests."),
    },
    "s11_modules": {
        "zh": HelpContent("用内置基因集或文章提供的 GMT 评估每个细胞的功能状态。", "默认 Scanpy 评分减去表达量匹配的对照基因；AUCell 调用 decoupler，计算基因集在单细胞高表达排序中的富集。优先使用 lognorm，否则用 X，须确认已归一化且未回归。", "可靠注释后比较 EMT、IFN 等候选状态；不需要先有 UMAP。", "逐细胞评分、分组均值、已有嵌入上的图，以及匹配/缺失/歧义基因记录。", "每集至少匹配 3 个唯一基因，常用 5-200；AUCell 默认前 5% 基因。小面板可能偏倚。分数不是细胞类型概率、显著性或跨基因集可比的绝对活性。组间推断仍须供者重复。"),
        "en": HelpContent("Evaluate per-cell functional states using built-in gene sets or published GMT signatures.", "Scanpy subtracts expression-matched control genes. AUCell uses decoupler to score enrichment in each cell's highest-ranked genes. Prefer lognorm, otherwise X; verify normalized, non-regressed input.", "Explore candidate EMT, IFN, and other states after reviewed annotation; UMAP is not required.", "Per-cell scores, group means, existing embedding plots, and matched/missing/ambiguous gene evidence.", "At least 3 uniquely matched genes per set; commonly 5-200. AUCell uses the top 5% by default. Small panels may bias results. Scores are not probabilities, significance, or absolute activity comparable across sets. Group inference still needs biological replicates."),
    },
    "s12_subcluster": {
        "zh": HelpContent("选择已复核的注释列和一个细胞群，在该群内部重新聚类。保留原来的大类标签和全局 UMAP。", "优先从 counts 重新 CP10K/log1p；已有 lognorm 则保持尺度。只对该子集的高变基因缩放并做 PCA，再重新近邻、Leiden 和 UMAP。标记基因在未缩放的表达上检验。", "粗注释完成后使用。选择细胞群并运行；随后在本页打开交互注释，查看的是该群自己的亚群 UMAP。少于 30 个细胞明确跳过。", "逐细胞亚群编号、独立 UMAP、marker 表、参数来源和候选亚型；重开项目后仍可查看。没有内置签名的大类保持 Unknown，供人工复核。", "Leiden 分辨率常从 0.2–1.0 探索；HVG 通常 1,000–3,000，PC 10–50，近邻 10–30。分群不等于新细胞类型；marker 为探索性证据，不是供者层面的条件检验。"),
        "en": HelpContent("Select a reviewed label column and one population to re-cluster internally, preserving broad labels and the global UMAP.", "Counts are normalized once to CP10K/log1p; an existing lognorm layer keeps its scale. Only subset HVGs are scaled for PCA, then a new graph, Leiden and UMAP are computed. Marker testing uses unscaled expression.", "Use after broad annotation. Select a population, run, then open this page's interactive annotation to see its own subset UMAP. Fewer than 30 matching cells are explicitly skipped.", "Per-cell subcluster IDs, a separate UMAP, marker tables, settings and candidate subtype labels persist across reopening. Populations without built-in signatures remain Unknown for review.", "Typical exploratory starting ranges: resolution 0.2–1.0, 1,000–3,000 HVGs, 10–50 PCs and 10–30 neighbors. Clusters are not validated new cell types; markers are exploratory, not donor-level condition tests."),
    },
    "s13_deg": {
        "zh": HelpContent("比较条件间的基因表达，或选择细胞比例比较。", "默认 pseudobulk 汇总供者/条件原始 counts 后用 DESeq2；配对时阻断供者，协变量须可辨识。比例比较按每个供者/条件的全部已标注细胞计算分母，用供者标签置换检验和供者 bootstrap 95% 区间；配对时仅交换同一供者内的条件。", "可靠注释后比较疾病/对照、处理前后。Wilcoxon 仅探索细胞分布；细胞多不能替代生物学重复。", "基因差异表或细胞类型比例表，以及供者计数、分母、排除记录和统计设计。比例效应为分组 1 减分组 2 的百分点；不能用于 GSEA。", "至少每组 2 个供者或 2 对，推荐更多；仅 3 对时双侧精确检验最小 p=0.25。比例变化不代表绝对细胞扩增；当前比例检验不调整协变量，不是 Milo/scCODA/propeller。padj 常用 0.05；小样本区间不稳定。"),
        "en": HelpContent("Compare gene expression or cell-type proportions between conditions.", "Pseudobulk sums donor/condition counts before DESeq2 with donor blocking and identifiable covariates. Proportion comparison uses all labeled cells per donor/condition as denominator, donor-label permutation and donor-bootstrap 95% intervals; paired labels swap only within donors.", "Use after reviewed annotation for disease/control or treatment contrasts. Wilcoxon is exploratory; many cells cannot replace biological replicates.", "Gene or proportion tables, donor counts, denominators, exclusions and design evidence. Proportion effects are group 1 minus group 2 in percentage points and cannot feed GSEA.", "At least 2 donors per group or 2 pairs; more are preferable. With only 3 pairs, the smallest exact two-sided p-value is 0.25. Relative changes do not imply absolute expansion. Proportion testing does not adjust covariates and is not Milo/scCODA/propeller. Common FDR 0.05; small-sample intervals are unstable."),
    },
    "s14_gsea": {
        "zh": HelpContent("基于当前分支已保存的差异分析，检查预先定义的基因集是否偏向排序列表两端。不扫描旧 CSV，也不只使用显著基因。", "默认使用带方向的检验统计量；正 NES 倾向差异分析的 Set1，负 NES 倾向 Set2。按实际 GMT 覆盖选择基因 ID 或符号；重复标识和不可检验行会排除并记录，不平均统计量。", "完成差异分析后运行。GMT 留空仅演示六组内置签名，不是完整通路库。研究分析请选用合适物种/版本的 GMT，并核对覆盖率。", "原始/筛选富集表、实际排序、排除原因、集合覆盖、GMT 副本、参数及源文件校验。计算完成但无显著条目会明确报告；没有成功计算则失败。", "高级选项中的集合大小按匹配后的基因数执行，不会偷偷调低。固定种子便于复查；低置换次数会限制概率分辨率。基因集置换不能代替供者层面的重复设计。"),
        "en": HelpContent("Enrich predefined gene sets from the saved current-branch DEG ranking, not arbitrary old CSVs or only significant genes.", "Default ranking uses the signed test statistic: positive NES favors DEG Set1, negative NES favors Set2. Identifier style follows GMT overlap. Duplicate identifiers and untestable rows are excluded with evidence; statistics are never averaged.", "Run after differential expression. A blank GMT demonstrates six illustrative signatures, not a complete pathway database. For research, use the appropriate species/version and inspect coverage.", "Full/filtered results, exact ranking, exclusions, coverage, a saved GMT, settings and source hashes. A computed null is reported as such; no successful computation is a failure.", "Size bounds apply to matched genes and are never reduced silently. Retain the seed for review; low permutation counts limit probability resolution. Gene-set permutation does not replace biological replication."),
    },
    "s15_genepanel": {
        "zh": HelpContent("生成指定基因或基因集的可视化面板，适合检查 marker、候选基因和文章图。", "在 UMAP、violin、dotplot 或 heatmap 中展示目标基因的表达分布。", "注释复核、展示关键基因、或复现文献图时使用。", "基因表达图、模块面板和导出图片。", "每张图建议不超过 20-40 个基因，过多会降低可读性。"),
        "en": HelpContent("Create visualization panels for selected genes or gene sets.", "Target genes are shown across UMAP, violin, dotplot, or heatmap views.", "Use for annotation review, key-gene display, or reproducing paper figures.", "Expression panels and exported images.", "Keep each figure to about 20-40 genes for readability."),
    },
    "s16_trajectory": {
        "zh": HelpContent("在已复核的同一谱系中探索连续状态，不把无关细胞混合后当作分化轨迹。", "DPT 从明确起点计算扩散拟时序；PAGA 只概括分组间无方向连通性。所选细胞重新建图，不沿用裁切后的全局图。优先已有 Harmony/PCA；没有时用子集标准化表达拟合 PCA。", "先选细胞类型列和分析群。DPT 必须选择有依据的起点群；群内取表示空间中最接近中心的细胞，实际 ID 会保存。需要精确起点时可在高级选项输入 ID。", "拟时序及连通状态、扩散坐标或 PAGA 连接矩阵、实际表示/近邻图、参数校验与可选基因趋势。与起点断开的细胞不排序；原全局坐标和标签保持。", "近邻数常用 10-30，PC 常用 15-50，须检查批次/谱系影响；BBKNN 平衡边不会保留。趋势用未缩放表达，常用 6-24 基因，0 为关闭；不进行显著性检验。拟时序不是实际时间、谱系证明或因果方向。"),
        "en": HelpContent("Explore continuous states within a reviewed lineage; unrelated cell types do not establish a differentiation trajectory.", "DPT computes diffusion pseudotime from an explicit root. PAGA summarizes undirected group connectivity. Selected cells get a rebuilt graph, not a sliced global graph. Prefer saved Harmony/PCA; otherwise fit subset PCA on normalized expression.", "Choose the label column and population. DPT requires a justified root group; its nearest-centroid representative and exact ID are recorded. An advanced cell ID can specify the precise root.", "Pseudotime/reachability, diffusion coordinates or PAGA adjacency, actual representation/graph, checksums/settings and optional trends. Root-disconnected cells stay unordered; global labels/coordinates are preserved.", "Common starting ranges: 10-30 neighbors and 15-50 PCs; review batch/lineage effects. BBKNN-balanced edges are not retained. Trends use unscaled expression; 6-24 genes or 0 to disable, without significance testing. Pseudotime is not elapsed time, lineage proof or causality."),
    },
    "s17_cellchat": {
        "zh": HelpContent("根据已复核的细胞群与人类配体受体资源，提出候选互作；不是实测信号或因果证据。", "示例 Python 检验比较平均表达乘积，用细胞标签置换并对全部匹配检验作 BH 校正；保留零分数，不只筛原始 P 值。LIANA 单独汇总多种方法的排名，不是独立交叉验证，排名不是 P 值。可选 R CellChat 处理复合物并使用自身推断流程。", "选择真实注释列，至少两个合格群。基因 ID 根据已有符号列匹配，歧义符号排除。当前资源为人类，不自动转换物种；不应直接用于小鼠。优先 lognorm，否则从 counts 归一化；拒绝缩放残差。", "所有检验的原始 P/校正 P、抽样细胞与排除原因、基因映射和覆盖、资源副本、每个后端的实际参数/状态及独立输出。重点群采用精确匹配，不改变检验家族。重跑不覆盖旧文件，不新建表达矩阵检查点。", "每群最少细胞常用 10-50，最多抽样默认 500；固定种子便于核对。200 次置换的最小 P 为 1/201，影响 FDR 分辨率。高级选项可仅在同一样本/供者内置换，但仍不是供者层面推断；LIANA/CellChat 使用合并抽样细胞。多个后端同意也不是生物学验证。"),
        "en": HelpContent("Generate candidate interactions from reviewed groups and human LR resources, not measured signaling or causal evidence.", "Illustrative Python tests compare mean-expression products using cell-label permutations and global BH correction, including zero scores. LIANA separately aggregates method ranks; these are not p-values or independent validation. Optional R CellChat uses complexes and its own inference procedure.", "Choose actual labels with at least two eligible groups. Resolve IDs through existing symbols, excluding ambiguity. Current resources are human; no species conversion or direct mouse support is claimed. Prefer lognorm, otherwise normalize counts; refuse residuals.", "Raw/adjusted p-values, actual sampled IDs/exclusions, gene mapping/coverage, resource copies, per-backend options/status and separate outputs. Focus uses exact labels without changing the test family. Runs are isolated; no new matrix checkpoint is written.", "Common minimum 10-50 cells/group; cap defaults to 500. Retain the seed. At 200 permutations the minimum p-value is 1/201, limiting FDR resolution. Optional within-sample/donor permutations are still not donor-level inference; LIANA/CellChat pool sampled cells. Backend agreement is not biological validation."),
    },
    "s18_knk": {
        "zh": HelpContent("在复核过的同类细胞中提出候选网络扰动假说，不能预测表达上调或下调。", "scTenifoldKnk 用原始 counts 建一次参考网络，每个目标分别移除出边，再进行流形对齐和差异调控评分。多个目标是独立单基因敲除，不是联合敲除。FC 是网络距离比值，不是表达倍数。", "选择真实注释列和一个至少 20 细胞的群，输入 1-20 个候选特征 ID 或无歧义符号。输入已是同一群时可明确选择该模式。优先 layers/counts，否则仅接受非负整数 X；不从 raw 恢复已移除基因。", "每个目标的完整/筛选结果、独立 KO 重叠图、抽样细胞、实际输入面板、参考网络、流形坐标、参数与文件校验。原表达矩阵与标签保持，不新增整矩阵检查点；重跑不覆盖旧结果。", "先试 100-500 基因与 100-500 细胞，最多 1500 基因，网络内存随基因数平方增长。FDR 默认 0.05，所有汇总使用相同 FDR/距离比值条件并排除本次目标。随机种子控制抽样/网络/张量，但后端流形求解器未开放种子，保存坐标可精确重算评分。结果取决于细胞群、抽样和基因面板，不是全转录组验证，也不能替代 CRISPR 实验。"),
        "en": HelpContent("Generate candidate network perturbations within a reviewed population, not expression up/down predictions.", "scTenifoldKnk fits one raw-count reference network. Each target independently loses outgoing edges, followed by manifold alignment and differential-regulation scoring. Multiple targets are separate single-gene KOs, not a joint KO. FC is a network distance ratio, not expression fold change.", "Choose an annotation column and exact population with at least 20 cells, then 1-20 feature IDs or unambiguous symbols. Explicitly choose preselected-input mode only for a coherent population. Prefer layers/counts; otherwise require nonnegative integer X. Removed raw features are never restored.", "Full/selected target tables, independent-KO overlap, sampled IDs, actual count panel, WT tensor, manifold coordinates, settings and checksums. Preserve labels/matrices, avoid duplicate expression checkpoints and keep previous runs.", "Start with 100-500 genes and 100-500 cells; at most 1500 genes as memory grows quadratically. Default FDR 0.05; summaries share the FDR/network-ratio filter and exclude each KO target. Seeds control sampling/network/tensor, not the upstream manifold eigensolver. Saved coordinates allow exact score replay. Findings depend on population, sample and panel; neither whole-transcriptome validation nor experimental CRISPR evidence."),
    },
    "s19_export": PAGE_HELP["export"],
    "s20_llm": {
        "zh": HelpContent("用自然语言解释结果、生成分析建议、整理图注或帮助选择下一步。", "scAtelier 会把项目状态、关键指标和可见结果压缩成上下文，再交给离线助手或已配置的大模型。", "任何不确定下一步、需要解释图表、或想把结果写成文字时使用。", "建议、摘要、图注草稿、marker 解释和下一步计划。", "离线模式不需要 API Key；外部模型需要在 Home 设置 provider 和 key。"),
        "en": HelpContent("Use natural language to explain results, draft captions, suggest next steps, or interpret markers.", "scAtelier compresses project status, metrics, and visible results into context for the offline helper or configured LLM.", "Use whenever you need interpretation, next-step guidance, or writing help.", "Suggestions, summaries, caption drafts, marker explanations, and plans.", "Offline mode needs no API key; external models require provider/key settings on Home."),
    },
}


GENERIC_PARAM_HELP = {
    "annotation_col": ("使用哪一列已有标签来确定细胞群。人工复核标签与自动候选标签应分别看待；不会更改该列。", "Existing label column defining the population. Distinguish reviewed labels from automated candidates; this column is preserved."),
    "label_key": ("明确选择人工复核或独立参考的细胞类型列。不要把批次、实验分组、自动聚类编号当成独立的正确标签。缺失或 Unknown/Unresolved 标签会排除并记录。", "Explicitly choose reviewed or independent reference cell types, not batch, condition or unreviewed cluster IDs. Missing and Unknown/Unresolved labels are excluded with evidence."),
    "before_rep": ("校正前高维表示。软件校正产生 X_pca_batch，保留实际选择的 PC；导入对象可选 X_pca。前后需要相同细胞和可比维度，不用 UMAP/tSNE。", "Pre-correction latent representation. X_pca_batch preserves the PCs actually selected for correction; imported objects may use X_pca. Match cell identities and comparable dimensions; never use UMAP/tSNE."),
    "after_rep": ("Harmony 通常为 X_harmony；BBKNN 选 neighbors，只评估存储的近邻图，校正后 ASW 不可用。导入其他表示时需了解其含义和尺度。", "Usually X_harmony for Harmony. For BBKNN choose neighbors: stored graph assessment only, with no after-correction ASW. Understand the meaning/scaling of other imported representations."),
    "quality_neighbors": ("表示型评估为前后两组相同采样细胞各建 kNN 图，默认 15，常用 10-30。只用于诊断，不覆盖分析图；BBKNN 使用原有图，不按此参数重建。", "For embedding diagnostics, rebuild kNN separately on the same before/after sample. Default 15, commonly 10-30. Does not replace analysis graphs. BBKNN uses its stored graphs, not this setting."),
    "before_graph": ("仅 BBKNN 图评估使用。默认 scatelier_uncorrected_connectivities，由本版校正模块保留。旧项目缺少此图时需要重新校正；不会用不匹配的采样图冒充前后比较。", "BBKNN graph mode only. Defaults to scatelier_uncorrected_connectivities, retained by current correction. Older projects without it need a fresh correction; unmatched sampled graphs are not substituted."),
    "dims": ("用于批次校正的 PC 范围，从 1 开始，例如 1:30；起始与结束都会生效，结束超过实际 PC 数时记录截断。常用 1:20 至 1:50。", "One-based PC range for correction, e.g. 1:30. Both bounds are used; an upper bound beyond available PCs is clamped and recorded. Commonly 1:20 to 1:50."),
    "reference_cells": ("仅用于按需大数据模式。默认随机选 30000 个质控通过细胞拟合参考；常用 10000-100000。参考之外仍逐块计算和投影，稀有群可能遗漏。", "On-demand mode only. Fit a reference on 30000 QC-passing cells by default; commonly 10000-100000. Other cells are processed and projected in blocks; rare populations may be missed."),
    "reference_hvgs": ("仅在参考子集选择的高变基因数，常用 1000-4000；不代表删除原始矩阵的其他基因。", "Variable genes selected on the reference only, commonly 1000-4000. Other source genes remain available."),
    "reference_min_genes": ("参考训练细胞最低检出基因数，默认 200，常用 200-500；不通过的细胞仍保留并标记。", "Minimum detected genes for reference training: default 200, commonly 200-500. Failing cells remain explicitly labeled."),
    "reference_max_mt": ("参考训练细胞最高线粒体计数比例，默认 20%，常用 10-25%；需根据组织调整。", "Maximum mitochondrial count percentage for reference training: default 20%, commonly 10-25%; adapt to tissue."),
    "random_seed": ("控制参考抽样及随机模型的种子；保留相同值有助于复现，默认 0。", "Seed for reference sampling and randomized models. Retain the same value for reproducibility; default 0."),
    "replicate_col": ("选择独立生物学个体（患者/供者），不能把单个细胞或技术捕获文库当作重复。同一个体同一条件的多个捕获会先合并。", "Select independent biological individuals (patient/donor), not cells or technical captures. Captures from one donor and condition are summed together."),
    "paired_design": ("同一患者在两个条件均有样本时开启，模型按患者配对。至少 2 对，推荐 3 对以上；细胞再多也不能弥补供者不足。", "Enable when the same donors occur in both conditions; the model blocks by donor. At least two pairs, preferably three or more. More cells do not replace donors."),
    "covariates": ("仅 pseudobulk：用逗号分隔年龄、批次等列，供者/条件内须一致。混杂或冗余设计会拒绝。细胞比例置换检验必须留空，不会静默忽略协变量。", "Pseudobulk only: comma-separated age/batch columns constant within donor/condition; confounded/redundant designs are rejected. Leave empty for proportion permutation; covariates are never silently ignored."),
    "drop_incomplete_pairs": ("默认不自动删除不完整配对。仅在核对设计后开启，排除没有两种条件的供者，并在输出中记录。", "Incomplete pairs are not silently removed. Enable only after reviewing the design; exclusions are recorded."),
    "min_cells_per_replicate": ("每个供者/条件至少需要的细胞数，常用 10-30。低于阈值的汇总会排除，不代表增加了重复数。", "Minimum cells per donor/condition, commonly 10-30. Smaller aggregates are excluded; this does not increase replicate count."),
    "min_pseudobulk_counts": ("基因在所有汇总样本中的最低总 counts，默认 10；用于移除极低计数基因。", "Minimum total gene counts across pseudobulk aggregates; default 10 removes extremely low counts."),
    "group_col": ("选择实验条件列，例如 treatment 或 tissue_region，不是供者列。正 log2FC 表示分组 1 高于分组 2。", "Choose the experimental-condition column, such as treatment or tissue_region, not donor ID. Positive log2FC means group 1 exceeds group 2."),
    "load_mode": ("auto 对超过 512 MB 的单个 h5ad 按需读取；backed 始终按需浏览；memory 完整载入用于预处理。浏览模式不复制表达矩阵，原文件需保持可用。", "Auto reads a single H5AD over 512 MB on demand; backed always browses on demand; memory fully loads for preprocessing. Browsing does not copy expression; keep the source file available."),
    "sample_table": ("CSV 每行一个捕获文库，必需 sample,path,group,donor 列；raw_data_path 可选。路径可相对 CSV 所在目录。", "CSV with one capture per row and sample,path,group,donor columns; optional raw_data_path. Paths may be relative to the CSV folder."),
    "cell_metadata": ("可选 CSV，第一列为精确细胞 ID，覆盖全部输入细胞。可添加供体、条件、独立类型标签 reference_label。HTO_classification.global 可填 Singlet、Doublet、Negative，用于核对质控、双细胞检出和实际去留，不参与过滤决策。按编号而非行号匹配。",
                      "Optional CSV: first column exact cell IDs for all inputs. Add donor, condition and optionally reference_label for a post-annotation name check. HTO_classification.global (Singlet, Doublet, Negative) checks QC, RNA doublet calls and actual exclusions without driving selection. Align by ID, not position."),
    "raw_data_path": ("同一捕获文库的未过滤 10x H5 或矩阵文件夹，包含细胞外的空滴；多文库请在样本表逐行填写，不能复用混合矩阵。", "Matched unfiltered 10x H5 or matrix folder including empty droplets. For multiple captures, supply one raw path per sample-table row; never reuse a pooled matrix."),
    "library_col": ("独立捕获文库的标识列，通常是 sample；不要使用疾病分组或患者列合并不同捕获。", "Capture-library identity, usually sample. Do not pool distinct captures using disease group or donor ID."),
    "contamination": ("0 表示由 SoupX 自动估计。手动比例通常在 0.01-0.20，最高允许 0.5；仅在有外部证据时指定，不是越高越好。", "0 asks SoupX to estimate automatically. Manual fractions often 0.01-0.20, allowed up to 0.5; specify only with external evidence, not to maximize removal."),
    "score_threshold": ("0 自动估计。阈值缺失或偏高时可联合判定。达到 1,000 个细胞的文库还可检查异常共表达和混合拟合，单一分数不触发补检。手动设置大于 0 且不超过 1 的阈值可关闭联合判定。", "0 estimates a cutoff. Missing or high cutoffs may trigger joint calls. Libraries with at least 1,000 cells may also be checked for unusual co-expression and mixture fit; neither acts alone. A manual cutoff above 0 (up to 1) disables joint calls."),
    "filter_mixture": ("默认保留混合拟合补检的细胞。核对文库与高 RNA 单细胞后，开启此项才将这些判定连同其他联合判定一起移除。", "Keep mixture calls by default. After checking library identity and high-RNA singlets, enable to exclude these along with other joint calls."),
    "filter_recovered": ("关闭后只按 Scrublet 原始判定移除，保留联合判定；无原始阈值的文库不会按双细胞过滤。", "Turn off to remove only primary Scrublet calls. Libraries without a primary cutoff will have no doublet exclusions."),
    "filter_candidates": ("复核候选默认保留，启用此项才移除；仅提示的细胞不因此移除。请先核对高 RNA 单细胞。", "This option also removes review candidates, never watch-only cells. Check high-RNA singlets first."),
    "qc_method": ("自适应按样本使用缩放 MAD，高 RNA 单独提示。默认排除 MT 超限细胞，完成双细胞检测和多组织注释后可查看质控敏感性，不改变分群。试验性线粒体复核会实际放行部分仅 MT 超限的细胞（不超过 15% 和用户上限），请另建分支。保守保护单独复核低 RNA 或零值偏多的 MT（≤10%）。手动使用固定界限。",
                  "Adaptive uses scaled MAD per sample. MT exclusions stay outside clustering; see QC sensitivity after doublet detection and multi-tissue annotation. Experimental MT review actually admits some MT-only exclusions up to 15% and the user cap. Compare on a branch. Guarded QC reviews low RNA or zero-heavy MT (≤10%). Manual uses fixed limits."),
    "cap_high_rna": ("开启时自适应模式提示高 RNA，只有明确填写的上限才排除高值。关闭后忽略两项 RNA 上限，保留下限、线粒体比例和双细胞检查。",
                     "Adaptive mode flags high RNA and enforces explicit ceilings only. Off ignores both RNA ceilings but keeps lower limits, MT% and doublet checks."),
    "n_mads": ("一般 3–5，越大越宽松。自适应的低计数、低基因数和高线粒体界限用 1.4826 倍中位绝对偏差；固定界限仍有效。", "Usually 3–5. Larger is looser. Adaptive low counts, low genes and high MT use 1.4826 times raw MAD. Fixed limits still apply."),
    "qc_batch_key": ("每个独立样本分别估计 QC 分布，通常使用 sample。", "Estimate QC distributions independently per sample, usually sample."),
    "filter_mode": ("qc_recommendations 使用 QC 页保存的建议；manual 使用高级选项中的固定阈值。", "qc_recommendations applies saved QC flags; manual uses fixed thresholds under Advanced Options."),
    "boundary_review": ("试验性，默认关闭。另建分支比较。复测部分仅线粒体超限细胞，同时检查高风险双细胞。七组邻接图预演通过后才更改名单。较慢，仍可能误删或改变注释。预演最多支持 2 万个保留细胞。",
                        "Experimental, off by default. Compare a separate branch. Retest MT-only exclusions and high-risk candidates. Seven graph probes must pass before changing the cell set. Slower; may still remove singlets or shift labels. Up to 20,000 retained cells."),
    "min_confidence": ("CellTypist 对最终标签的模型分数低于此值则保留为 Unknown；不是经过校准的正确率。", "Cells below this model score for their assigned CellTypist label remain Unknown; the score is not calibrated accuracy."),
    "min_ncount": ("过滤总 UMI 太少的细胞；过低常见于空滴或破碎细胞。常用 500-1000。", "Remove cells with too few total UMIs, often empty droplets or damaged cells. Typical 500-1000."),
    "max_ncount": ("自动（0）仅复核高计数；手动或严格模式使用 50000。填写正数即设置硬上限。", "Auto (0): review high counts; manual and strict use 50000. Positive values set a hard ceiling."),
    "min_nfeature": ("每个细胞至少检测到的基因数。常用 200-500。", "Minimum detected genes per cell. Common 200-500."),
    "max_nfeature": ("自动（0）仅复核高基因数；手动或严格模式使用 8100。填写正数即设置硬上限。", "Auto (0): review high gene counts; manual and strict use 8100. Positive values set a hard ceiling."),
    "max_mt_percent": ("允许的最高线粒体比例；组织新鲜度好时常用 10-15%，压力组织可放到 20-25%。", "Maximum mitochondrial percentage; often 10-15% for fresh samples, 20-25% for stressed tissues."),
    "mt_pattern": ("识别线粒体基因的正则表达式。人/鼠常见 MT- 或 mt-。", "Regular expression for mitochondrial genes, commonly MT- or mt-."),
    "species": ("物种会影响线粒体基因识别和内置 marker。", "Species affects mitochondrial gene detection and built-in markers."),
    "remove_mt_genes": ("是否从下游矩阵移除线粒体基因；通常保留 QC 指标、移除表达特征。", "Whether to remove mitochondrial genes from downstream matrices; commonly keep metrics but remove features."),
    "expected_doublet_rate": ("预期双细胞比例。10x 常见 1%-10%，细胞加载越多越高。", "Expected doublet fraction. 10x commonly 1%-10%; higher loading means higher rate."),
    "batch_key": ("obs 中代表样本/批次的列名，例如 sample 或 batch。", "obs column identifying sample/batch, such as sample or batch."),
    "batch_method": ("批次校正方法。Harmony 适合多数多样本场景；BBKNN 直接构建批次平衡近邻图。", "Batch correction method. Harmony fits most multi-sample workflows; BBKNN directly builds a batch-balanced neighbor graph."),
    "batch_enabled": ("是否真正执行批次校正；关闭时仅保留原始结构。", "Whether to perform correction; off keeps the original representation."),
    "target_sum": ("每个细胞归一化后的总表达量，常用 10000。", "Total counts per cell after normalization, commonly 10000."),
    "n_hvg": ("标准化时选择的高变基因数，默认 2,000，常用 2,000-5,000。批次校正单独选择整合特征。", "Select variable genes during normalization (default 2,000; typically 2,000-5,000). Batch correction selects its own features."),
    "hvg_number": ("多批次整合会重新选择高变基因（默认 3,000，常用 2,000-5,000），供整合与后续分析使用。单批次跳过校正，沿用标准化的选择。", "Integration reselects variable genes (default 3,000; typically 2,000-5,000) for batch correction and downstream analyses. A single batch keeps the normalization selection."),
    "hvg_flavor": ("高变基因算法。seurat_v3 常用于 10x UMI 数据。", "HVG algorithm. seurat_v3 is common for 10x UMI data."),
    "n_neighbors": ("近邻图每个细胞连接的邻居数；小值更局部，大值更平滑。常用 10-30。", "Neighbors per cell in the graph; smaller is local, larger is smoother. Common 10-30."),
    "n_pcs": ("用于近邻/批次/聚类的主成分数量。常用 20-50。", "Principal components used for neighbors/batch/clustering. Common 20-50."),
    "leiden_resolution": ("聚类精细度；越高细胞群越多。常用 0.2-1.5。", "Clustering granularity; higher gives more clusters. Common 0.2-1.5."),
    "umap_min_dist": ("UMAP 点之间最小距离；小值更紧凑，大值更分散。常用 0.1-0.5。", "UMAP minimum distance; smaller is compact, larger is spread out. Common 0.1-0.5."),
    "umap_spread": ("UMAP 整体展开程度，常用 1.0。", "Overall UMAP spread, commonly 1.0."),
    "cluster_key": ("用于分组的 obs 列，如 leiden、cell_type 或 cell_type_fine。", "obs column used for grouping, such as leiden, cell_type, or cell_type_fine."),
    "celltype_col": ("代表细胞类型/亚群的 obs 列名。", "obs column containing cell-type/subtype labels."),
    "method": ("选择分析方法；默认值通常是最稳妥的入门选项。", "Analysis method; the default is usually the safest beginner option."),
    "marker_set": ("按组织和物种选择标记集。多组织簇评分在分群稳定性表中列出自身 RNA 候选。T/NK 和单核/巨噬的强证据可独立于簇多数；杀伤信号不能单独证明 NK 身份，T 大类不代表 CD8 亚型。",
                   "Match markers to tissue and species. Multi-tissue cluster scoring shows cell RNA proposals under Partition stability when available. Strong T/NK and monocyte evidence can outweigh a cluster majority. Cytotoxicity alone does not establish NK identity; a T call does not establish a CD8 subtype."),
    "graph_reference": ("默认关闭。仅用于已确认的人类免疫数据。使用 CellTypist 细分类模型核对三图共识，分数至少 0.75、领先至少 0.25 时才考虑调整。不是独立实验真值。首次使用可能需要下载模型。",
                        "Off by default. Confirmed human immune data only. A CellTypist fine prediction must score at least 0.75 with a gap of at least 0.25 to corroborate graph calls. Not independent ground truth. First use may require a model download."),
    "custom_markers_json": ("自定义 marker JSON，用于覆盖或补充内置 marker。", "Custom marker JSON to override or extend built-in markers."),
    "cluster_mapping_json": ("手动 cluster-to-cell-type 映射 JSON，适合专家复核后固化注释。", "Manual cluster-to-cell-type mapping JSON for reviewed annotations."),
    "lineages": ("从所选注释列中选择实际细胞群；精确匹配标签，不会按字母片段误选其他细胞。", "Select an actual population from the chosen label column. Labels are matched exactly, not by substrings."),
    "broad_method": ("默认直接使用所选注释列，不会偷偷重注释。只有主动选择评分方法才生成临时大类候选标签，不改原注释。", "The default uses the chosen labels without silently re-annotating. Explicit marker rescoring creates temporary broad candidates, preserving original labels."),
    "min_pct": ("基因至少在多少比例细胞中表达才参与筛选。常用 0.1-0.25。", "Minimum fraction of cells expressing a gene. Common 0.1-0.25."),
    "logfc_threshold": ("log fold change 阈值；越高越严格。常用 0.25-1。", "Log fold-change threshold; higher is stricter. Common 0.25-1."),
    "padj_cutoff": ("多重校正后的显著性阈值，常用 0.05。", "Adjusted p-value cutoff, commonly 0.05."),
    "padj_threshold": ("Wilcoxon 经 BH 校正后的 P 值阈值，常用 0.05，可设 (0,1]；仅针对本次测试基因集，不代表供者层面条件差异。", "BH-adjusted Wilcoxon p-value cutoff, commonly 0.05, in (0,1]. Applies to the tested gene set, not donor-level condition inference."),
    "test_method": ("pseudobulk 比较供者汇总的基因表达；Wilcoxon 仅作细胞级探索；细胞比例比较以供者为重复，比较所有已标注细胞类型的相对比例。至少每组 2 个独立供者或 2 对。", "Pseudobulk compares donor-aggregated gene expression; Wilcoxon is exploratory at cell level. Cell proportions compares relative frequencies of all annotated types using donors as replicates. At least 2 independent donors per group or 2 pairs."),
    "permutation_resamples": ("供者标签置换次数，默认 9999，允许 99-100000。不同分配总数不超过该值时精确枚举。增加次数不能弥补供者少；3 对仅 8 种分配。", "Donor-label permutations: default 9999, allowed 99-100000. Enumerate exactly when all possible assignments fit. More permutations cannot replace donors: 3 pairs have only 8 assignments."),
    "score_method": ("Scanpy：基因集平均表达减匹配对照；AUCell：调用 decoupler 按单细胞基因排序评分。两者都不是显著性或细胞类型概率。", "Scanpy: mean set expression minus matched controls. AUCell: decoupler enrichment of each cell's ranked genes. Neither yields significance or cell-type probabilities."),
    "gene_sets_gmt": ("可选 GMT 文件，每行：基因集名称、描述、各个基因，以制表符分隔。留空使用内置 14 集；文件最多 8 MB、200 集。自动匹配基因 ID/符号，排除歧义，每集至少匹配 3 个唯一基因。", "Optional GMT: tab-separated name, description, then genes per line. Blank uses 14 built-in sets. Maximum 8 MB / 200 sets. Matches IDs/symbols, excludes ambiguous aliases, and requires 3 unique features per set."),
    "aucell_top_fraction": ("AUCell 计入排序最靠前的基因比例。默认 0.05（5%），通常 0.01-0.10，允许 0.001-0.5。按当前全部基因计算，不应只提供 marker 小面板。", "Fraction of highest-ranked genes for AUCell. Default 0.05 (5%); commonly 0.01-0.10, allowed 0.001-0.5. Uses the current full feature universe, not just a small marker panel."),
    "n_bins": ("Scanpy 对照基因的表达量分箱数，默认 25，允许 5-100。基因很少时可减少分箱；不是聚类数。", "Expression bins for Scanpy control matching: default 25, allowed 5-100. Reduce for small feature panels; this is not the number of clusters."),
    "comparison_mode": ("决定比较方式：按组、按细胞类型、或两者组合。", "Defines the contrast: by group, by cell type, or a combined comparison."),
    "group_1": ("比较中的第一组，需匹配 obs 中的分组名。", "First group in the contrast; must match an obs group label."),
    "group_2": ("比较中的第二组，需匹配 obs 中的分组名。", "Second group in the contrast; must match an obs group label."),
    "celltype_1": ("比较中的第一类细胞/亚群。", "First cell type/subtype in the contrast."),
    "celltype_2": ("比较中的第二类细胞/亚群。", "Second cell type/subtype in the contrast."),
    "gmt_path": ("点击文件图标选择适合物种和版本的 GMT。留空仅用六组示例签名；原文件和实际匹配集合会保存到结果。", "Choose a species/version-appropriate GMT. Blank uses six illustrative signatures; the original and matched definitions are saved with results."),
    "ranking_metric": ("Z 使用已有的带方向检验统计量；log2FC 使用明确的对数倍数变化。旧选项 FC 仅作为 log2FC 别名，不会把原始倍数比或 P 值伪装成有方向排序。", "Z uses the signed test statistic; log2FC uses explicit log fold change. Legacy FC is a log2FC alias; raw ratios or p-values are never substituted."),
    "permutation_num": ("GSEA 置换次数；越高越稳定但越慢。常用 100-1000。", "Number of GSEA permutations; higher is more stable but slower. Common 100-1000."),
    "min_size": ("基因集最小基因数；太小不稳定。常用 5-15。", "Minimum gene-set size; too small is unstable. Common 5-15."),
    "max_size": ("基因集最大基因数；太大会不具体。常用 300-1000。", "Maximum gene-set size; too large is nonspecific. Common 300-1000."),
    "fdr_threshold": ("GSEA FDR 阈值。探索可用 0.25，严格报告常用 0.05。", "GSEA FDR cutoff. Exploratory 0.25; stricter reporting 0.05."),
    "topn_terms": ("图中展示的通路数量。常用 10-30。", "Number of pathways shown in plots. Common 10-30."),
    "genes": ("要可视化的基因列表，逗号或换行分隔。", "Genes to visualize, comma- or newline-separated."),
    "modules": ("填写 all 计算全部基因集，或输入用逗号分隔的现有基因集名称；自定义 GMT 时名称须与文件一致。", "Use all for every gene set or comma-separated existing set names. With a custom GMT, names must match that file."),
    "output_type": ("选择输出图类型，如 UMAP、dotplot、violin 或 heatmap。", "Output plot type such as UMAP, dotplot, violin, or heatmap."),
    "max_genes_per_figure": ("每张图最多展示的基因数；建议 20-40。", "Maximum genes per figure; 20-40 is usually readable."),
    "cell_type_subset": ("选择一个已有细胞群；全部细胞仅适用于输入本来就是合理谱系的情况。脚本可用列表选择多个精确标签。", "Select an existing population. All cells is appropriate only for a coherent input lineage. Scripts may supply a list of exact labels."),
    "root_celltype": ("必须明确选择有依据的起点群，不自动猜选。群内取表示中心的代表细胞，实际 ID 保存于结果。", "Explicitly choose a justified root group. Its nearest-centroid representative is recorded; the root is never guessed."),
    "root_cell_id": ("可选精确起点 ID，必须在所选范围和起点群内；优先于群内代表细胞。", "Optional exact root ID, inside the selected population/root group; overrides the representative cell."),
    "root_group_col": ("可选：在大类群内以亚群列选择起点；留空使用细胞类型列。选择后基本面板的起点群会更新。", "Optional subcluster column for choosing a root inside the selected broad population. Blank uses the label column; changing it updates the basic root selector."),
    "paga_groups": ("PAGA 至少需要两个群，通常使用所选谱系内的亚群编号；连接不是方向或 P 值。", "At least two groups, usually subcluster IDs within the lineage. Connections are neither directions nor p-values."),
    "representation": ("auto 优先 Harmony、批次 PCA、PCA；没有时重新拟合子集 PCA。不会用 UMAP/tSNE 二维图推算轨迹。", "auto prefers Harmony, batch PCA, then PCA; otherwise fits subset PCA. UMAP/tSNE display coordinates cannot define the trajectory graph."),
    "n_genes_trend": ("按所选可达细胞的未缩放表达方差排序，常用 6-24，0 为关闭。按每页 12 基因输出，不是显著性检验。", "Rank by unscaled expression variance within reachable cells. Common 6-24; 0 disables. Twelve per page, without significance testing."),
    "use_cellchat_r": ("是否尝试调用 R 版 CellChat；未安装时会使用 Python 备用分析。", "Whether to try R CellChat; Python fallback is used if unavailable."),
    "n_permutations": ("通讯显著性置换次数；越高越慢。常用 100-1000。", "Permutations for communication significance; higher is slower. Common 100-1000."),
    "run_liana": ("单独运行 LIANA 多方法共识。失败会明确标记，不把 Python 示例称为 LIANA；排名不是 P 值。", "Run LIANA consensus separately. Failure stays explicit; the Python example is not LIANA. Ranks are not p-values."),
    "min_cells_per_group": ("每个细胞群至少细胞数，太少的群通讯估计不稳定。常用 10-50。", "Minimum cells per group; too few makes communication estimates unstable. Common 10-50."),
    "max_cells_per_group": ("每组用于置换检验的最多细胞数；大数据建议 300-1000，固定随机种子保证可重复。", "Maximum cells per group used for permutation testing; 300-1000 is practical for large data and sampling is reproducible."),
    "top_n_pairs": ("保留最强配体受体对数量。常用 20-100。", "Number of top ligand-receptor pairs to keep. Common 20-100."),
    "focus_celltype": ("只重点输出某个细胞类型相关通讯；留空表示全部。", "Focus communication output on one cell type; blank means all."),
    "ko_genes": ("要虚拟敲除的候选基因，逗号或换行分隔。", "Candidate genes for virtual knockout, comma- or newline-separated."),
    "n_top_genes": ("用于网络建模的高变/高信息基因数。常用 500-3000。", "Top informative genes used for network modeling. Common 500-3000."),
    "volcano_padj_thr": ("虚拟 KO 火山图显著性阈值，常用 0.05。", "Adjusted p-value threshold for KO volcano plots, commonly 0.05."),
    "volcano_fc_thr": ("虚拟 KO 火山图 fold-change 阈值，常用 0.25-1。", "Fold-change threshold for KO volcano plots, commonly 0.25-1."),
    "include_source": ("是否附带项目内的 Python/R 脚本；不包括表达矩阵或配置文件。分享前检查脚本。", "Include project Python/R scripts, not expression matrices or configuration files. Review scripts before sharing."),
    "include_citations": ("导出时是否包含引用和方法说明。", "Whether to include citations and method notes in export."),
    "include_params": ("包含每步参数和中英文方法学草稿（至细胞注释），便于复核。", "Include step parameters and English and Chinese Methods drafts through annotation."),
    "project_dir": ("要导出的项目目录；通常自动使用当前项目。", "Project folder to export; usually the current project."),
}


SPECIFIC_PARAM_HELP = {
    ("s10_annotation", "state_mapping"): (
        "默认关闭。额外下载人血液预训练模型，在本机复核 DC2。依次去掉八组基因中的一组，至少七次方向一致且组织和标记支持时才可能补注。稳定性不是正确率，患病组织请按供体复核。",
        "Off by default. Downloads a human blood model for local DC2 review. Additions require tissue and marker support plus agreement in at least seven of eight gene omissions. Stability is not accuracy. Review diseased tissue by donor."),
    ("s10_annotation", "immune_tissue"): (
        "仅用于人免疫细胞。优先选匹配组织，混合样本选通用。组织与跨组织模式还会用独立图谱复核未定型细胞，跨组织新增复核需要至少两个组织模型、多个标记及分选参考或图谱支持。另列的结直肠参考只复核，不改标签。尾部占比越低，越不符合对应组。",
        "Human immune cells only. Prefer a matched tissue, or General for mixed samples. Tissue and cross-tissue modes also map unresolved cells to an independent atlas. The additional cross-tissue check requires two tissue votes, markers and sorted or atlas support. The separate colon check keeps labels; low tail ranks indicate poor fit."),
    ("s18_knk", "population"): ("精确选择至少 20 个细胞的一个复核群；不会把找不到的标签替换为全部细胞。合并供者的网络仍可能受样本/批次混杂影响。", "Exact reviewed population with at least 20 cells; a missing label never falls back to all cells. Pooled donors may confound the network."),
    ("s18_knk", "annotation_col"): ("使用已有标签列，不会改动原注释。只有输入本来就是同一合理细胞群时，才选择“输入已是单一群”。", "Existing label column, preserved unchanged. Choose preselected-input mode only when input already represents one coherent population."),
    ("s18_knk", "n_top_genes"): ("默认 500，允许 20-1500。在实际抽样群内按文库归一化 log1p 方差排序，强制保留目标；后端仍接收原始 counts。基因面板影响网络，内存随基因数平方增长。", "Default 500, allowed 20-1500. Rank library-normalized log1p variance within the actual sample and force targets into the panel; send raw counts to the backend. Panel-sensitive; quadratic memory growth."),
    ("s18_knk", "max_cells"): ("默认 500，允许 20-5000；固定种子抽样后排除零文库，不复制完整群矩阵。每次建网最多重采样 500 个所选细胞，实际 ID 与配置另存。", "Default 500, allowed 20-5000. Seeded sampling before matrix extraction; exclude zero libraries. Each reference-network bootstrap uses at most 500 sampled cells. Save actual IDs/settings."),
    ("s18_knk", "random_seed"): ("控制抽样、参考网络与张量分解，默认 42。后端流形求解器不支持种子，不能保证每次重拟合数值完全一致；实际坐标会保存。", "Controls sampling, network and tensor, default 42. Upstream manifold solver has no seed interface, so exact refits are not guaranteed. Actual coordinates are saved."),
    ("s18_knk", "volcano_padj_thr"): ("后端每次独立 KO 的校正 P 阈值，默认 0.05；不是跨目标联合 FDR。目标自身排除，不用原始 P 冒充 FDR。没有显著条目也是有效完成结果。", "Backend adjusted-P cutoff per independent KO, default 0.05; not joint FDR across targets. Exclude target itself; never substitute raw P. Zero selected genes is still a completed analysis."),
    ("s18_knk", "volcano_fc_thr"): ("非负网络距离比值下限，默认 0（不另筛）。不是表达 fold change，不区分上调/下调；图、结果表和重叠分析用同一阈值。", "Nonnegative network-distance-ratio minimum, default 0 (no extra filter). Not expression fold change or up/down direction. Shared by plot, selected tables and overlap."),
    ("s17_cellchat", "use_cellchat_r"): ("单独调用本机 R CellChat 处理人类受体复合物，使用其自己的 bootstrap/通路流程。缺失或失败会明确标注；不会用示例结果冒充 CellChat。", "Run installed R CellChat separately with human complexes and its own bootstrap/pathway workflow. Missing or failed R is explicit, never replaced by illustrative results."),
    ("s17_cellchat", "fdr_threshold"): ("只用于 Python 示例的 BH 校正结果，默认 0.05；对全部匹配 LR 与非自环群对统一校正。不是 LIANA 排名或 CellChat 的阈值。", "BH cutoff for the illustrative Python family only, default 0.05, across all mapped LR/non-self group edges. Not a LIANA rank or CellChat cutoff."),
    ("s17_cellchat", "block_col"): ("可选样本/供者列，Python 标签仅在块内置换，按群/块抽样。若完全混杂、无标签可交换则拒绝运行。仍不是供者层面检验，不影响 LIANA/CellChat 的合并推断。", "Optional sample/donor column for within-block Python label permutations and group/block sampling. Complete confounding blocks execution. This is not donor-level inference and does not stratify LIANA/CellChat."),
    ("s17_cellchat", "expression_proportion"): ("每群表达阳性细胞比例下限，常用 0.05-0.2，默认 0.1。Python 将其作为报告条件，零分数仍纳入 BH 家族；LIANA 将其用于基因/复合物覆盖筛选。", "Positive-expression fraction per group, commonly 0.05-0.2, default 0.1. A reporting condition for Python (zero scores remain in BH); LIANA uses it to filter gene/complex coverage."),
    ("s17_cellchat", "n_permutations"): ("默认 200，可用 50-2000。Python 最小 P 为 1/(次数+1)；同时传给 LIANA 与 R 的 bootstrap。更多置换提高分辨率但不增加生物学重复。", "Default 200, allowed 50-2000. Python minimum p=1/(n+1); also passed to LIANA and R bootstraps. More permutations improve resolution, not biological replication."),
    ("s17_cellchat", "focus_celltype"): ("精确匹配一个保留群，另外保存涉及该群的结果；不缩小检验家族，不重新计算 P 值。", "Save an additional exact-group focus table without shrinking the hypothesis family or recalculating p-values."),
    ("s17_cellchat", "top_n_pairs"): ("仅控制展示数量，全部检验结果仍保存。按每页 12 个条目输出，常用 12-36。", "Display count only; all tested rows remain saved. Twelve terms per page, commonly 12-36."),
    ("s07_assess", "max_cells"): ("scIB 轮廓系数评估的细胞数上限，默认 2000，允许 100-5000。按细胞类型/批次近似按比例抽样，至少保留各层一个细胞。增大更慢，不代表完整数据结果；BBKNN 图连通性另用完整已标注细胞图（最多 10 万输入细胞）。", "Silhouette cell limit: default 2000, allowed 100-5000. Proportional cell-type/batch sampling retains at least one per stratum. Larger is slower; sampled scores are not full-data scores. BBKNN connectivity uses the full labeled-cell graph separately (up to 100000 input cells)."),
}


def page_help(page_key: str) -> HelpContent:
    item = PAGE_HELP.get(page_key) or PAGE_HELP["home"]
    return item.get(_lang()) or item["en"]


def module_help(module_id: str) -> HelpContent:
    item = MODULE_HELP.get(module_id) or {
        "zh": HelpContent(
            "这是 scAtelier 流程中的一个分析步骤。",
            "模块会读取当前项目中的 AnnData 和参数，在同一项目目录下写入结果。",
            "按左侧推荐顺序运行，前一步产生的数据会成为后一步输入。",
            "结果摘要、图表、表格和检查点。",
            "如果不确定参数，先保留默认值；看图后再微调。",
        ),
        "en": HelpContent(
            "This is one step in the scAtelier workflow.",
            "The module reads the current AnnData and parameters, then writes outputs into the project folder.",
            "Run steps in the recommended left-sidebar order; each step feeds the next.",
            "Result summary, figures, tables, and checkpoint.",
            "If unsure, start with defaults and tune after viewing plots.",
        ),
    }
    return item.get(_lang()) or item["en"]


def param_help(module_id: str, key: str) -> str:
    pair = SPECIFIC_PARAM_HELP.get((module_id, key)) or GENERIC_PARAM_HELP.get(key)
    if not pair:
        return ""
    return pair[0] if _lang() == "zh" else pair[1]


def render_help_html(title: str, content: HelpContent) -> str:
    zh = _lang() == "zh"
    labels = (
        ("功能", "原理", "何时使用", "输出", "提示")
        if zh
        else ("Function", "Principle", "When to use", "Outputs", "Tip")
    )
    rows = [
        (labels[0], content.overview),
        (labels[1], content.principle),
        (labels[2], content.when_to_use),
        (labels[3], content.outputs),
    ]
    if content.tips:
        rows.append((labels[4], content.tips))
    body = "".join(
        f"<p style='margin:4px 0;'><b>{escape(label)}:</b> {escape(text)}</p>"
        for label, text in rows
        if text
    )
    return f"<div style='line-height:1.45;'>{body}</div>"
