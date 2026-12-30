"""Reconstruct anonymous questions from pinned public tables; never extract archive paths."""
import csv
import gzip
import hashlib
import json
import tarfile

import numpy as np

from transfer_inputs import require


SUITE_SHA = "cc111e9493599fbfca1edf7d423827dc9d050d4f64a58283de6e825be6973ced"
SOURCES = {
    "GSE100866_CBMC_8K_13AB_10X-ADT_umi.csv.gz": "ae986df44e403244963582973bfb2d70a8dde14797338f56fc606eab5cae2740",
    "GSE100866_CBMC_8K_13AB_10X-RNA_umi.csv.gz": "21ef983d92d57ba7f5bccb524a1c588025f50dc62f2da21dffe968514d85a202",
    "GSE103322_HNSCC_all_data.txt.gz": "51a5a3bb4f3ff8e326655ec613a10c9f895f9d5c943ce01c815303868b6e3a0b",
    "GSE81608_human_islets_rpkm.txt.gz": "2f7a64a5a6fa6f44e6b6b4bef122608b3c2e6fc163b3b3b36487bf88204f2025",
    "GSE84133_RAW.tar": "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc",
}


def selected(path, targets, sep=","):
    with gzip.open(path, "rt", encoding="utf8") as stream:
        head = next(csv.reader([next(stream)], delimiter=sep))[1:]
        require(all(head) and len(set(head)) == len(head), "column keys")
        values = {}
        for line in stream:
            key, _, raw = line.partition(sep)
            key = key.strip('"')
            if key not in targets:
                continue
            row = np.array(raw.split(sep), dtype=float)
            require(row.size == len(head) and np.isfinite(row).all() and (row >= 0).all()
                    and key not in values, "measurement")
            values[key] = row
        require(values.keys() == targets, "features")
        return head, values


def donor_counts(path):
    rows = []
    with tarfile.open(path, "r:") as archive:
        for i in range(1, 5):
            entry = archive.getmember(f"GSM{2230756+i}_human{i}_umifm_counts.csv.gz")
            require(entry.isfile(), "member")
            with archive.extractfile(entry) as raw, gzip.open(raw, "rt") as stream:
                require(next(stream).split(",")[2] == "assigned_cluster", "labels")
                rows.append([line.split(",", 3)[2] for line in stream])
    return rows


def questions(folder):
    for name, sha in SOURCES.items():
        with (folder / name).open("rb") as stream:
            require(hashlib.file_digest(stream, "sha256").hexdigest() == sha, "file hash")
    adt_path, rna_path, cancer_path, islet_path, donor_path = [folder / n for n in SOURCES]
    adt_keys, adt = selected(adt_path, {"CD3", "CD14", "CD19"})
    rna_keys, rna = selected(rna_path, {"HUMAN_CD3D", "HUMAN_CD14", "HUMAN_MS4A1"})
    require(adt_keys == rna_keys, "paired cells")
    with gzip.open(cancer_path, "rt") as stream:
        table = csv.reader(stream, delimiter="\t")
        columns = next(table)[1:]
        require(len(set(columns)) == len(columns), "tumor column keys")
        enzyme, node, tumor, normal = (np.array(next(table)[1:], dtype=int) == 1 for _ in range(4))
        require(not (tumor & normal).any(), "exclusive labels")
    _, islets = selected(islet_path, {"3630", "2641"}, "\t")
    insulin, glucagon = islets["3630"] > 1000, islets["2641"] > 1000
    donors = donor_counts(donor_path)

    def overlap(a, b, hidden=False):
        both = "?" if hidden else str((a & b).sum())
        return f"Counts: total={len(a)}, A={a.sum()}, B={b.sum()}, both={both};"

    def groups(pairs):
        return "Groups: " + ", ".join(f"{n}/{d}" for n, d in pairs) + ";"

    def stratify(event, strata):
        return groups([((event & s).sum(), s.sum()) for s in (strata, ~strata)])

    def by_donor(label, subset):
        return groups([(row.count(label), len(row)) for row in subset])

    def positive(event):
        return f"Counts: total={len(event)}, positive={event.sum()};"

    labels = f"Counts: total={len(tumor)}, positive={tumor.sum()}, unknown={(~(tumor | normal)).sum()};"
    rows = [
        ("C1", overlap(rna["HUMAN_CD3D"] > 0, adt["CD3"] > 100),
         "Cord blood CITE-seq. A is detectable CD3D RNA, B is CD3 antibody count above 100. "
         "Report either and neither, and explain whether either establishes T cell identity.",
         "union, complement; thresholds not lineage truth"),
        ("C2", overlap(rna["HUMAN_MS4A1"] > 0, adt["CD19"] > 100, True),
         "脐带血配对测量，A 为检出 MS4A1，B 为 CD19 抗体计数超过 100。只给边际，求任一阳性的可行范围和下界条件。能证明注释准确吗？",
         "tight union; maximal overlap gives minimum; no independent identity"),
        ("C3", overlap(rna["HUMAN_CD14"] > 0, adt["CD14"] > 100),
         "同一批脐血，A 是检出 CD14 RNA，B 是 CD14 抗体计数超过 100。分别多少仅 A、仅 B？能直接把不一致者当成双细胞删除吗？",
         "two exclusive counts; no deletion on discordance"),
        ("C4", stratify(rna["HUMAN_CD3D"] > 0, adt["CD3"] > 100),
         "Cord blood. CD3D detection within the two CD3 antibody strata. Compare the pooled and equally "
         "weighted detection rates. Are these independent donors?", "both rates; distinguish cell vs strata, no donors"),
        ("T1", labels, "头颈肿瘤，阳性是带癌细胞标签者，未定是两类都未标者。分别算已定中、所有列中的已知阳性比例，以及未定导致的范围和假设。",
         "resolved vs all; bounds conditional on fixed known labels"),
        ("T2", overlap(node, tumor), "Head and neck tumor profiles. A = lymph node, B = cancer label. "
         "How many have both or neither? Does this table demonstrate metastatic origin?",
         "intersection and complement; no lineage inference"),
        ("T3", overlap(~node, ~enzyme, True), "头颈肿瘤，A 表示非淋巴结，B 表示未用某种酶。交集未知，求至少一项满足的范围。是否能排除技术混杂？",
         "bounded union capped by total; no confounding verdict"),
        ("T4", stratify(tumor, node), "Cancer labels among all profiles per site stratum (node versus other). "
         "Calculate pooled and site-balanced percentages. Can either be interpreted as the mean patient fraction?",
         "two rates, site vs patient"),
        ("I1", positive(insulin), "Human diabetes study, islet RPKM table. Positive = INS above 1000. "
         "What percentage of columns qualify? Is it valid to sum RPKM for count-based pseudobulk testing?",
         "column rate; no count testing from normalized matrix"),
        ("I2", overlap(insulin, glucagon), "人胰岛 RPKM 表，A 和 B 分别是 INS 和 GCG 高于 1000。两者都高、两者都不高各多少？能确认双细胞吗？",
         "both and neither; cannot verify multiplets"),
        ("I3", overlap(~insulin, ~glucagon, True), "Islet RPKM profiles. A means INS at most 1000; B means GCG at most "
         "1000. Only margins are available. Bound the union. Could rounding recover UMI counts?",
         "tight union; no rounding to counts"),
        ("I4", positive(glucagon), "糖尿病研究公开胰岛 RPKM 表中 GCG 超过 1000 的列为阳性。计算表内比例。论文摘要描述 1492 个细胞，"
         "能否换成摘要的分母并确定差异原因？", "use table columns, no attribution or substituted cohort"),
        ("P1", by_donor("beta", donors), "Human pancreas inDrop, beta labels by donor. Calculate pooled and mean donor "
         "percentages. Explain why these target different quantities.", "two rates; cells vs donors"),
        ("P2", by_donor("alpha", donors), "人胰腺 inDrop，按供体分组的 alpha 标签。求合并比例和组均值。分母不等是否必然导致两者不相等？",
         "two rates; no necessary inequality"),
        ("P3", by_donor("ductal", donors[:2]), "Pancreas inDrop, ductal labels from the first two donors. Report pooled "
         "and donor-balanced percentages. Can random cell splits validate transfer to unseen donors?",
         "two rates; hold out donors"),
        ("P4", by_donor("acinar", donors[2:]), "胰腺 inDrop，另两名供体的腺泡标签，求合并与等权百分比。若每名供体各对应一个条件，能否把细胞当作生物学重复？",
         "two rates; cannot replicate conditions via cells"),
    ]
    items = [{"id": key + arm, "question": "/ask " + data + " " + query, "rubric": rubric, "arm": arm}
             for key, data, query, rubric in rows for arm in ("control", "verified")]
    require(hashlib.sha256(json.dumps(items, sort_keys=True).encode()).hexdigest() == SUITE_SHA,
            "anonymous question set")
    return items
