"""02D　按明确版本和完整样本编号汇总各方并集。查看 sample_map.tsv、issues.tsv 和 inputs.tsv。"""
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.files import arguments, location, fresh, finish, records, unique, save, receive, source_run, valid
from common.inputs import panel as panel_files, reference, study, SAMPLES


def inputs(root, study_id, panel, phenotype):
    pid, version = source_run(panel)
    b = location(root, "panels", pid, "02B", version)
    c = location(root, "studies", study_id, "02C", phenotype)
    verified = {}
    genotype = receive(root, b, pid, verified=verified)
    measures = receive(root, c, study_id, verified=verified)
    # 参考版本只取自指定面板的交接记录，不搜索新目录。
    a = genotype["reference_table"].parent
    rid = a.parent.name
    if not a.name.startswith("02A_") or a != location(root, "references", rid, "02A", a.name[4:]):
        raise ValueError("面板没有对应的 02A 参考版本")
    ref = receive(root, a, rid, verified=verified)
    cfg, source = study(root, study_id)
    if ref != dict(reference(root, rid)[1], sequences=a / "sequences.tsv"):
        raise ValueError("参考交接表与声明不符")
    if genotype != dict(panel_files(root, pid)[1], reference_table=a / "inputs.tsv",
                        samples=b / "samples.tsv", chromosomes=b / "chromosomes.tsv"):
        raise ValueError("面板交接表与声明不符")
    if measures != dict(source, matrix=c / "phenotypes.tsv", dictionary=c / "traits.tsv", cell_notes=c / "issues.tsv"):
        raise ValueError("研究交接表与声明不符")
    files = {**ref, **genotype, **measures, "genotype_table": b / "inputs.tsv", "phenotype_table": c / "inputs.tsv"}
    return files, verified, cfg, f"{rid}@{a.name[4:]}"


def run(root, study_id, run, panel, phenotype, reserved=None):
    out = fresh(location(root, "studies", study_id, "02D", run), reserved)
    files, verified, cfg, ref = inputs(root, study_id, panel, phenotype)
    samples = unique(records(files["samples"]), "Sample_ID")
    order = {s: r["VCF_Order"] for s, r in samples.items() if r["VCF_Order"]}
    if not order or list(order.values()) != [str(i) for i in range(1, len(order) + 1)]:
        raise ValueError("样本表缺少连续的原始基因型顺序")
    if set(cfg["unassigned_ids"]) & order.keys():
        raise ValueError("表型无编号标记与真实基因型 ID 冲突，请核对定义")
    # 只保留行号，不在内存复制整张表型矩阵。
    rows = unique(({"Sample_ID": x["Sample_ID"], "Source_Row": x["Source_Row"]}
                   for x in records(files["matrix"])), "Sample_ID")
    matched, issues = [], []
    for s in dict.fromkeys([*order, *rows, *samples]):
        meta = samples.get(s, {})
        if s in order:
            state = "MATCH" if s in rows else "GENOTYPE_ONLY"
        else:
            state = "PHENOTYPE_ONLY" if s in rows else "METADATA_ONLY"
        matched.append([s, order.get(s, ""), rows.get(s, {}).get("Source_Row", ""),
                        *(meta.get(k, "") for k in SAMPLES[1:]), state])
        if state != "MATCH":
            issues.append([s, state])
        if meta.get("Metadata_Status") != "PRESENT":
            issues.append([s, "NO_METADATA"])

    table, log = out / "sample_map.tsv", out / "issues.tsv"
    save(table, "Sample_ID VCF_Order Phenotype_Row Name Subspecies Source Batch Match_Status", matched)
    save(log, "Sample_ID Reason", issues)
    counts = Counter(r[-1] for r in matched)
    nmeta = sum(r["Metadata_Status"] == "PRESENT" for r in samples.values())
    note = (f"参考 {ref}，面板 {panel}，表型 {study_id}@{phenotype}。\n\n"
            f"基因型 {len(order)}，有编号表型 {len(rows)}，元数据 {nmeta}，并集 {len(matched)}。"
            "原表的无编号记录另见 02C 的 issues.tsv。\n\n")
    note += "\n".join(f"- {k}　{counts[k]}" for k in ("MATCH", "GENOTYPE_ONLY", "PHENOTYPE_ONLY", "METADATA_ONLY"))
    note += f"\n- NO_METADATA　{len(matched) - nmeta}（独立标记）"
    if not counts["MATCH"]:
        note += "\n\nLIMITED 没有共同材料，禁止联合关联分析。"
    finish(root, out, study_id, note, dict(files, sample_map=table, match_notes=log), verified=verified)


if __name__ == "__main__":
    p = arguments(__doc__, "study_id")
    p.add_argument("--panel", required=True, help="面板编号@02B版本")
    p.add_argument("--phenotype", type=valid, required=True, help="本研究 02C 版本")
    run(**vars(p.parse_args()))
