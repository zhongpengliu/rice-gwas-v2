"""只读核对 02A–02D、03A–03E 既有交付。运行 python -B tests/verify_handover.py project.yaml。"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE/"03_genotype_qc/scripts")]
from common.files import content, manifest, records, registered_file, unique
from common.inputs import sample_id
from common.plan import Plan, RAW
from common.population import fam_ids
from common.settings import load_yaml
from policy import project_sections

LIMIT = 16 * 1024**2
PRODUCTS = {
    "02A": "sequences.tsv",
    "02B": "samples.tsv chromosomes.tsv",
    "02C": "phenotypes.tsv traits.tsv issues.tsv",
    "02D": "sample_map.tsv issues.tsv",
    "03A": "calls.tsv",
    "03B": "samples.tsv review.tsv pairs.tsv.gz",
    "03C": "decisions.tsv keep.txt",
    "03D": "sites.tsv.gz keep_sites.tsv.gz chromosomes.tsv sensitivity.tsv",
    "03E": "panel.vcf.gz panel.vcf.gz.csi panel.bed panel.bim panel.fam format_check.tsv",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def small(path):
    require(path.stat().st_size <= LIMIT, f"本次只读核验不解析超过 16 MiB 的表 {path}")
    return path


def check_files(plan):
    """历史 2.2.0 起 Content_ID 均为完整文件 SHA-256。大文件只比登记指纹与大小。"""
    seen, count, unregistered = {}, 0, []
    for step, names in PRODUCTS.items():
        folder = plan.folder(step)
        plan.outputs(step, names)
        report = small(registered_file(folder, "report.md"))
        small(registered_file(folder, "inputs.tsv"))
        items = manifest(folder, plan.owner[step])
        paths = {}
        for key, row in items.items():
            p = paths[key] = registered_file(plan.root, row["Path"])
            size, digest = p.stat().st_size, row["Content_ID"]
            require(size == int(row["Bytes"]), f"{step} 文件大小不符 {p}")
            require(re.fullmatch("[0-9a-f]{64}", digest), f"{step} 无效 Content_ID {p}")
            if p in seen:
                require(seen[p] == (size, digest), f"{step} 同一路径登记内容冲突 {p}")
            elif size <= LIMIT:
                require(content(p) == digest, f"{step} SHA-256 不符 {p}")
            seen[p] = (size, digest)
            # 防止 Plan.accepted() 在本次只读检查中额外重读大型报告或人工证据。
            if key in ("report", "evidence"):
                small(p)
            if p.name == "inputs.tsv":
                parent = p.parent.name.split("_", 1)[0]
                require(parent in PRODUCTS and p == plan.folder(parent)/"inputs.tsv",
                        f"{step} 引用的交接批次与配置不符 {p}")
        if report not in paths.values():
            unregistered.append(step)
        if step in RAW:
            _, sources = RAW[step](plan.root, plan.owner[step])
            for key, path in sources.items():
                require(paths.get(key) == path, f"{step} 当前声明与登记来源不符 {key}")
        if step == "03A":
            small(folder/"calls.tsv")
        plan.accepted(step)
        count += len(items)
        release = next(iter(items.values()))["Release"]
        print(f"{folder.name}  来源 v{release}  登记 {len(items)} 项  Plan.accepted 通过")
    large = [p for p, (size, _) in seen.items() if size > LIMIT]
    print(f"共 {len(plan.checked)} 步，{count} 条登记，去重 {len(seen)} 条路径。全部核对存在性、大小及重复登记。")
    print(f"实际核对 SHA-256 {len(seen)-len(large)} 个，超过 16 MiB 未重读 {len(large)} 个"
          f"（合计 {sum(seen[p][0] for p in large)/1024**3:.3f} GiB）。")
    if unregistered:
        print("旧批报告仅检查存在及适用的参数块，原清单未登记报告指纹", *unregistered)


def check_samples(plan):
    def table(step, name):
        return unique(records(small(plan.folder(step)/name)), "Sample_ID")

    meta = table("02B", "samples.tsv")
    ids = [sample_id(k) for k, row in meta.items() if row["VCF_Order"]]
    require(ids and all(meta[k]["VCF_Order"] == str(i) for i, k in enumerate(ids, 1)),
            "02B 的 VCF 顺序不连续")
    traits = unique(records(small(plan.folder("02C")/"traits.tsv")), "Source_Column")
    phen = table("02C", "phenotypes.tsv")
    require(phen and traits and list(next(iter(phen.values()))) == ["Sample_ID", "Source_Row", *traits],
            "02C 性状字典与矩阵列名或顺序不一致")
    sample_map = table("02D", "sample_map.tsv")
    require(list(sample_map) == list(dict.fromkeys([*ids, *phen, *meta])), "02D 样本并集或顺序不一致")
    for k, row in sample_map.items():
        order = meta.get(k, {}).get("VCF_Order", "")
        source = phen.get(k, {}).get("Source_Row", "")
        if order:
            status = "MATCH" if source else "GENOTYPE_ONLY"
        else:
            status = "PHENOTYPE_ONLY" if source else "METADATA_ONLY"
        require((row["VCF_Order"], row["Phenotype_Row"], row["Match_Status"]) == (order, source, status),
                f"02D 样本对应关系错误 {k}")
    print(f"02B 样本 {len(ids)}，02C 有编号表型 {len(phen)} 行、{len(traits)} 个性状，"
          f"02D {dict(Counter(r['Match_Status'] for r in sample_map.values()))}")
    qc = table("03B", "samples.tsv")
    decisions = table("03C", "decisions.tsv")
    require(list(qc) == ids == list(decisions), "03B、03C 与 02B ID 或顺序不同")
    for k in ids:
        row = decisions[k]
        require(row["VCF_Order"] == qc[k]["VCF_Order"] == meta[k]["VCF_Order"]
                and row["Decision"] in ("KEEP", "HOLD", "EXCLUDE")
                and row["QC_Recommendation"] == qc[k]["Recommendation"] and row["Decision_Reason"],
                f"03B、03C 样本顺序或决策依据不一致 {k}")
    kept = [k for k in ids if decisions[k]["Decision"] == "KEEP"]
    require(kept and kept == small(plan.folder("03C")/"keep.txt").read_text().splitlines()
            == fam_ids(small(plan.folder("03E")/"panel.fam")), "03C 名单与决策或 03E FAM 不一致")
    print(f"03B {dict(Counter(r['Recommendation'] for r in qc.values()))}，"
          f"03C {dict(Counter(r['Decision'] for r in decisions.values()))}，"
          f"保留者有表型记录 {len(phen.keys() & set(kept))}/{len(kept)}（不代表每个性状均有值）")
    return len(ids), kept


def check_sites(plan, n, kept):
    def rows(step, name):
        return records(small(plan.folder(step)/name))

    reference = unique(rows("02A", "sequences.tsv"), "Reference_Chrom")
    panel = unique(rows("02B", "chromosomes.tsv"), "VCF_Chrom")
    calls = unique(rows("03A", "calls.tsv"), "VCF_Chrom")
    sites = unique(rows("03D", "chromosomes.tsv"), "VCF_Chrom")
    require(list(panel) == list(calls), "02B 与 03A 序列顺序或覆盖不一致")
    targets = [r["Chrom_ID"] for r in reference.values() if r["Chrom_ID"]]
    require(targets and sorted(targets) == sorted(r["Chrom_ID"] for r in panel.values() if r["Chrom_ID"]),
            "02A、02B 目标序列不一致")
    categories = "Original_Missing Half_Missing Missing_Quality Low_DP_Only Low_GQ_Only Both_Low Called".split()
    for name, r in calls.items():
        source = panel[name]
        ref = reference[source["Reference_Chrom"]]
        require(ref["Length"] == source["Length"] and ref["Chrom_ID"] == source["Chrom_ID"]
                and all(source[k] == r[k] for k in ("Records", "Chrom_ID", "Reference_Chrom"))
                and sum(int(r[k]) for k in categories) == n*int(r["SNPs"]), f"03A 来源或格数不符 {name}")
    active = [k for k, r in calls.items() if int(r["SNPs"])]
    require(sites and list(sites) == sorted(active, key=lambda k: int(calls[k]["Chrom_ID"])),
            "03D 输入染色体与 03A 不符")
    for name, r in sites.items():
        require(r["Chrom_ID"] == calls[name]["Chrom_ID"] and r["SNPs"] == calls[name]["SNPs"]
                and int(r["Kept"])+int(r["Dropped"]) == int(r["SNPs"])
                and 0 <= int(r["Kept"]) <= int(r["SNPs"]), f"03D 位点计数不闭合 {name}")
    m = sum(int(r["Kept"]) for r in sites.values())
    print(f"02A 序列 {len(reference)} 条，目标 {len(targets)} 条，03A 有 SNP 的序列 {len(active)} 条，"
          f"03D 保留 {m:,}/{sum(int(r['SNPs']) for r in sites.values()):,} 个 SNP")
    checks = list(rows("03E", "format_check.tsv"))
    chrom = unique((r for r in checks if r["Type"] == "CHROM"), "Name")
    sample = unique((r for r in checks if r["Type"] == "SAMPLE"), "Name")
    require(m and list(chrom) == list(sites) and list(sample) == kept and len(checks) == len(chrom)+len(kept),
            "03E 核对表序列、样本或顺序错误")
    for r in checks:
        is_chr = r["Type"] == "CHROM"
        expected = int(sites[r["Name"]]["Kept"]) if is_chr else m
        cells = expected*(len(kept) if is_chr else 1)
        require(int(r["SNPs"]) == expected and int(r["Cells"]) == cells and int(r["Dose_Errors"]) == 0
                and r["Format_Status"] == ("PASS" if cells else "NO_SITES")
                and 0 <= int(r["Het_N"]) <= cells-int(r["Missing_N"]) <= cells,
                f"03E 原格式核对未通过或分母错误 {r['Name']}")
    for key in ("Missing_N", "Het_N"):
        require(sum(int(r[key]) for r in chrom.values()) == sum(int(r[key]) for r in sample.values()),
                f"03E 样本和染色体汇总不一致 {key}")
    require((plan.folder("03E")/"panel.bed").stat().st_size == 3 + m*((len(kept)+3)//4),
            "03E BED 文件大小与样本、位点数不符")
    review = sum(bool(r["Review"]) for r in sample.values()) if "Review" in checks[0] else "未记录"
    print(f"03E 既有格式核对记录 {len(kept)*m:,} 格，剂量差异 0，复核标记 {review}。未重新比对 VCF 和 BED。")


def verify(path):
    cfg = load_yaml(path)
    plan = Plan({k: cfg[k] for k in ("data_root", "reference", "panel", "study", "run", "runs", "evidence")
                 if k in cfg})
    plan.qc.update(project_sections(cfg["genotype_qc"]))
    check_files(plan)
    check_sites(plan, *check_samples(plan))
    print("通过 02–03 只读交接核验，未启动分析。")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("project", nargs="?", type=Path)
    parser.add_argument("--config", type=Path)
    args = parser.parse_args()
    if bool(args.project) == bool(args.config):
        parser.error("请指定一份项目配置")
    try:
        verify(args.project or args.config)
    except (OSError, KeyError, ValueError) as exc:
        raise SystemExit(f"只读交接核验未通过，{exc}") from None
