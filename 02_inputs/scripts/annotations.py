"""02E 只读核对 02A 和已备注释，查看 annotations.tsv 基因坐标与 compatibility.tsv 资源状态。"""
from contextlib import closing
from pathlib import Path
import gzip
import re
import sqlite3
import sys
from urllib.parse import unquote

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.annotations import declaration
from common.files import arguments, content, finish, fresh, location, receive, records, save, unique, valid
from common.inputs import reference
from common.paths import distinct_files
from common.settings import text


def conflict(message):
    raise ValueError(f"CONFLICT_STOP {message}")


class Coordinates:
    """每种资源单独映射至 02A。GFF3 和数据库均使用从 1 开始的闭区间。"""
    def __init__(self, seqs, aliases):
        self.seqs = seqs
        self.aliases = aliases
        self.seen = {}
        for source, target in aliases.items():
            if target not in seqs or (source in seqs and source != target):
                conflict(f"序列别名与参考冲突 {source} → {target}")

    def check(self, chrom, start, end, source):
        name = self.aliases.get(chrom, chrom)
        if name not in self.seqs or self.seen.setdefault(name, chrom) != chrom:
            conflict(f"{source} 序列不能唯一对应参考 {chrom}")
        if not 1 <= start <= end <= int(self.seqs[name]["Length"]):
            conflict(f"{source} 坐标越界 {chrom} {start}–{end}")
        return name

    def finish(self):
        missing = set(self.aliases) - set(self.seen.values())
        if missing:
            conflict(f"声明的别名未出现 {sorted(missing)}")


def read_gff(path, seqs, aliases):
    """检查所有特征的坐标，仅登记 gene 行，保留已有相位及基因模型。"""
    coords = Coordinates(seqs, aliases)
    genes = {}
    opener = gzip.open if path.suffix in (".gz", ".bgz") else open
    with opener(path, "rt", encoding="utf-8-sig") as stream:
        for line_no, line in enumerate(stream, 1):
            line = line.rstrip("\r\n")
            source = f"{path.name} 第 {line_no} 行"
            if line == "##FASTA":
                break
            if line.startswith("##gff-version") and not re.fullmatch(r"##gff-version\s+3(?:\.\d+)*\s*", line):
                conflict(f"{source} 注释版本不符，需要 GFF3")
            if line.startswith("##sequence-region"):
                bounds = line.split()
                if len(bounds) != 4 or not all(x.isdecimal() for x in bounds[2:]):
                    conflict(f"{source} 需要序列名和起止坐标")
                coords.check(bounds[1], int(bounds[2]), int(bounds[3]), source)
            if not line or line.startswith("#"):
                continue
            row = line.split("\t")
            if len(row) != 9 or not all(x.isascii() and x.isdecimal() for x in row[3:5]):
                conflict(f"{source} 需要九列及整数坐标")
            start, end = int(row[3]), int(row[4])
            ref = coords.check(row[0], start, end, source)
            if row[2] != "gene":
                continue
            ids = [unquote(x[3:], errors="strict") for x in row[8].split(";") if x.startswith("ID=")]
            if len(ids) != 1 or not text(ids[0]) or ids[0] == "." or ids[0] in genes:
                conflict(f"{source} 缺失或重复的 gene ID {ids}")
            if row[6] not in ("+", "-", ".", "?"):
                conflict(f"{source} 无效的链方向 {row[6]}")
            genes[ids[0]] = (ref, start, end, row[6], row[0])
    coords.finish()
    if not any(seqs[g[0]]["Chrom_ID"] for g in genes.values()):
        conflict("GFF3 未提供目标染色体上的 gene 记录")
    return genes


def check_database(path, info, seqs, genes):
    """只读检查 RicePilaf 的基因索引，不执行查询评分。"""
    coords = Coordinates(seqs, info.get("aliases", {}))
    matched = set()
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
        query = "SELECT id, seqid, start, end FROM features WHERE featuretype='gene'"
        for gene, chrom, start, end in db.execute(query):
            if not text(gene) or gene in matched or type(start) is not int or type(end) is not int:
                conflict(f"RicePilaf 基因编号或坐标异常 {gene!r}")
            ref = coords.check(chrom, start, end, f"RicePilaf {gene}")
            if gene not in genes or genes[gene][:3] != (ref, start, end):
                conflict(f"RicePilaf 的基因 ID 或坐标与 GFF3 不符 {gene}")
            matched.add(gene)
    coords.finish()
    expected = {gene for gene, row in genes.items() if seqs[row[0]]["Chrom_ID"]}
    missing = expected - matched
    if missing:
        return "UNVERIFIED", f"缺少 {len(missing)}/{len(expected)} 个核基因，暂停评分"
    return "COMPATIBLE_4D", f"已核对 {len(expected)} 个核基因的 ID 和坐标"


def resource_rows(cfg, files, seqs, genes, verified, fasta):
    yield "gff3", "MATCH", cfg["assembly"], f"核对全部坐标，共 {len(genes)} 个基因"
    for key in ("known_genes", "snpeff", "ricepilaf"):
        if key not in cfg:
            yield key, "DISABLED_3D" if key == "ricepilaf" else "DISABLED", "NA", "未配置"
            continue
        info = cfg[key]
        if "assembly" in info and info["assembly"] != cfg["assembly"]:
            conflict(f"{key} 与参考组装不同")
        if key == "known_genes":
            column = info.get("id_column", "Gene_ID")
            try:
                names = unique(records(files[key]), column)
            except KeyError:
                conflict(f"已知基因表缺少指定列 {column}")
            if not names:
                conflict("已知基因表无有效行")
            count = len(genes.keys() & names.keys())
            state = "MATCH" if count == len(names) else "UNVERIFIED"
            note = f"已知基因 ID 精确匹配 {count}/{len(names)}"
        elif key == "snpeff":
            # 只能核对建库来源。二进制运行能力由 01 探针及后续实际注释另验。
            sources = {"gff3_sha256": verified[files["gff3"]], "fasta_sha256": verified[fasta]}
            for name, digest in sources.items():
                if name in info and info[name] != digest:
                    conflict(f"SnpEff 建库来源 {name} 不符")
            state = "SOURCE_MATCH" if sources.keys() <= info.keys() else "UNVERIFIED"
            note = "仅核对建库来源" if state == "SOURCE_MATCH" else "缺少建库来源标识"
        else:
            try:
                state, note = check_database(files[key], info, seqs, genes)
            except sqlite3.DatabaseError as exc:
                conflict(f"RicePilaf 索引无法读取 {files[key]} {exc}")
        if "version" not in info or "assembly" not in info:
            state, note = "UNVERIFIED", note + "，未提供组装或版本"
        yield key, state, info.get("version", "NA"), note


def run(root, reference_id, run, ref_run, manifest="annotations.yaml", reserved=None):
    folder = location(root, "references", reference_id, "02A", ref_run)
    out = fresh(location(root, "references", reference_id, "02E", run), reserved)
    verified = {}
    ref = receive(root, folder, reference_id, verified=verified)
    original, raw = reference(root, reference_id)
    if ref != dict(raw, sequences=folder / "sequences.tsv"):
        conflict("02A 来源和所选参考不一致")
    cfg, files = declaration(root, reference_id, manifest)
    if cfg["assembly"] != original["assembly"]:
        conflict("annotations.yaml 的 assembly 与 02A 不一致")
    files["reference_table"] = folder / "inputs.tsv"
    distinct_files({**ref, **files})
    identity = {p: p.stat() for p in files.values()}
    verified.update({p: content(p) for p in files.values()})
    seqs = unique(records(ref["sequences"]), "Reference_Chrom")
    genes = read_gff(files["gff3"], seqs, cfg["aliases"])
    if "gene_map" in files:
        pairs=set()
        for r in records(files["gene_map"]):
            pair=(r["Gene_ID"],r["Alternate_ID"])
            if pair[0] not in genes or not text(pair[1]) or pair[1] in (".","NA") or pair in pairs:
                conflict(f"基因编号映射为空、重复或不在当前参考 {pair}")
            pairs.add(pair)
        if not pairs:
            conflict("空的基因映射表")
    rows = list(resource_rows(cfg, files, seqs, genes, verified, ref["fasta"]))
    n_assets=sum(key.startswith("pilaf_") for key in files)
    rows.append(("ricepilaf_scoring","REGISTERED" if n_assets else "NOT_REGISTERED",
                 cfg.get("ricepilaf",{}).get("version","NA"),f"登记 {n_assets} 份配套文件，实际评分由 07D 核验"))
    for path, before in identity.items():
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns, stat.st_ino) != (before.st_size, before.st_mtime_ns, before.st_ino):
            raise ValueError(f"核对过程中资源发生变化 {path}")
    table, status = out / "annotations.tsv", out / "compatibility.tsv"
    save(table, "Gene_ID Reference_Chrom Chrom_ID Start End Strand GFF_Chrom",
         ((gene, ref_name, seqs[ref_name]["Chrom_ID"], start, end, strand, chrom)
          for gene, (ref_name, start, end, strand, chrom) in genes.items()))
    save(status, "Resource Status Version Detail", rows)
    settings = yaml.safe_dump({"manifest": manifest}, allow_unicode=True)
    notes = [f"参考 {cfg['assembly']}，使用 {folder.name}。坐标为 1 基闭区间。", ""]
    notes.extend(f"- {name}　{state}　{detail}" for name, state, _, detail in rows)
    notes.extend(["", "UNVERIFIED 的资源需补齐证据后才可启用。", "", "~~~yaml", settings.rstrip(), "~~~"])
    finish(root, out, reference_id, "\n".join(notes),
           dict(files, annotations=table, compatibility=status, report=out / "report.md"),
           verified=verified)


if __name__ == "__main__":
    parser = arguments(__doc__, "reference_id")
    parser.add_argument("--ref-run", type=valid, required=True)
    parser.add_argument("--manifest", default="annotations.yaml")
    run(**vars(parser.parse_args()))
