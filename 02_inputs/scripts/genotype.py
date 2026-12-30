"""02B　核对面板与指定的参考版本，查看 chromosomes.tsv、samples.tsv 和报告。"""
from collections import Counter
from pathlib import Path
import sys
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.files import arguments, location, fresh, finish, save, records, receive, source_run
from common.inputs import panel, reference, sample_id, SAMPLES, metadata
from common.paths import distinct_files


def contigs(header, seqs, aliases):
    names = list(header.contigs)
    if not names or set(aliases) - set(names):
        raise ValueError("请声明所有 contig，别名的原名必须出现在变异表头")
    mapping = {c: aliases.get(c, c) for c in names}
    if len(set(mapping.values())) != len(names) or set(mapping.values()) - seqs.keys():
        raise ValueError("序列无法唯一对应参考，请检查 aliases")
    if {k for k, v in seqs.items() if v["Chrom_ID"]} - set(mapping.values()):
        raise ValueError("缺少目标染色体的表头")
    for chrom, name in mapping.items():
        size = header.contigs[chrom].length
        if size is not None and size != int(seqs[name]["Length"]):
            raise ValueError(f"{chrom} 表头长度与参考不符")
    return mapping


def inspect(files, ref, aliases):
    """顺序读取全部记录。每条序列最多保留三个探针，用原索引独立回查。"""
    source, index = str(files["variants"]), str(files["index"])
    seqs = {r["Reference_Chrom"]: r for r in records(ref["sequences"])}
    counts, fields, probes = Counter(), Counter(), {}
    tags = ("GT", "DP", "GQ", "AD")
    with pysam.VariantFile(source, index_filename=index) as stream, \
         pysam.FastaFile(str(ref["fasta"]), filepath_index=str(ref["fai"])) as fasta:
        if (source.endswith(".bcf") and not stream.is_bcf) or (source.endswith(".vcf.gz") and not stream.is_vcf):
            raise ValueError("变异文件实际格式与后缀不符")
        header = stream.header
        samples = [sample_id(s) for s in header.samples]
        if not samples or len(samples) != len(set(samples)):
            raise ValueError("变异表头须有唯一的非空样本编号")
        fmt = {k: header.formats[k].type if k in header.formats else "未声明" for k in tags}
        if fmt["GT"] != "String":
            raise ValueError("缺少有效的 GT 定义")
        mapping = contigs(header, seqs, aliases)
        previous = None
        for row in stream:
            chrom = row.contig
            if chrom not in mapping:
                raise ValueError(f"记录出现未声明序列 {chrom}")
            if previous != chrom:
                if chrom in counts:
                    raise ValueError("染色体记录不连续 " + chrom)
                previous, last = chrom, 0
                sequence = fasta.fetch(mapping[chrom]).upper()
                probes[chrom] = {"first": row}
            if row.pos < 1 or row.stop > len(sequence) or row.pos < last:
                raise ValueError(f"坐标越界或未排序 {chrom}:{row.pos}")
            if not row.ref or row.ref.upper() != sequence[row.start:row.start + len(row.ref)]:
                raise ValueError(f"REF 与参考不符 {chrom}:{row.pos}")
            if "GT" not in row.format or len(row.samples) != len(samples):
                raise ValueError(f"缺 GT 或样本列数不符 {chrom}:{row.pos}")
            for tag in tags:
                if tag in row.format:
                    fields[tag] += 1
            last = row.pos
            counts[chrom] += 1
            if row.pos * 2 >= len(sequence):
                probes[chrom].setdefault("mid", row)
            probes[chrom]["last"] = row
        if not any(counts[c] for c, name in mapping.items() if seqs[name]["Chrom_ID"]):
            raise ValueError("没有目标染色体记录")

    rows = []
    with pysam.VariantFile(source, index_filename=index) as indexed:
        for chrom, name in mapping.items():
            points = {id(r): r for r in probes.get(chrom, {}).values()}
            for row in points.values():
                if not any(str(x) == str(row) for x in indexed.fetch(chrom, row.start, row.pos)):
                    raise ValueError(f"索引回读与顺序记录不符 {chrom}:{row.pos}")
            rows.append([chrom, name, seqs[name]["Chrom_ID"], seqs[name]["Length"],
                         header.contigs[chrom].length or "", counts[chrom], len(points),
                         "PASS" if points else "NO_RECORDS"])
    return samples, rows, fmt, fields


def run(root, panel_id, run, ref, reserved=None):
    out = fresh(location(root, "panels", panel_id, "02B", run), reserved)
    cfg, files = panel(root, panel_id)
    rid, version = source_run(ref)
    a = location(root, "references", rid, "02A", version)
    source = receive(root, a, rid)
    if source != dict(reference(root, rid)[1], sequences=a / "sequences.tsv"):
        raise ValueError("指定的参考声明与交接表不一致")
    distinct_files({**source, **files})
    info = metadata(files.get("samples_source"), SAMPLES)
    ids, chroms, fmt, counts = inspect(files, source, cfg["aliases"])

    # 保留全部面板样本，元数据独有的编号追加在末尾，VCF_Order 留空。
    order = {s: i for i, s in enumerate(ids, 1)}
    samples, table = out / "samples.tsv", out / "chromosomes.tsv"
    save(samples, "Sample_ID VCF_Order Name Subspecies Source Batch Metadata_Status",
         ([s, order.get(s, ""), *(info.get(s, {}).get(k, "") for k in SAMPLES[1:]),
           "PRESENT" if s in info else "NO_METADATA"] for s in dict.fromkeys([*ids, *info])))
    save(table, "VCF_Chrom Reference_Chrom Chrom_ID Length Header_Length Records Probes Index_Status", chroms)
    notes = (f"参考 {ref}。{len(ids)} 份材料，{len(info)} 条元数据。"
             f"缺少元数据 {len(order.keys()-info.keys())} 份，仅见于元数据 {len(info.keys()-order.keys())} 份。\n\n"
             f"全部 {sum(x[5] for x in chroms)} 条记录的顺序、坐标和 REF 核对通过。"
             f"索引回读 {sum(x[6] for x in chroms)} 条，取每条序列首条、物理中点后首条和末条，重复只算一次。"
             "未按深度、质量或基因型值筛选。\n\n表头类型与含该 FORMAT 字段的记录数\n\n")
    notes += "\n".join(f"- {k}　{v}　{counts[k]}" for k, v in fmt.items())
    if files["index"].stat().st_mtime_ns < files["variants"].stat().st_mtime_ns:
        notes += "\n\nREVIEW 索引时间早于数据。抽查不代表全索引通过。"
    finish(root, out, panel_id, notes, dict(files, reference_table=a / "inputs.tsv",
                                           samples=samples, chromosomes=table))


if __name__ == "__main__":
    p = arguments(__doc__, "panel_id")
    p.add_argument("--ref", required=True, help="参考编号@02A版本")
    run(**vars(p.parse_args()))
