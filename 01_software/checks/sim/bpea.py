"""01 软件验收。用 analysis 的 python -I -B 运行，唯一参数为全新的模拟输出目录。"""
import csv
from math import isclose
from pathlib import Path
import subprocess
import sys


# 从实际安装的 analysis 找同一清单下的 gwas，固定软件来源。
software = Path(sys.prefix).resolve().parents[2]
gwas = software / ".pixi/envs/gwas"
example = gwas / "share/bpea/examples/input"


def run(folder, program, *args):
    command = ["bash", software / "run_env.sh", "gwas",
               gwas / "bin" / program, *args]
    with (folder / f"{program}.stdout").open("x") as log:
        return subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)


def make_panel(folder, n):
    # 另一条染色体上构造完全连锁的一组 SNP。009 和 9 代表不同标记，P 值表倒序。
    markers = ["009", "9", "a-3", "b_4", "x.5", "last"]
    names = [f"S{i:03d}" for i in reversed(range(n))]
    calls = ["0/0", "1/1"] * (n // 2) + ["0/0"] * (n % 2)
    with (folder / "demo.vcf").open("x") as out:
        print("##fileformat=VCFv4.2", file=out)
        print("##contig=<ID=7,length=100000>", file=out)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=out)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names, sep="\t", file=out)
        for i, marker in enumerate(markers):
            print(7, 13000 + i * 1000, marker, "A", "G", 60, "PASS", ".", "GT", *calls, sep="\t", file=out)
    run(folder, "plink", "--vcf", folder / "demo.vcf", "--double-id", "--keep-allele-order",
        "--make-bed", "--threads", "1", "--memory", "512", "--out", folder / "panel").check_returncode()
    samples = [s.split()[1] for s in (folder / "panel.fam").read_text().splitlines()]
    ids = [s.split()[1] for s in (folder / "panel.bim").read_text().splitlines()]
    if samples != names or ids != markers:
        raise ValueError("PLINK 模拟样本或位点发生变化")
    with (folder / "gwas.tsv").open("x") as out:
        print("marker_id\tpvalue", file=out)
        for marker in reversed(markers):
            print(marker, "1e-8" if marker == "9" else "0.4", sep="\t", file=out)
    (folder / "genes.gff3").write_text("##gff-version 3\n7\tsim\tgene\t15500\t16000\t.\t+\t.\tID=geneX\n")


def table(path, columns):
    with path.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        if not set(columns.split()).issubset(rows.fieldnames or []):
            raise ValueError(f"表头不完整 {path}")
        return list(rows)


def check(folder, source, threshold, expected, genes):
    # 两个模拟面板均由完全连锁的标记组组成，每组恰有一个显著标记或全部无信号。
    run(folder, "bpea", "qtl", "--bfile", source / "panel", "--gwas", source / "gwas.tsv",
        "--gff", source / "genes.gff3", "--p1", threshold, "-p", folder / "qtl", "-t", "1").check_returncode()
    n = len((source / "panel.fam").read_text().splitlines())
    sites = [s.split() for s in (source / "panel.bim").read_text().splitlines()]
    p = {r["marker_id"]: float(r["pvalue"]) for r in table(source / "gwas.tsv", "marker_id pvalue")}
    intervals = table(folder / "qtl.intervals.tsv", "qtl_id chrom start end representative")
    members = table(folder / "qtl.members.tsv", "qtl_id marker_id pos pvalue n_obs r2_to_reference")
    overlaps = table(folder / "qtl.genes.tsv", "qtl_id chrom gene_id overlap_bp evidence")
    leads = {r["qtl_id"]: r["representative"] for r in intervals}
    if len(intervals) != len(leads) or len(leads) != len(expected) or set(leads.values()) != set(expected):
        raise ValueError(f"代表标记或区间数异常 {folder} {leads}")
    for row in intervals:
        lead = row["representative"]
        chrom, start, end, count = expected[lead]
        if (row["chrom"], int(row["start"]), int(row["end"]), int(row["n_members"])) != expected[lead]:
            raise ValueError(f"区间边界或成员数异常 {row}")
        if int(row["length_bp"]) != end - start + 1 or float(row["representative_p"]) != p[lead]:
            raise ValueError(f"区间长度或 P 值异常 {row}")
        ids = [m["marker_id"] for m in members if m["qtl_id"] == row["qtl_id"]]
        inside = [s[1] for s in sites if s[0] == chrom and start <= int(s[3]) <= end]
        if len(ids) != count or sorted(ids) != sorted(inside) or min(ids, key=p.get) != lead:
            raise ValueError(f"区间成员与 BIM 或 P 值不符 {ids}")
    if len(members) != sum(block[3] for block in expected.values()):
        raise ValueError(f"成员总数不符 {folder}")
    for row in members:
        site = sites[int(row["variant_index"])]
        if (row["marker_id"], row["pos"], float(row["pvalue"])) != (site[1], site[3], p[site[1]]):
            raise ValueError(f"成员标记与输入不符 {row}")
        if int(row["n_obs"]) != n or not isclose(float(row["r2_to_reference"]), 1, rel_tol=1e-12):
            raise ValueError(f"完整观测数或完全连锁检验不符 {row}")
    result = [(leads[r["qtl_id"]], r["chrom"], r["gene_id"], int(r["overlap_bp"]), r["evidence"]) for r in overlaps]
    if result != genes:
        raise ValueError(f"基因重叠不符 {result}")
    print("PASS BPEA", folder.name, n, "samples", len(sites), "markers", len(intervals), "intervals",
          len(members), "members", len(overlaps), "gene overlaps", flush=True)


def main():
    if len(sys.argv) != 2 or not sys.flags.isolated or not sys.dont_write_bytecode:
        raise SystemExit("用法见 01 软件验收，analysis 环境 python -I -B checks/sim/bpea.py 新目录")
    out = Path(sys.argv[1]).resolve()
    out.mkdir()
    check(out, example, "1e-5", {"m0": ("1", 1000, 5000, 5), "m5": ("1", 901000, 905000, 5)},
          [("m0", "1", "gene1", 1001, "positional_overlap")])
    boundary = out / "boundary"
    boundary.mkdir()
    make_panel(boundary, 50)
    check(boundary, boundary, "1e-5", {"9": ("7", 13000, 18000, 6)},
          [("9", "7", "geneX", 501, "positional_overlap")])
    empty = out / "empty"
    empty.mkdir()
    check(empty, example, "1e-14", {}, [])

    # 故意缺失文件，须由 BPEA 拒绝，不能把环境或加载错误算作通过。
    missing = out / "missing"
    missing.mkdir()
    process = run(missing, "bpea", "qtl", "--bfile", example / "panel", "--gwas", missing / "missing.tsv",
                  "--gff", example / "genes.gff3", "--p1", "1e-5", "-p", missing / "qtl", "-t", "1")
    log = (missing / "bpea.stdout").read_text()
    if (process.returncode != 2 or "bpea: [Errno 2]" not in log
            or "missing.tsv" not in log or (missing / "qtl.intervals.tsv").exists()):
        raise ValueError(f"缺失输入处理异常 {log}")
    print("PASS BPEA missing GWAS rejected, exit 2")


if __name__ == "__main__":
    main()
