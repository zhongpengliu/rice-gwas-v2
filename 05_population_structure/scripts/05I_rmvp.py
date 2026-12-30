"""05I  从同批 03E 全面板构建 rMVP 底表和 VanRaden K。
单独运行 snakemake pop_rmvp_shared，完成后核对 report.md 和 kinship_ids.tsv。
"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
sys.path.insert(0, str(BASE))
from common.files import save
from common.population import run_tool, stage

FILES = dict(geno="mvp.geno.bin", desc="mvp.geno.desc", ind="mvp.geno.ind",
             map="mvp.geno.map", kinship="vanraden_k.tsv")
GT = np.array([b"\t0/0", b"\t0/1", b"\t1/1", b"\t./."], dtype="S4")


def bed_rows(bed, count, n):
    """BED 以 A1=ALT 计数，01 表示缺失。仅解码当前一块。"""
    width = (n + 3) // 4
    packed = np.frombuffer(bed.read(count * width), dtype="u1").reshape(count, width)
    codes = (packed[:, :, None] >> np.array([0, 2, 4, 6], dtype="u1")) & 3
    return np.array([2, -1, 1, 0], dtype="i1")[codes.reshape(count, -1)[:, :n]]


def prepare_vcf(task, prefix, path):
    """rMVP 1.0.6 读取明文 VCF。保留 GT 和变异键，染色体沿用 03E 数字映射。"""
    sys.path.insert(0, str(BASE / "03_genotype_qc/scripts"))
    sites = import_module("03D_sites")  # 只用分块读取接口和变异键定义
    vcf = task.read("03E", "vcf", "panel.vcf.gz")
    task.read("03E", "index", "panel.vcf.gz.csi")
    chroms = {r["Name"]: k for k, r in task.chroms.items()}
    with path.open("xb") as out, prefix.with_suffix(".bed").open("rb") as bed, \
            prefix.with_suffix(".bim").open() as bim:
        bed.seek(3)  # task.prefix 已检查文件头
        out.write(b'##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        out.write(("\t".join(task.ids) + "\n").encode())
        for tags, gt in sites.blocks(vcf, task.ids):
            if not np.array_equal(gt, bed_rows(bed, len(tags), task.n)):
                raise ValueError(f"03E VCF 和 BED 实测分型或缺失位置不同，起始位点 {tags[0][-1]}")
            empty = np.flatnonzero((gt < 0).all(axis=1))
            if empty.size:
                raise ValueError(f"03E 全缺失位点 {tags[empty[0]][-1]}，无法计算众数")
            text = GT[gt]
            for j, (chrom, pos, ref, alt, marker) in enumerate(tags):
                key = chroms[chrom]
                expected = sites.site_key(key, chrom, pos, ref, alt)[-1]
                if marker != expected or next(bim, "").split() != [key, marker, "0", str(pos), alt, ref]:
                    raise ValueError(f"03E 变异键或等位基因方向不符 {marker}")
                out.write(f"{key}\t{pos}\t{marker}\t{ref}\t{alt}\t.\tPASS\t.\tGT".encode())
                out.write(text[j].tobytes() + b"\n")
        if bed.read(1) or bim.readline():
            raise ValueError("03E VCF 与 BED 位点数不同")


def impute(gt):
    """独立复核 rMVP Major。argmax 在并列时取最小编码，允许填入 1。"""
    counts = np.column_stack([(gt == dose).sum(axis=1) for dose in range(3)])
    if not counts.any(axis=1).all():
        raise ValueError("03E 含全缺失位点，无法计算众数")
    mode = counts.argmax(axis=1)
    missing = gt < 0
    totals = np.bincount(mode, weights=missing.sum(axis=1), minlength=3).astype(np.int64)
    return np.where(missing, mode[:, None], gt), totals


def verify(tmp, prefix, ids, m):
    """逐格核对底表。小面板独立复算整个 K，大面板复算均匀抽取的子阵。"""
    n = len(ids)
    if (tmp / FILES["ind"]).read_text().splitlines() != ids:
        raise ValueError("rMVP 样本顺序与 03E 不同")
    with (tmp / FILES["map"]).open() as mapping, prefix.with_suffix(".bim").open() as bim:
        if next(mapping, "").split() != ["SNP", "CHROM", "POS", "REF", "ALT"]:
            raise ValueError("rMVP 变异表头错误")
        count = 0
        for count, (line, row) in enumerate(zip(bim, mapping, strict=True), 1):
            chrom, marker, _, pos, alt, ref = line.split()
            if row.split() != [marker, chrom, pos, ref, alt]:
                raise ValueError(f"rMVP 变异顺序或方向错误 {marker}")
        if count != m:
            raise ValueError("rMVP 位点数与 03E 不同")
    path = tmp / FILES["geno"]
    if path.stat().st_size != n * m:
        raise ValueError("rMVP char 底表尺寸不符")
    observed = np.memmap(path, dtype="i1", mode="r", shape=(m, n), order="F")
    idx = np.arange(n) if n*n*m <= 50_000_000 else np.linspace(0, n-1, min(n, 8), dtype=int)
    numerator = np.zeros((len(idx), len(idx)))
    denominator = 0.0
    totals = np.zeros(3, dtype=np.int64)
    block = max(1, 1_000_000 // n)
    with prefix.with_suffix(".bed").open("rb") as bed:
        bed.seek(3)
        for start in range(0, m, block):
            stop = min(m, start + block)
            expected, added = impute(bed_rows(bed, stop - start, n))
            if not np.array_equal(expected, observed[start:stop]):
                raise ValueError(f"rMVP 实测剂量或众数填补不符，位点 {start+1}–{stop}")
            totals += added
            p = expected.mean(axis=1) / 2
            z = expected[:, idx] - 2*p[:, None]
            numerator += z.T @ z
            denominator += 2*np.sum(p*(1-p))
    k = np.loadtxt(tmp / FILES["kinship"], ndmin=2)
    if k.shape != (n, n) or not np.isfinite(k).all() or denominator <= 0:
        raise ValueError("VanRaden K 维度、取值或分母错误")
    if (np.max(np.abs(k-k.T)) > 1e-8 or np.max(np.abs(k.mean(axis=1))) > 1e-6
            or np.linalg.eigvalsh(k)[0] < -1e-6):
        raise ValueError("VanRaden K 对称、中心化或半正定检查失败")
    error = np.max(np.abs(k[np.ix_(idx, idx)] - numerator/denominator))
    if error > 1e-7:
        raise ValueError(f"VanRaden K 独立复算不符，最大差 {error}")
    return totals, len(idx), error


def compute(tmp, log, n, m, jobs):
    run_tool("rmvp", ["env", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1",
                      f"OMP_NUM_THREADS={jobs}", "Rscript", "--vanilla",
                      HERE / "05I_rmvp.R", n, m, jobs], tmp, log)


def run(task):
    prefix, m = task.prefix()
    out = task.out
    log = out / "rmvp.log"
    with TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        prepare_vcf(task, prefix, tmp / "panel.vcf")
        compute(tmp, log, task.n, m, task.jobs)
        totals, checked, error = verify(tmp, prefix, task.ids, m)
        for name in FILES.values():
            (tmp / name).rename(out / name)
    save(out / "kinship_ids.tsv", "Sample_ID", ([i] for i in task.ids))
    task.save(f"来源 {prefix.parent.name}，全板 {task.n:,} 份材料、{m:,} 个 SNP。"
              "rMVP 1.0.6 Major 按完整面板各位点非缺失 ALT 剂量众数填补，并列取较小编码。"
              f"\n\n逐格核对 {task.n*m:,} 格。填入 0、1、2 分别为 {totals[0]:,}、{totals[1]:,}、{totals[2]:,} 格。"
              "\n\n全板 VanRaden K 行列均按 kinship_ids.tsv 排列。"
              f"独立复算 {checked} × {checked} 个元素，最大绝对差 {error:.3g}。",
              ids=out / "kinship_ids.tsv", log=log, **{k: out / v for k, v in FILES.items()})


if __name__ == "__main__":
    run(stage("05I"))
