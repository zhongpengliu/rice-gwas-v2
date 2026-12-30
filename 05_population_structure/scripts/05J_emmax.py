"""05J 把 03E 全面板转为 EMMAX 输入，核对每格剂量和 Balding–Nichols 亲缘矩阵。"""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import fam_ids, run_tool, stage

# PLINK BED 每字节由低到高存四份样本。03E 固定 A1=ALT，-1 表示缺失。
BED_DOSE = np.array([2, -1, 1, 0], dtype=np.int8)[
    (np.arange(256)[:, None] >> np.arange(0, 8, 2)) & 3]


def verify_conversion(prefix, tmp, ids, chroms):
    """分块读取 BED 与 TPED，独立用填补前的 BED 重建 BN 矩阵。"""
    if fam_ids(tmp/"emmax.tfam") != ids:
        raise ValueError("TFAM 样本或顺序与 03E 不一致")
    expected = Counter({c: int(row["SNPs"]) for c, row in chroms.items()})
    n, m = len(ids), sum(expected.values())
    if n < 2 or m == 0:
        raise ValueError("05J 至少需要两份材料和一个多态 SNP")
    width = (n+3)//4
    total = np.zeros((n, n))
    missing = 0
    seen = Counter()
    with prefix.with_suffix(".bed").open("rb") as bed, prefix.with_suffix(".bim").open() as bim, \
            (tmp/"emmax.tped").open("rb") as tped:
        if bed.read(3) != b"\x6c\x1b\x01":
            raise ValueError("BED 头部或存储方向错误")
        for start in range(0, m, 4096):
            size = min(4096, m-start)
            packed = np.frombuffer(bed.read(size*width), dtype=np.uint8)
            if packed.size != size*width:
                raise ValueError("03E BED 提前结束")
            doses = BED_DOSE[packed].reshape(size, -1)[:, :n]
            pairs = np.empty((size, 2*n), dtype=np.uint8)
            for i in range(size):
                chrom, marker, cm, pos, alt, ref = bim.readline().split()
                row = tped.readline().split(maxsplit=4)
                if (marker != f"{chrom}:{pos}:{ref}:{alt}" or len(row) != 5
                        or row[:4] != [chrom.encode(), marker.encode(), b"0", pos.encode()] or cm != "0"):
                    raise ValueError(f"TPED 变异键、位置或顺序与 03E 不符 {marker}")
                seen[chrom] += 1
                fields = row[4].split()
                raw = b"".join(fields)
                if len(fields) != 2*n or len(raw) != 2*n:
                    raise ValueError(f"TPED 等位基因列数或格式错误 {marker}")
                pairs[i] = np.frombuffer(raw, dtype=np.uint8)
            # --recode 12 的 1 为 ALT，2 为 REF。只有 0 0 表示缺失。
            left, right = pairs[:, ::2], pairs[:, 1::2]
            if pairs.min() < 48 or pairs.max() > 50 or np.any((left == 48) != (right == 48)):
                raise ValueError("TPED 存在非法编码或半缺失分型")
            converted = (left == 49).astype(np.int8) + (right == 49)
            converted[left == 48] = -1
            if not np.array_equal(converted, doses):
                i, j = np.argwhere(converted != doses)[0]
                raise ValueError(f"TPED 与 BED 剂量或缺失不符，位点行 {start+i+1}，样本 {ids[j]}")

            called = doses >= 0
            counts = called.sum(axis=1)
            sums = doses.sum(axis=1, where=called)
            if np.any((sums == 0) | (sums == 2*counts)):
                raise ValueError("03E 存在全缺失或等位基因单态位点，无法计算 BN")
            missing += doses.size - int(counts.sum())
            mu = (sums/counts)[:, None]
            z = np.where(called, doses-mu, 0.0) / np.sqrt(mu*(2-mu))
            total += z.T @ z
        if bed.read(1) or bim.readline() or tped.readline() or seen != expected:
            raise ValueError("BED、BIM 或 TPED 位点计数与 03E 不一致")
    return total/m, missing


def verify_kinship(tmp, reference, m):
    """EMMAX 可能分多块计算，核对处理总量及最终矩阵。"""
    log = (tmp/"emmax-kin.log").read_text()
    blocks = re.findall(r"computing kinship matrix with (?:the remaining )?(\d+) SNPs", log, re.I)
    if (re.findall(r"Identified (\d+) individuals from TFAM", log) != [str(len(reference))]
            or sum(map(int, blocks)) != m or re.findall(r"^nex = (\d+)", log, re.M) != ["0"]
            or re.findall(r"^nex_call_rate = (\d+)", log, re.M) != ["0"]):
        raise ValueError("EMMAX 样本或位点纳入日志与 03E 不符")
    k = np.loadtxt(tmp/"kinship_bn.tsv", ndmin=2)
    if k.shape != reference.shape or not np.isfinite(k).all():
        raise ValueError("BN 矩阵维度或数值异常")
    error = np.max(np.abs(k-reference))
    if error > 1e-8 or np.max(np.abs(k-k.T)) > 1e-8:
        raise ValueError(f"BN 矩阵不对称或与独立复算不符，最大差 {error:.3g}")
    return error


def run(task):
    prefix, m = task.prefix()
    out = task.out
    with TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        task.plink(prefix, ["--recode", "12", "transpose", "--output-missing-genotype", "0"], tmp, "emmax")
        reference, missing = verify_conversion(prefix, tmp, task.ids, task.chroms)
        # 不加 -s，避免改成 IBS。显式指定 BN 矩阵的文件名。
        run_tool("gwas", ["emmax-kin-intel64", "-v", "-d", 10, "-o", "kinship_bn.tsv", "emmax"],
                 tmp, tmp/"emmax-kin.log")
        error = verify_kinship(tmp, reference, m)
        for name in ("emmax.tped", "emmax.tfam", "kinship_bn.tsv", "emmax-kin.log"):
            (tmp/name).rename(out/name)
    save(out/"kinship_ids.tsv", "Sample_ID", ([s] for s in task.ids))
    task.save(f"PLINK --keep-allele-order --recode 12 transpose，{task.n:,} 份材料、{m:,} 个 SNP。"
              f"逐格核对 {task.n*m:,} 格，其中缺失 {missing:,} 格。TPED 的 1 为 ALT，2 为 REF，0 0 为缺失。"
              "\n\nemmax-kin-intel64 -v -d 10 -o kinship_bn.tsv emmax。矩阵无表头，"
              "行列顺序见 kinship_ids.tsv，与 03E FAM 和 TFAM 一致。"
              "\n\n独立复算按位点计算非缺失 ALT 剂量均值 μ，中心化后缺失置零。"
              "各位点中心化剂量外积除以 μ(2−μ)，再取全部位点的平均。"
              f"与 BN 矩阵最大绝对差 {error:.3g}，容差 1e-8。",
              tped=out/"emmax.tped", tfam=out/"emmax.tfam", kinship=out/"kinship_bn.tsv",
              ids=out/"kinship_ids.tsv", log=out/"emmax-kin.log")


if __name__ == "__main__":
    run(stage("05J"))
