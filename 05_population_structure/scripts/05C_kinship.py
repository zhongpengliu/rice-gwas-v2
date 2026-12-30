"""05C 用完整 03E 面板计算 GEMMA 标准化亲缘矩阵。矩阵和 ID 文件按原 FAM 顺序配套。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import figure, save_figure, run_tool, stage


def verify_log(path,n,m):
    log = path.read_text()
    for label,expected in (("individuals",n),("SNPs/var",m)):
        found = re.findall(r"number of analyzed "+label+r"\s*=\s*(\d+)",log)
        if found!=[str(expected)]:
            raise ValueError(f"GEMMA 实测 {label} 为 {found}，03E 预期 {expected}")


def validate(k,n):
    if k.shape!=(n,n) or not np.isfinite(k).all() or np.any(np.diag(k)<=0):
        raise ValueError("亲缘矩阵的维度、取值或对角线错误")
    symmetry = np.max(np.abs(k-k.T))
    center = np.max(np.abs(k.mean(axis=1)))
    if symmetry>1e-8 or center>1e-6:
        raise ValueError(f"亲缘矩阵不对称或未中心化 {symmetry} / {center}")
    low = np.linalg.eigvalsh(k)[0]
    if low < -1e-6:
        raise ValueError(f"亲缘矩阵不是半正定矩阵 {low}")
    return symmetry,center,low


def draw(task,k):
    fig = figure("Genomic relatedness",f"{task.owner}    /    {task.n:,} samples    /    {task.m:,} SNPs    /    GEMMA standardized",8,7.5)
    ax = fig.add_axes([.13,.13,.73,.71])
    # 仅色标按非对角元素分位数截断，矩阵及行列顺序不变。
    limit = max(1e-6,np.percentile(np.abs(k[np.triu_indices(task.n,1)]),99))
    heat = ax.imshow(k,cmap="BrBG",clim=(-limit,limit),interpolation="nearest",aspect="equal",
                     extent=(.5,task.n+.5,task.n+.5,.5))
    ax.set(xlabel="Sample index in panel.fam",ylabel="Sample index in panel.fam")
    fig.colorbar(heat,ax=ax,shrink=.85,extend="both",label="Standardized relatedness")
    fig.text(.09,.043,"Color scale limited to the 99th percentile of absolute off-diagonal values.",fontsize=8)
    save_figure(fig,task.out/"kinship.pdf")


def run(task):
    prefix,m = task.prefix()
    if task.n<2:
        raise ValueError("亲缘矩阵至少需要两份材料")
    out = task.out
    with TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        # 03E 的 FAM 表型全为 -9。这个占位列只让 -gk 包含全部材料，不参与表型建模。
        include = tmp/"include.txt"
        include.write_text("1\n"*task.n)
        run_tool("gwas",["gemma","-bfile",prefix,"-p",include,"-gk",2,"-miss",1,
                         "-maf",0,"-hwe",0,"-outdir",tmp,"-o","K"],tmp,tmp/"gemma.stdout")
        verify_log(tmp/"K.log.txt",task.n,m)
        k = np.loadtxt(tmp/"K.sXX.txt",ndmin=2)
        symmetry,center,low = validate(k,task.n)
        (tmp/"K.sXX.txt").rename(out/"kinship.tsv")
        (tmp/"K.log.txt").rename(out/"gemma.log")
    save(out/"kinship_ids.tsv","Sample_ID",([s] for s in task.ids))
    draw(task,k)
    task.save(f"GEMMA -gk 2 实际使用 {task.n:,} 份材料、全部 {m:,} 个 SNP。矩阵为 {task.n} × {task.n}。"
              f"\n\n最大对称误差 {symmetry:.3g}，最大绝对行均值 {center:.3g}，最小特征值 {low:.3g}。"
              "\n\nkinship.tsv 为无表头数值矩阵。行列编号均见 kinship_ids.tsv，顺序与 03E 的 FAM 一致。"
              "占位列只用于纳入所有材料，未使用真实表型。",
              kinship=out/"kinship.tsv",ids=out/"kinship_ids.tsv",plot=out/"kinship.pdf",log=out/"gemma.log")


if __name__=="__main__":
    run(stage("05C"))
