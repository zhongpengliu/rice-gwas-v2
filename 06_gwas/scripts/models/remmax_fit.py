"""06O 单性状原生 GMAT 计算。仅在临时目录中运行，当前目录含 panel.* 与 pheno。"""
import logging
import json
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import random_pair as draws
from remmax_variance import estimate


def scan(p_cut, seed, max_iter):
    # GMAT 2020.4.9 仍引用旧 NumPy 别名。固定抽样顺序，保留原版十万对近似初筛。
    for name, alias in (("int", int), ("float", float), ("bool", bool)):
        if name not in vars(np):
            setattr(np, name, alias)
    import gmat.remma.random_pair as rp
    rp.random_pair = draws.random_pair
    rp.random_pairAD = draws.random_pairAD
    from gmat.gmatrix import agmat
    from gmat.uvlmm.uvlmm_varcom import wemai_multi_gmat
    from gmat.remma import annotation_snp_pos
    from gmat.remma.remma_epiAA.remma_epiAA_approx import remma_epiAA_approx
    remma_epiAA_approx.__globals__["random_pair"] = draws.random_pair
    np.random.seed(seed)
    agmat("panel")
    k = np.loadtxt("panel.agrm0")
    n = len(Path("panel.fam").read_text().splitlines())
    if (k.shape != (n,n) or not np.isfinite(k).all() or not np.allclose(k,k.T)
            or min(k.diagonal()) <= 0):
        raise ValueError("REMMAX 加性亲缘矩阵错误")
    pheno = [line.split() for line in Path("pheno").read_text().splitlines()]
    if [line[:2] for line in pheno] != [s.split()[:2] for s in Path("panel.fam").read_text().splitlines()]:
        raise ValueError("GMAT 表型与 FAM 样本顺序不符")
    y = np.asarray([float(row[-1]) for row in pheno])
    matrices = [k, k*k]
    attempts, vc = estimate(wemai_multi_gmat, matrices, y, max_iter)
    for row in attempts:
        for key,val in row.items():
            if val is None or (isinstance(val,float) and not math.isfinite(val)):
                row[key] = "NA"
    with open("fit.json","x") as report:
        json.dump(attempts, report, allow_nan=False)
    # 唯一的扫描入口。没有经过原生双阈值确认的方差，不生成任何位点对。
    if vc is None:
        return
    if attempts[-1]["Status"] != "CONVERGED":
        raise ValueError("GMAT 方差与准入状态不一致")
    np.random.seed(seed)
    remma_epiAA_approx("pheno", "panel", matrices, vc, p_cut=p_cut, out_file="epiAA")
    result, = [x for x in ("epiAA","epiAA.txt","epiAA.epiAA") if Path(x).is_file()]
    annotation_snp_pos(result, "panel", p_cut=p_cut, dis=0)
    if result != "epiAA":
        Path(result).rename("epiAA")
        Path(result+".anno").rename("epiAA.anno")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    try:
        scan(float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
    except SystemExit as exc:
        raise RuntimeError("GMAT 提前退出") from exc
