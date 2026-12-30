"""数值校准。构造具有已知 REML 最优方差比的模拟响应，不解释遗传力或统计功效。"""
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.stats import t
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kernels.matched_ld import gemma_null

base, out = (Path(s).resolve() for s in sys.argv[1:])
src = base/"gwas"
gemma = Path(__file__).resolve().parents[2]/".pixi/envs/gwas/bin/gemma"
out.mkdir()
K = np.loadtxt(src/"output/K.sXX.txt")
C = np.loadtxt(src/"gemma.cov")
n, d = C.shape
assert K.shape == (n,n) and np.linalg.matrix_rank(C) == d
# 在固定效应的正交补中，每个特征方向的响应平方恰等于目标协方差的特征值。
# 因而限制似然的每一项在同一个方差比达到最优。不是用随机样本估计偏差。
q = np.linalg.qr(C, mode="complete")[0][:,d:]
lam, vec = np.linalg.eigh(q.T @ K @ q)
assert lam.min()>-1e-7 and np.ptp(lam)>0.1
markers = (src/"markers").read_text().splitlines()
for h in (0.25, 0.65):
    tag = f"control_{int(100*h)}"
    y = q @ (vec @ np.sqrt(h*lam+1-h)) + 7
    np.savetxt(out/(tag+".txt"),y,fmt="%.17g")
    with (out/(tag+".stdout")).open("x") as log:
        subprocess.run([gemma,"-bfile",src/"panel","-p",tag+".txt","-k",src/"output/K.sXX.txt",
                        "-c",src/"gemma.cov","-lmm","1","-miss","0.25","-maf","0.01","-hwe","0",
                        "-o",tag],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
    vg,ve = gemma_null(out/"output"/(tag+".log.txt"))
    ratio = vg/ve
    assert abs(ratio-h/(1-h)) < 2e-4,(ratio,h)
    rows = np.genfromtxt(out/"output"/(tag+".assoc.txt"),names=True,dtype=None,encoding="utf-8")
    assert rows["rs"].tolist()==markers and np.isfinite(rows["p_wald"]).all()
    p = 2*t.sf(abs(rows["beta"]/rows["se"]),n-d-1)
    np.testing.assert_allclose(rows["p_wald"],p,rtol=2e-5,atol=1e-13)
    print("PASS GEMMA calibration",n,"samples",len(markers),"markers",
          "expected vg/ve",h/(1-h),"observed",ratio)
