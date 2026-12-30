"""06K/06M 的最小边界测试。analysis 环境内直接运行，不调用任何工作流。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import gzip
import sys

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"06_gwas/scripts")]
from rmvp_models import SUMMARY, normalize, screen, verify_base


def check(folder):
    # 前 8 份有表型。首行实测全 0，完整面板填补众数为 2，不能因此通过单态检查。
    pc = [0,0,0,0,2,2,2,2]
    observed = [[0]*6+[-1,-1],[-1]*8,[0,0,-1,0,0,-1,2,2],[0,1,0,0,0,0,0,0],
                [1]*8,pc,[0,0,2,0,0,0,0,0],[0,2,0,2,0,2,0,2]]
    g = np.array([r+[2]*8 for r in observed],dtype="i1")
    m,n = g.shape
    rows = [f"2:{i+1}:A:C" for i in range(m)]
    bed = np.array([3,2,0,1],dtype="u1")[g]
    packed = bed[:,::4]+(bed[:,1::4]<<2)+(bed[:,2::4]<<4)+(bed[:,3::4]<<6)
    d = SimpleNamespace(n=n,m=m,ids=[str(i) for i in range(n)],block=3,method="MLM",
                        source="rmvp_shared",base=folder,bim=folder/"panel.bim",packed=lambda:packed,
                        scan=dict(max_missing=.25,min_maf=.125),cov=np.c_[np.ones(n),pc*2],
                        plan={"T":dict(Trait_Threshold=.001,Study_Threshold=.0005)})
    d.bim.write_text("".join(f"2 {key} 0 {i+1} C A\n" for i,key in enumerate(rows)))
    (folder/"mvp.geno.ind").write_text("\n".join(d.ids)+"\n")
    (folder/"mvp.geno.map").write_text("SNP CHROM POS REF ALT\n"+"".join(
        f"{key} 2 {i+1} A C\n" for i,key in enumerate(rows)))
    filled = np.where(g<0,2,g)
    geno = folder/"mvp.geno.bin"
    geno.write_bytes(filled.tobytes(order="F"))
    assert list(verify_base(d))==[0,0,12]
    missing,af,reason = screen(d,np.arange(n)<8,"OK")
    assert reason.tolist()==[3,1,0,2,3,4,0,0] and np.isnan(af[1]) and af[6]==.125
    # 连续三条可检验行，分别模拟 P 等于门槛、下溢、无效。后两项不计命中。
    native = (dict(SNP=rows[i],Beta="2",SE="1",P=p) for i,p in zip((2,6,7),(".001","0","NA")))
    result = normalize(d,"T",folder,native,8,"OK",missing,af,reason)
    summary = dict(zip(SUMMARY,result,strict=True))
    assert (summary["Tested"],summary["Valid"],summary["Invalid"],summary["Trait_Hits"])==(3,1,2,1)
    with gzip.open(folder/"statistics.tsv.gz","rt") as f:
        stats = f.read().splitlines()
    assert stats[3].endswith("OK\tTRAIT\t0")
    assert stats[7].endswith("INTERNAL_FLOOR\tNONE\tNA") and stats[8].endswith("INVALID_STAT\tNONE\tNA")
    filled[0,6] = 0
    geno.write_bytes(filled.tobytes(order="F"))
    try:
        verify_base(d)
    except ValueError as error:
        assert "众数" in str(error)
    else:
        raise AssertionError("错误的性状子集众数未被拒绝")
    print("PASS 06K/06M raw QC, thresholds, collinearity, zero/NA P, tampered mode")


if __name__=="__main__":
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
