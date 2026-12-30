"""只生成模拟输入。运行单个场景，输出验收表和原生拟合记录。"""
import argparse
from importlib import import_module
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent/"06_gwas/scripts")]
from common.files import save
from common.association import REMMAX_DEFAULTS
from sparse_data import execute

aa = import_module("06O_remmax")


def make(folder, n, m, seed, percent, strength, structure, scale=1.):
    """家系内独立残差；重复分型只在指定设计中引入，缺失在生成表型之后加入。"""
    rng = np.random.default_rng(seed)
    x = rng.choice([-1,1], (n,m))
    if structure != "none":
        groups = rng.choice([-1,1], ((n+5)//6,m)).repeat(6,axis=0)[:n]
        x = np.where(rng.random((n,m))<.6,groups,x)
        if structure == "replicate":
            x[1:n:6] = x[:n-1:6]
    left, right = 5, 351
    a = x@rng.normal(size=m)/np.sqrt(m)
    noise = rng.normal(size=n)
    y = scale*(a + strength*x[:,left]*x[:,right] + noise)
    calls = (x.T+1).astype("i1")
    missing = np.random.default_rng(seed+71).uniform(size=calls.shape)<percent/100
    calls[missing] = -1
    ids = [f"Line_{i:05d}" for i in range(n)]
    ids[:3] = ["001","1","NA"]
    keys = [(str(1+j//256),f"m{j}",(j%256+1)*1000,"A","G") for j in range(m)]
    out = folder/"panel"
    padded = np.pad(np.array([3,2,0,1],dtype="u1")[calls], ((0,0),(0,(-n)%4)))
    packed = np.bitwise_or.reduce(padded.reshape(m,-1,4)<<np.array([0,2,4,6],dtype="u1"),axis=2)
    out.with_suffix(".bed").write_bytes(bytes([108,27,1])+packed.tobytes())
    d = SimpleNamespace(out=folder/"scan",sparse=out,sites=keys,m=m,ids=ids,n=n,y={"Sim":y},
                        rules={"min_observed":30,"alpha":.05},remmax=REMMAX_DEFAULTS.copy())
    return d,calls,(keys[left][1],keys[right][1])


def probe(d, raw, work):
    obs,mask,status = aa.phenotype(d,"Sim",1)
    assert status=="OK"
    original = raw[mask][:,obs]
    _,audit = aa.prepare(d, "Sim", obs, np.flatnonzero(mask), work, d.remmax)
    # 读取 2 位编码，在本测试中直接按 A2 解释，独立于业务路径解码。
    b = np.frombuffer((work/"panel.bed").read_bytes(),dtype="u1",offset=3)
    code = ((b[:,None] >> np.arange(0,8,2)) & 3).reshape(len(original),-1)[:,:obs.sum()]
    a2 = np.array([0,-1,1,2])[code]
    assert (a2>=0).all() and np.array_equal(a2[original>=0],2-original[original>=0])
    assert audit[7]==int((original<0).sum())==sum(audit[8:11])
    np.save(work/"expected_ref.npy",a2.T.astype(float))
    execute("remmax",["python","-I","-B",HERE/"check_remmax_bed.py"],work,d.out.parent/"readback.log")
    return audit


def exercise(args):
    out = args.folder.resolve()
    out.mkdir()
    with TemporaryDirectory() as temp:
        src = Path(temp)
        d,calls,target = make(src,args.samples,args.markers,args.seed,args.missing,args.effect,args.structure,args.scale)
        d.out = out/"scan"
        d.remmax.update(imputation=args.method,seed=args.fill_seed,max_iter=args.max_iter)
        original = d.sparse.with_suffix(".bed").read_bytes()
        if aa.phenotype(d,"Sim",1)[2] != "OK":
            raise AssertionError("模拟信号未通过入模判定，请核对表型量纲和有效样本")
        audit = None
        if args.probe:
            work = src/"work"
            work.mkdir()
            audit = probe(d,calls,work)
        summary,hub,rows,logs,attempts,missing = aa.scan((d,"Sim"))
        assert original==d.sparse.with_suffix(".bed").read_bytes()
        assert not args.probe or audit==missing
    assert missing[7] == sum(missing[8:11]) and missing[-3:-1]==[0,0]
    assert summary[5]==summary[4]*(summary[4]-1)//2
    log = logs["log_Sim"].read_text()
    if summary[12]!="CONVERGED":
        assert not rows and summary[7:12]==["NA"]*5 and hub[1:-1]==["NA"]*5
        assert "Randomly select" not in log
    else:
        assert "Randomly select" in log and len(rows)+summary[9]==summary[7]
        assert attempts[-1][-1]=="CONVERGED"
    records = [dict(zip(aa.PAIR_COLUMNS.split(),r,strict=True)) for r in rows]
    assert all(r["Status"]=="OK" and r["Variance_Fit"]=="CONVERGED" for r in records)
    if summary[-1]=="OK":
        assert sum(s["SIG_BONF"]=="Yes" for s in records)==summary[10]
        assert all((s["P"]<.05/summary[5])==(s["SIG_BONF"]=="Yes") for s in records)
    match = [r for r in records if (r["SNP1"],r["SNP2"])==target]
    result = [args.seed,args.structure,args.missing,args.effect,args.scale,args.method,args.fill_seed,
              match[0]["P"] if match else "NA",match[0]["SIG_BONF"] if match else "NA",*summary]
    save(out/"outcome.tsv","Seed Structure Missing_Percent Effect Scale Method Fill_Seed Target_P Target_Bonf "+
         " ".join(aa.SUMMARY),[result])
    save(out/"fit_audit.tsv",aa.FIT_COLUMNS,attempts)
    save(out/"imputation.tsv",aa.MISSING_COLUMNS,[missing])
    save(out/"pairs.tsv",aa.PAIR_COLUMNS,rows)
    print("PASS",out.name,summary[-1],"attempts",len(attempts),"pairs",summary[5],
          "strict",summary[10],"target",result[7], "changed",missing[-2],flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--samples",type=int,default=192)
    p.add_argument("--markers",type=int,default=512)
    p.add_argument("--seed",type=int,default=2026)
    p.add_argument("--method",choices=["frequency","mode"],default="frequency")
    p.add_argument("--fill-seed",type=int,default=2026)
    p.add_argument("--missing",type=int,default=0)
    p.add_argument("--effect",type=float,default=1.7)
    p.add_argument("--scale",type=float,default=1.)
    p.add_argument("--structure",choices=["replicate","family","none"],default="replicate")
    p.add_argument("--max-iter",type=int,choices=[200,500,1000,2000],default=500)
    p.add_argument("--probe",action="store_true")
    exercise(p.parse_args())
