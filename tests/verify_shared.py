"""从 simulate_05 产生的原始模拟真值核对 05F–J。只验指定模拟目录，不创建任何交付。"""
from argparse import ArgumentParser
from pathlib import Path
import sys
import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import records, receive
from common.settings import load_yaml
from verify_05 import decode


def verify(project, steps):
    cfg = load_yaml(project)
    root = Path(cfg["data_root"])
    panel = root/"panels"/cfg["panel"]
    truth = np.load(root/"truth.npy",allow_pickle=False,mmap_mode="r")
    m,n = truth.shape
    source = panel/"03E_r1"
    with (panel/"input.vcf").open() as f:
        columns = next(line for line in f if line.startswith("#CHROM")).split()[9:]
        rows = {}
        for idx,line in enumerate(f):
            chrom,pos,_,ref,alt,*_ = line.split(None,5)
            key = f"{int(chrom.split('_')[-1])}:{pos}:{ref}:{alt}"
            if key in rows:
                raise ValueError("重复模拟位点")
            rows[key] = idx
    assert len(rows)==m and len(columns)==n
    assert np.array_equal(decode(source/"panel.bed", n),truth)
    print("Truth",cfg["panel"],"N",n,"M",m)
    for step in steps:
        run = cfg.get("runs",{}).get(step,cfg["run"])
        path = panel/f"{step}_{run}"
        receive(root,path,cfg["panel"])
        if step in ("05F","05G"):
            stem = "hd" if step=="05F" else "sparse30k"
            with (path/(stem+".bim")).open() as bim:
                idx = [rows[line.split()[1]] for line in bim]
            assert idx==sorted(set(idx)) and idx
            assert [s.split()[1] for s in (path/(stem+".fam")).read_text().splitlines()]==columns
            assert np.array_equal(truth[idx],decode(path/(stem+".bed"),n))
            if step=="05G":
                assert len(idx)<=cfg["population_structure"]["sparse_panel"]["max_snps"]
            print(step, "truth cells", n*len(idx), "errors 0")
        elif step=="05H":
            counts, = records(path/"meff.tsv")
            assert int(counts["M_full"])==m and 0<int(counts["M_eff"])<=m
            print(step, "M_eff", counts["M_eff"])
        else:
            assert [r["Sample_ID"] for r in records(path/"kinship_ids.tsv")]==columns
            if step=="05I":
                # 直接逐位点计数，独立复算整个 K，和正式实现的分块读取区分开。
                x=truth.astype(float)
                for j,row in enumerate(truth):
                    observed=row[row!=-1]
                    assert observed.size
                    mode=max(range(3),key=lambda i: int((observed==i).sum()))
                    x[j,row==-1]=mode
                delivered=np.fromfile(path/"mvp.geno.bin",dtype=np.int8).reshape(n,m).T
                assert np.array_equal(delivered,x)
                p=x.mean(axis=1)/2
                z=x-2*p[:,None]
                expected=z.T@z/(2*(p@(1-p)))
                k,limit="vanraden_k.tsv",1e-7
            else:
                with (path/"emmax.tped").open() as tped:
                    for row,marker,line in zip(truth,rows,tped,strict=True):
                        h=line.split()
                        assert marker==h[1]
                        pairs=np.array(h[4:],int).reshape(n,2)
                        assert np.isin(pairs,[0,1,2]).all()
                        assert np.array_equal(row==-1,(pairs==0).any(axis=1))
                        assert np.array_equal(row,np.where((pairs==0).all(axis=1),-1,(pairs==1).sum(axis=1)))
                x=truth.astype(float)
                x[x<0]=np.nan
                p=np.nanmean(x,axis=1)/2
                z=np.nan_to_num((x-2*p[:,None])/np.sqrt(4*p*(1-p))[:,None])
                expected=z.T@z/m
                k,limit="kinship_bn.tsv",1e-8
            actual=np.loadtxt(path/k)
            assert actual.shape==(n,n)
            error=np.max(np.abs(actual-expected))
            assert error<=limit
            print(step, "truth cells", n*m, "K entries",n*n,"max error",error,"limit",limit)
    print("PASS",project,steps)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("模拟验收需开启断言")
    p=ArgumentParser(description=__doc__)
    p.add_argument("project",type=Path)
    p.add_argument("steps",choices=["05F","05G","05H","05I","05J"],nargs="+")
    args=p.parse_args()
    verify(args.project,args.steps)
