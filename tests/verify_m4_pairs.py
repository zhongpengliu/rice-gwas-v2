"""按 03E 代表位点重新构造条件模型，独立核对共同样本、可估计维数和 F 检验。"""
from pathlib import Path
from collections import Counter,defaultdict
import sys

import numpy as np
import pysam
from scipy.linalg import qr

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from verify_m4 import gls,read,cid
from common.settings import load_yaml


def independent(x):
    rank=np.linalg.matrix_rank(x)
    pivot=qr(x,pivoting=True,mode="economic")[2]
    return x[:,pivot[:rank]]


def check(project):
    cfg=load_yaml(project)
    root=project.parent
    assert str(root)==cfg["data_root"] and (root/"truth.npy").is_file()
    study=root/"studies"/cfg["study"]
    pa=root/"panels"/cfg["panel"]
    folder=lambda s:study/(s+"_"+cfg.get("runs",{}).get(s,cfg["run"]))
    f,d=folder("07F"),folder("06A")
    cov=read(d/"covariates.tsv")
    ids=[r["Sample_ID"] for r in cov]
    q=np.array([[float(v) for c,v in r.items() if c!="Sample_ID"] for r in cov])
    k=np.loadtxt(pa/"05C_r1/kinship.tsv")
    phen=read(d/"phenotypes.tsv")
    peaks={r["Rep_SNP"] for r in read(f/"candidate_pairs.tsv")}
    dosage={}
    with pysam.VariantFile(pa/"03E_r1/panel.vcf.gz") as panel:
        assert list(panel.header.samples)==ids
        for record in panel:
            if record.id in peaks:
                calls=[record.samples[s]["GT"] for s in ids]
                dosage[record.id]=np.array([np.nan if None in gt else sum(gt) for gt in calls])
    hap=defaultdict(dict)
    for row in read(f/"depth_diagnostics.tsv"):
        hap[cid(row)][row["Sample_ID"]]=row["Genotype_Group"]
    delta=[]
    outcomes=Counter()
    for r in read(f/"candidate_pairs.tsv"):
        t,region,gene=cid(r)
        marker=dosage[r["Rep_SNP"]]
        y=np.array([np.nan if v[t]=="NA" else float(v[t]) for v in phen])
        mode=r["Model"]
        groups=[np.array([hap[t,region,g][s] for s in ids]) for g in (gene,r["Other"])]
        keep=np.isfinite(y)
        if "peak" in mode:
            keep&=np.isfinite(marker)
        while True:
            before=keep.copy()
            for col in groups:
                eligible=[s for s,n in Counter(col[before]).items() if s.startswith("Hap_") and n>=5]
                keep&=np.isin(col,eligible)
            if np.array_equal(keep,before):
                break
        assert keep.sum()==int(r["N"])
        def onehot(col):
            labels=sorted(set(col[keep]))
            return np.column_stack([col[keep]==name for name in labels[1:]]).astype(float)
        a,b=map(onehot,groups)
        x=q[keep]
        if "other" in mode:
            x=np.column_stack((x,b))
        if mode in ("given_peak","extra_given_other_and_peak"):
            x=np.column_stack((x,marker[keep]))
        x=independent(x)
        rank=np.linalg.matrix_rank(np.column_stack((x,a)))-x.shape[1]
        if rank==0 or rank<a.shape[1] and not mode.startswith("extra_"):
            expect="NOT_ESTIMABLE" if rank==0 else "PARTIAL_ALIAS"
            assert r["P"]=="NA" and r["Status"]==expect and "peak" in mode
            if rank==0:
                assert a.shape[1]==1
                assert np.allclose(np.abs(np.corrcoef(marker[keep],a[:,0])[0,1]),1,atol=1e-13,rtol=0)
            else:
                assert rank==a.shape[1]-1
            outcomes[expect,rank,a.shape[1]]+=1
            continue
        if rank<a.shape[1]:
            residual=a-x@np.linalg.lstsq(x,a,rcond=None)[0]
            a=a[:,qr(residual,pivoting=True,mode="economic")[2][:rank]]
        assert r["Status"]=="OK" and int(r["DF"])==rank
        p=gls(y[keep],x,a,k[np.ix_(keep,keep)])
        np.testing.assert_allclose(float(r["P"]),p,atol=0,rtol=1e-8)
        delta.append(abs(float(r["P"])/p-1))
    print("PASS",root.name,project.stem,"conditional P checked",len(delta),"max relative error",max(delta),
          "isolated (status, rank increment, requested)",dict(outcomes))


if __name__=="__main__":
    for name in sys.argv[1:]:
        check(Path(name).resolve())
