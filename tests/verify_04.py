"""独立验收 simulate_04 的两个已知模拟研究。不调用分析脚本或提交任务。"""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import records, receive, unique


def reference_models(y):
    """用完整虚拟变量设计矩阵核对 BLUE 和 SE，按独立的剖面似然核对 BLUP。"""
    i,j = np.nonzero(np.isfinite(y))
    obs = y[i,j]
    n,k = y.shape
    lines,env = np.eye(n)[i],np.eye(k)[j]
    x = np.column_stack([lines,env[:,1:]])
    target = np.column_stack([np.eye(n),np.ones((n,k-1))/k])
    factor = cho_factor(x.T@x)
    coef = cho_solve(factor,x.T@obs)
    mse = np.sum((obs-x@coef)**2)/(len(obs)-x.shape[1])
    se = np.sqrt(np.sum(target*cho_solve(factor,target.T).T,axis=1)*mse)
    # REML 的协方差块为 I + ratio * 11'。逐材料累积信息，不使用 R 返回的方差。
    seen = np.isfinite(y).astype(float)
    total = np.nansum(y,axis=1)
    times = seen.sum(axis=1)
    def reml(log_ratio, result=False):
        ratio = np.exp(log_ratio)
        weight = ratio/(1+times*ratio)
        g = np.diag(seen.sum(axis=0))-seen.T@(weight[:,None]*seen)
        b = np.nansum(y,axis=0) - seen.T@(weight*total)
        mu = np.linalg.solve(g,b)
        if result:
            return mu.mean() + weight*(total-seen@mu)
        residual = obs - mu[j]
        quad = residual@residual-np.sum(weight*np.bincount(i,weights=residual)**2)
        return (np.log1p(times*ratio).sum()+np.linalg.slogdet(g)[1]+(len(i)-k)*np.log(quad/(len(i)-k)))
    fit = minimize_scalar(reml,bounds=(-10,17),method="bounded",options={"xatol":1e-8})
    assert fit.success and -9 < fit.x < 16
    return target@coef,se,reml(fit.x,True)


def verify(root,linked,run):
    name = "Check" if linked else "Other"
    home = root/"studies"/name
    a,b,c,d = [home/f"04{s}_{run}" for s in "ABCD"]
    for folder in a,b,c,d:
        receive(root,folder,name)
    matrix = unique(records(home/"input.tsv"),"Material")
    ids = list(matrix)
    cleaned = unique(records(a/"clean.tsv"),"Sample_ID")
    columns = unique(records(b/"columns.tsv"),"Source_Column")
    assert list(cleaned)==ids and "001" in ids and "NA" in ids
    assert linked or all(k in ids for k in ("1","7","007"))
    assert list(columns)==list(matrix[ids[0]])[2:]
    count = 0
    for s in ids:
        for col in columns:
            old = matrix[s][col]
            bad = old in ("","NA","#N/A","1NA8","3NA4") or (col=="limit" and not 0<=int(old)<=3)
            assert cleaned[s][col]==("NA" if bad else old),(s,col)
            count += 1
    diag = {r["Reason"] for r in records(b/"review.tsv")}
    assert {"FIXED_OFFSET","RATIO_MISMATCH","COPIED_SERIAL","POSSIBLE_RECIPROCAL","MAD_OUTLIER"}<=diag
    assert (columns["Original"]["Group_R2"]!="NA")==linked
    assert (b/"distribution.pdf").read_bytes().startswith(b"%PDF")
    status = unique(records(d/"trait_status.tsv"),"Trait_ID")
    active = unique(records(d/"traits.tsv"),"Sample_ID")
    support = unique(records(d/"sensitivity.tsv"),"Sample_ID")
    assert list(active)==list(support)==ids
    assert set(active[ids[0]])=={"Sample_ID","Raw","Height","Outlier","Prepared"}
    assert set(support[ids[0]])=={"Sample_ID","Height_BLUP","Height_std"}
    for key,reason in {"Offset":"FIXED_OFFSET","Constant":"NO_VARIATION","Ratio":"RATIO_MISMATCH",
             "Serial":"COPIED_SERIAL","Area":"POSSIBLE_RECIPROCAL","Sparse":"MISSING",
             "Singular":"SINGULAR","Ordinal":"TYPE_REVIEW","Empty":"NO_VARIATION"}.items():
        item = status[key]
        assert item["Role"]=="REVIEW_ONLY" and reason in item["Reason"],item
    for s in ids:
        assert active[s]["Raw"]==cleaned[s]["Original"]
        assert active[s]["Prepared"]==cleaned[s]["Prepared"]
        assert active[s]["Outlier"]==cleaned[s]["Odd"]
    fam = set()
    if linked:
        fam = {r.split()[1] for r in (root/"panels/Synthetic/03E_r1/panel.fam").read_text().splitlines()}
    for data in active,support:
        for key in set(data[ids[0]])-{"Sample_ID"}:
            valid = {s for s in ids if data[s][key]!="NA"}
            assert int(status[key]["Valid"])==len(valid)
            assert status[key]["Paired_N"]==(str(len(valid & fam)) if linked else "NA")
    y = np.array([[np.nan if matrix[s][k]=="NA" else float(matrix[s][k])
                  for k in ("测量甲","site B","trait.3")] for s in ids])
    observed = np.isfinite(y).any(axis=1)
    keep = [s for s,m in zip(ids,observed) if m]
    omit = set(ids)-set(keep)
    assert omit=={ids[0]}
    assert active[ids[0]]["Height"]==support[ids[0]]["Height_BLUP"]=="NA"
    y = y[observed]
    blue,se,blup = reference_models(y)
    standard = reference_models((y-np.nanmean(y,axis=0))/np.nanstd(y,axis=0,ddof=1))[0]
    estimated_se = {r["Sample_ID"]:r["SE"] for r in records(c/"estimates.tsv") if r["Trait_ID"]=="Height"}
    print("PASS",name,"samples",len(ids),"columns",len(columns),"cells",count,"FAM",len(fam),
          "primary",len(active[ids[0]])-1,"sensitivity",len(support[ids[0]])-1,"status",len(status))
    checks = [("BLUE",blue,[active[s]["Height"] for s in keep],1e-9),
              ("SE",se,[estimated_se[s] for s in keep],1e-9),
              ("zBLUE",standard,[support[s]["Height_std"] for s in keep],1e-9),
              ("BLUP",blup,[support[s]["Height_BLUP"] for s in keep],1e-4)]
    for label,expected,actual,tol in checks:
        error = np.max(np.abs(expected-np.array(actual,dtype=float)))
        print(label,"observations",len(keep),"max_abs_error",error,"tolerance",tol)
        assert error<=tol,(label,error)
    print("PASS Independent 04A-D",name,run)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("请启用断言")
    p = ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["linked","independent"])
    p.add_argument("root",type=Path)
    p.add_argument("--run",default="r1")
    args = p.parse_args()
    verify(args.root,args.mode=="linked",args.run)
