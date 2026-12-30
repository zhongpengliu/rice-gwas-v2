"""从 03E VCF、04D 和 05 独立复算模拟结果。这里不导入 06 的实现。"""
from argparse import ArgumentParser
from pathlib import Path
import csv
import gzip
import math
import sys

import numpy as np
import pysam
from scipy.optimize import minimize_scalar
from scipy.stats import t

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import records,receive,unique
from common.settings import load_yaml


def rows(path):
    with gzip.open(path,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def assay(path):
    with pysam.VariantFile(str(path)) as source:
        ids = list(source.header.samples)
        meta,geno = [],[]
        for v in source:
            meta.append((v.id,v.pos,v.ref,v.alts[0]))
            geno.append(np.fromiter((-1 if None in pair else sum(pair)
                           for pair in (s["GT"] for s in v.samples.values())),np.int8,count=len(ids)))
    return ids,meta,np.array(geno)


def basis(k,observed,x,y):
    # 截距留在模型中，对表型非缺失的 K 取子矩阵。用特征分解单独求解 GLS。
    active = k[np.ix_(observed,observed)]
    ev,u = np.linalg.eigh(active)
    return ev,u.T,u.T@x[observed],u.T@y[observed]


def gls(ev,z,v,ratio):
    w = 1/(1+ratio*ev)
    a = z.T*w
    normal = a@z
    inv = np.linalg.inv(normal)
    b = inv@(a@v)
    residual = v-z@b
    rss = (residual*w)@residual
    df = len(v)-z.shape[1]
    loss = np.log1p(ratio*ev).sum()+np.linalg.slogdet(normal)[1]+df*math.log(rss/df)
    se = math.sqrt(inv[-1,-1]*rss/df)
    return b[-1],se,2*t.sf(abs(b[-1]/se),df),loss


def check_stats(table,idx,g,base,y,trait_p,study_p,profile=True):
    observed = np.isfinite(y)
    ev,u,ux,uy = base
    good = [r for r in table if r["Status"]=="OK"]
    best = min(good,key=lambda r:float(r["P"])) if good else None
    error = np.zeros(4)
    used = 0
    for r in table:
        if r["Status"]!="OK":
            assert r["Scope"]=="NONE"
            continue
        v = g[idx[r["Marker"]],observed].astype(float)
        miss = v<0
        assert miss.sum()==int(r["N_Missing"])
        v[miss] = v[~miss].mean()
        assert abs(float(r["ALT_Freq"])-v.mean()/2)<1e-10
        z = np.column_stack([ux,u@v])
        ratio = float(r["Lambda_REML"])
        beta,se,p,loss = gls(ev,z,uy,ratio)
        fit_gap = 0.
        if profile and (r is best or not used):
            # 重新求方差分量比的剖面最优值，另查两端边界，允许输出的七位数字舍入。
            objective = lambda log_r:gls(ev,z,uy,math.exp(log_r))[-1]
            opt = minimize_scalar(objective,method="bounded",bounds=(math.log(1e-5),math.log(1e5)))
            fit_gap = max(0.,loss-min(opt.fun,objective(math.log(1e-5)),objective(math.log(1e5))))
        assert p>0
        diff = [abs(float(r["Beta"])-beta),abs(float(r["SE"])-se),
                abs(math.log10(float(r["P"]))-math.log10(p)),fit_gap]
        error = np.maximum(error,diff)
        scaled = max(diff[0]/max(abs(beta),1.),diff[1]/max(abs(se),1.))
        assert scaled<2e-6 and diff[2]<.00025 and fit_gap<.0001,(r["Marker"],diff)
        scope = "STUDY" if p<=study_p else "TRAIT" if p<=trait_p else "NONE"
        assert r["Scope"]==scope
        used+=1
    return used,error


def verify(config):
    cfg = load_yaml(config)
    root = Path(cfg["data_root"])
    panel,study = cfg["panel"],cfg["study"]
    if not __debug__ or not (root/"truth.npy").is_file() and (panel,study)!=("Synthetic","Check"):
        raise ValueError("仅供模拟输入复算，必须启用断言")
    def folder(step):
        area = root/("studies" if step[:2] in ("04","06") else "panels")
        owner = study if area.name=="studies" else panel
        return area/owner/(step+"_"+cfg.get("runs",{}).get(step,cfg.get("run","r1")))
    a,b,c,e = [folder("06"+i) for i in "ABCE"]
    for f in (a,b,c):
        receive(root,f,study)
    opt = cfg["gwas"]
    detail = opt["design"]
    ids,meta,gt = assay(folder("03E")/"panel.vcf.gz")
    if (root/"truth.npy").exists():
        assert np.array_equal(gt,np.load(root/"truth.npy"))
    snps = {r[0]:i for i,r in enumerate(meta)}
    m,n = gt.shape
    assert len(snps)==m
    labels = unique(records(folder("04D")/"trait_status.tsv"),"Trait_ID")
    source = "traits.tsv" if detail["role"]=="PRIMARY" else "sensitivity.tsv"
    obs = unique(records(folder("04D")/source),"Sample_ID")
    family = [t for t,r in labels.items() if r["Role"]==detail["role"]]
    traits = [t for t in family if not detail["traits"] or t in detail["traits"]]
    plan = unique(records(a/"plan.tsv"),"Trait_ID")
    assert list(plan)==list(labels)
    assert all(r["Use"]!="RUN" for r in plan.values() if r["Role"]!=detail["role"])
    assert list(unique(records(a/"phenotypes.tsv"),"Sample_ID"))==ids
    assert list(unique(records(a/"covariates.tsv"),"Sample_ID"))==ids
    assert list(unique(records(folder("05C")/"kinship_ids.tsv"),"Sample_ID"))==ids
    pairs = unique(records(a/"samples.tsv"),"Sample_ID")
    assert set(pairs)==set(ids)|set(obs)
    assert [s for s,r in pairs.items() if r["Match"]=="BOTH"]==[s for s in ids if s in obs]
    pcs = unique(records(folder("05B")/"pcs.tsv"),"Sample_ID")
    x = np.array([[1.,*(float(pcs[s][f"PC{j+1}"]) for j in range(detail["pcs"]))] for s in ids])
    k = np.loadtxt(folder("05C")/"kinship.tsv")
    traits_p,study_p = detail["alpha"]/m,detail["alpha"]/(m*len(family))
    summary = unique(records(c/"summary.tsv"),"Trait_ID")
    hits = list(records(c/"hits.tsv"))
    total = local = 0
    error = np.zeros(4)
    verify_e = opt.get("conditional",{}).get("enabled",False)
    if verify_e:
        receive(root,e,study)
    tests = list(records(e/"conditional.tsv")) if verify_e else []
    print("CHECK",config.name,"material",n,"SNP",m,"family",len(family),flush=True)
    for trait in traits:
        y = np.array([float(obs[s][trait]) if s in obs and obs[s][trait]!="NA" else np.nan for s in ids])
        use = np.isfinite(y)
        z = plan[trait]
        assert z["Role"]==detail["role"] and int(z["N"])==use.sum()
        assert int(z["Family_N"])==len(family) and math.isclose(float(z["Study_Threshold"]),study_p)
        if use.sum()<detail["min_observed"]:
            assert z["Use"]=="HOLD"
            continue
        assert z["Use"]=="RUN"
        aligned = np.array([float(r[trait]) if r[trait]!="NA" else np.nan for r in records(a/"phenotypes.tsv")])
        np.testing.assert_array_equal(y,aligned)
        main = rows(b/"traits"/trait/"statistics.tsv.gz")
        assert len(main)==m and [r["Marker"] for r in main]==list(snps)
        for r,(_,pos,ref,alt),g in zip(main,meta,gt,strict=True):
            assert (int(r["Position"]),r["REF"],r["ALT"])==(pos,ref,alt)
            called = g[use & (g>=0)]
            freq = called.mean()/2 if len(called) else 0.
            if (use.sum()-len(called))/use.sum()>opt["scan"]["max_missing"]:
                assert r["Status"]=="MISSING"
            elif min(freq,1-freq)+1e-12<opt["scan"]["min_maf"]:
                assert r["Status"]=="MAF"
            elif np.ptp(called)==0:
                assert r["Status"]=="MONOMORPHIC"
            else:
                assert r["Status"] in ("OK","INVALID_STAT","COLLINEAR")
        base = basis(k,use,x,y)
        count,diff = check_stats(main,snps,gt,base,y,traits_p,study_p)
        error = np.maximum(error,diff)
        total+=count
        s = summary[trait]
        assert int(s["Valid"])==count
        assert int(s["Tested"])+int(s["Filtered"])==m
        assert float(s["Min_P"])==min(float(r["P"]) for r in main if r["Status"]=="OK")
        assert [r["Marker"] for r in hits if r["Trait_ID"]==trait]==[r["Marker"] for r in main if r["Scope"]!="NONE"]
        assert int(s["Study_Hits"])==sum(r["Scope"]=="STUDY" for r in main)
        assert (c/"figures"/(trait+".pdf")).read_bytes().startswith(b"%PDF")
        if trait in ("Dual","Reverse","Check") and s["Best_Marker"] in snps:
            i = -5 if trait=="Reverse" else 3
            lead = snps[s["Best_Marker"]]
            if main[i]["Status"]=="OK":
                assert np.array_equal(gt[i],gt[lead]) and float(main[lead]["Beta"])*(-1 if i<0 else 1)>0
        for result in tests:
            if result["Trait_ID"]!=trait:
                continue
            if result["Status"]=="NO_INDEPENDENT_MARKER":
                assert int(result["Tested"])==0 and int(result["Nearby"])==int(result["Collinear"])+int(result["Quality_Excluded"])
                continue
            lead = gt[snps[result["Lead"]]].astype(float)
            lead[lead<0] = lead[use & (lead>=0)].mean()
            ev,u,ux,uy = base
            local_x = (ev,u,np.column_stack([ux,u@lead[use]]),uy)
            conditional = rows(e/"traits"/trait/result["Region"]/"statistics.tsv.gz")
            assert result["Lead"] not in {r["Marker"] for r in conditional}
            assert all(int(result["Left"])<=int(r["Position"])<=int(result["Right"]) for r in conditional)
            num,change = check_stats(conditional,snps,gt,local_x,y,traits_p,study_p)
            error = np.maximum(error,change)
            assert num==int(result["Valid"])
            local+=num
    print("PASS",config.name,"main",total,"conditional",local,
          "absolute beta SE log10P REML",*error,flush=True)
    # 两套 EMMAX 独立判断样本和位点，各用自身的 K 复算，没有 GEMMA 先决筛选。
    for step,key in (("06D","emmax"),("06L","emmax_k")):
        if opt.get(key,{}).get("enabled",False):
            from verify_emmax_models import Simulation, verify as verify_emmax
            verify_emmax(Simulation(config),step)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("config",type=Path,nargs="+")
    for file in parser.parse_args().config:
        verify(file)
