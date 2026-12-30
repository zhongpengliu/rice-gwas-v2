"""只读模拟验收。用 03E VCF 重建 K，用 04D 表型按位点复算 GLS，无需主扫描产物。"""
from pathlib import Path
import math
import sys

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE)]
from common.files import records, receive, unique
from verify_06 import basis, check_stats, rows
from verify_emmax_models import Simulation


def kin(g):
    # 直接保留待用染色体或样本重建 K，不使用生产代码的分块求和和减法。
    count = (g>=0).sum(axis=1,keepdims=True)
    mu = np.maximum(g,0).sum(axis=1,keepdims=True)/np.maximum(count,1)
    x = np.where(g<0,mu,g)
    x = x[np.ptp(x,axis=1)>0]
    z = (x-x.mean(axis=1,keepdims=True))/x.std(axis=1,keepdims=True)
    return z.T@z/len(z),len(z)


def eigencheck(g,v):
    # PLINK 对每对材料按共同可用的位点计算，允许特征向量符号翻转。
    called = (g>=0).astype(float)
    p = np.maximum(g,0).sum(axis=1,keepdims=True)/(2*called.sum(axis=1,keepdims=True))
    z = (g-2*p)*called/np.sqrt(2*p*(1-p))
    k = (z.T@z)/(called.T@called)
    top = np.linalg.eigvalsh(k)[::-1][:v.shape[1]]
    err = np.linalg.norm(k@v-v*top,axis=0)/np.maximum(top,1)
    assert np.max(err)<1e-5,err
    np.testing.assert_allclose(v.T@v,np.eye(v.shape[1]),atol=1e-5)


def audit(s,stat,hits,meta):
    assert int(s["Panel_SNPs"])==len(stat)==len(meta)
    for r,(key,pos,ref,alt) in zip(stat,meta,strict=True):
        assert (r["Variant_ID"],int(r["POS"]),r["REF"],r["ALT"])==(key,pos,ref,alt)
        assert r["Marker"]==key and r["N"]==s["N"] and r["Trait_ID"]==s["Trait_ID"]
    valid = [r for r in stat if r["Status"]=="OK"]
    bad = sum(r["Status"]=="INVALID_STAT" for r in stat)
    match = [r for r in valid if r["Scope"]!="NONE"]
    expected = dict(Valid=len(valid),Invalid=bad,Tested=len(valid)+bad,Excluded=len(stat)-len(valid)-bad,
                    Trait_Hits=len(match),Study_Hits=sum(r["Scope"]=="STUDY" for r in valid))
    for key,value in expected.items():
        assert int(s[key])==value,(key,s,value)
    for a,b in zip(match,hits,strict=True):
        assert all(a[k]==v for k,v in b.items() if k!="Analysis")
    if valid:
        best = min(valid,key=lambda r:float(r["P"]))
        assert best["Marker"]==s["Best_Marker"] and float(best["P"])==float(s["Min_P"])
        gc = np.median(chi2.isf([float(r["P"]) for r in valid],1))/chi2.isf(.5,1)
        assert math.isclose(gc,float(s["Lambda_GC"]),abs_tol=1e-10)


def verify(sim,step):
    g,ids,y = sim.gt,sim.ids,sim.traits
    m = len(g)
    idx = {r[0]:i for i,r in enumerate(sim.meta)}
    assert len(idx)==m
    opt = sim.options
    detail = opt["design"]
    pc = detail["pcs"]
    family = sum(r["Role"]==detail["role"] for r in records(sim.folder("04D")/"trait_status.tsv"))
    trait_p = detail["alpha"]/m
    study_p = trait_p/family
    out = sim.folder(step)
    receive(sim.root,out,sim.cfg["study"])
    ss = list(records(out/"summary.tsv"))
    hits = list(records(out/"hits.tsv"))
    cases = {(r["Trait_ID"],r["Analysis"]) for r in ss}
    assert len(ss)==len(cases) and {r["Trait_ID"] for r in ss}==set(y)
    assert all((h["Trait_ID"],h["Analysis"]) in cases for h in hits)
    assert len(hits)==sum(int(r["Trait_Hits"]) for r in ss if r["Trait_Hits"]!="NA")
    for s in ss:
        if s["Status"] not in ("OK","NO_VALID_TEST"):
            assert s["Tested"]==s["Valid"]==s["Min_P"]=="NA"
    total,err = 0,np.zeros(4)
    def linear(t,stat,gen,phen,cov,k):
        nonlocal total,err
        terms = basis(k,np.isfinite(phen),cov,phen)
        used,gap = check_stats(stat,idx,gen,terms,phen,trait_p,study_p)
        err = np.maximum(err,gap)
        total += used
    def check(s,stat):
        selected = [h for h in hits if h["Trait_ID"]==s["Trait_ID"] and h["Analysis"]==s["Analysis"]]
        audit(s,stat,selected,sim.meta)

    if step=="06F":
        chrom = np.array([key.split(":")[0] for key in idx])
        chrs = list(dict.fromkeys(chrom))
        assert len(ss)==len(y)
        report = list(records(out/"chromosomes.tsv"))
        if len(chrs)==1:
            assert all(s["Status"]=="NO_OTHER_CHROMOSOME" for s in ss)
        else:
            assert list(unique(records(out/"kinship/ids.tsv"),"Sample_ID"))==ids
            active = {s["Trait_ID"]:[] for s in ss if s["Status"] in ("OK","NO_VALID_TEST")}
            for c in chrs:
                kc,count = kin(g[chrom!=c])
                np.testing.assert_allclose(kc,np.loadtxt(out/"kinship"/(c+".tsv")),atol=1e-10,rtol=1e-10)
                for t in active:
                    stat = rows(out/"traits"/t/c/"statistics.tsv.gz")
                    [row] = [v for v in report if v["Trait_ID"]==t and v["Chrom_ID"]==c]
                    assert int(row["Kinship_SNPs"])==count and int(row["Target_SNPs"])==len(stat)==np.sum(chrom==c)
                    assert all(z["Chrom_ID"]==c for z in stat)
                    assert int(row["Valid"])==sum(z["Status"]=="OK" for z in stat)
                    linear(t,stat,g,y[t],sim.x,kc)
                    active[t].extend(stat)
            for s in ss:
                if s["Trait_ID"] in active:
                    check(s,active[s["Trait_ID"]])
    elif step=="06G":
        source = unique(records(sim.folder("02B")/"samples.tsv"),"Sample_ID")
        members = unique(records(out/"membership.tsv"),"Sample_ID")
        assert list(members)==ids
        groups = unique(records(out/"groups.tsv"),"Group_ID")
        for sid,r in members.items():
            label = source[sid]["Subspecies"].strip()
            if label.upper() in ("","NA","N/A","UNKNOWN",".") or source[sid]["Metadata_Status"]!="PRESENT":
                assert r["Status"]=="UNLABELLED" and r["Group_ID"]=="NA"
            else:
                assert groups[r["Group_ID"]]["Subspecies"]==r["Subspecies"]==label
        if not groups:
            assert all(r["Status"]=="NO_LABELS" for r in ss)
        if len(groups)==1:
            assert all(r["Status"]=="SINGLE_GROUP" for r in ss)
        assert len(ss)==max(1,len(groups))*len(y)
        ng = opt["groups"]["pcs"]
        min_n = max(detail["min_observed"],opt["groups"]["min_samples"])
        for group,item in groups.items():
            section = out/"groups"/group
            subset = [s for s,r in members.items() if r["Group_ID"]==group]
            assert len(subset)==int(item["Panel_N"])
            mask = np.array([members[s]["Group_ID"]==group for s in ids])
            per = [r for r in ss if r["Analysis"]==group]
            assert {r["Trait_ID"] for r in per}==set(y)
            for r in per:
                n = int(np.isfinite(y[r["Trait_ID"]][mask]).sum())
                assert int(r["N"])==n
                if n<min_n and len(groups)>1:
                    assert r["Status"]=="TOO_FEW_OBSERVATIONS"
            if not (section/"kinship.tsv").exists():
                assert item["Status"] in ("SINGLE_GROUP","TOO_FEW_OBSERVATIONS","PC_UNAVAILABLE","NO_POLYMORPHIC_MARKER")
                continue
            subset_g = g[:,mask]
            kg,count = kin(subset_g)
            assert int(item["Kinship_SNPs"])==count
            np.testing.assert_allclose(kg,np.loadtxt(section/"kinship.tsv"),atol=1e-10,rtol=1e-10)
            cov = unique(records(section/"covariates.tsv"),"Sample_ID")
            assert list(cov)==subset
            xg = np.array([[float(v) for a,v in r.items() if a!="Sample_ID"] for r in cov.values()])
            assert xg.shape==(len(subset),ng+1) and np.all(xg[:,0]==1)
            if ng:
                take = [idx[key] for key in (section/"pca_markers.txt").read_text().splitlines()]
                assert len(set(take))==len(take)==int(item["PCA_SNPs"])
                eigencheck(subset_g[take],xg[:,1:])
            for r in per:
                t = r["Trait_ID"]
                path = section/"traits"/t/"statistics.tsv.gz"
                if r["Status"] not in ("OK","NO_VALID_TEST"):
                    assert not path.exists()
                    continue
                stat = rows(path)
                linear(t,stat,subset_g,y[t][mask],xg,kg)
                check(r,stat)
    else:
        pcs = unique(records(sim.folder("05B")/"pcs.tsv"),"Sample_ID")
        assert list(pcs)==ids
        x = np.array([[1.,*(float(r[f"PC{i}"]) for i in range(1,len(r)))] for r in pcs.values()])
        k = sim.kinship("05C")
        np.testing.assert_allclose(k,kin(g)[0],atol=1e-6,rtol=1e-6)
        counts = set(opt["pcs"]["counts"])|{pc}
        assert len(ss)==len(counts)*len(y)
        for s in ss:
            t,c = s["Trait_ID"],int(s["PCs"])
            assert c in counts and s["Analysis"]==f"PC{c}" and int(s["N"])==np.isfinite(y[t]).sum()
            path = out/"traits"/t/s["Analysis"]/"statistics.tsv.gz"
            if c>=x.shape[1]:
                assert not path.exists() and s["Status"]=="PC_UNAVAILABLE"
            elif c==pc:
                assert s["Status"]=="BASELINE" and not path.exists()
            elif s["Status"] in ("OK","NO_VALID_TEST"):
                stat = rows(path)
                linear(t,stat,g,y[t],x[:,:c+1],k)
                check(s,stat)
            else:
                assert not path.exists()
    print("PASS",step,"valid",total,"GLS(beta SE logP REML)",*err,flush=True)


if __name__=="__main__":
    sim = Simulation(Path(sys.argv[1]))
    for step in sys.argv[2:] or ("06F","06G","06J"):
        assert step in ("06F","06G","06J")
        verify(sim,step)
