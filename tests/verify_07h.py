"""07H 只读验收。参数为项目配置、可选模拟副本根目录和单步预览日志。
用 VCF、06 正式统计和固定区间独立计算，不调用 07H 的选择、定级或逐模型移除代码。
"""
from collections import Counter
from pathlib import Path
import json
import shlex
import sys

import numpy as np

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common.files import receive, records, unique
from common.plan import Plan
from common.post import post_sections
from common.settings import load_yaml, embedded
from verify_f131 import inputs, compressed, genotypes, read_models, ld, region_check, SINGLE, MULTI

ATOL=1e-12   # 仅用于独立浮点复算的 LD。支持门槛用未舍入值，计数和等级逐项完全相等。


def files(config,copy,preview):
    root,up,previous,b=inputs(config,copy)
    cfg=load_yaml(config)
    plan=Plan(dict(data_root=str(root),**{k:cfg[k] for k in ("reference","study","panel","run","runs")}))
    enabled,plan.qc=post_sections(cfg["post_gwas"],cfg["gwas"],["07H"])
    opts=plan.qc["07H"]
    folder=plan.folder("07H")
    issue=receive(root,folder,cfg["study"])
    assert enabled==["07H"] and opts==embedded(issue["report"])
    assert opts["Fusion_Rule"]==b["Fusion_Rule"]=="v1.3.1" and opts["strict_r2"]>=b["direct_r2"]
    models=[s for s in SINGLE+MULTI if s in up]
    assert opts["models"]==models
    parents=plan.parents("07H")
    assert set(parents)=={"03E","06A","07B",*models}
    assert set(issue)=={"tier","leave","report",*parents.values()}
    assert {p.name for p in folder.iterdir()}=={"tier_robustness.tsv","leave_one_model_out.tsv","inputs.tsv","report.md"}
    for step,alias in parents.items():
        assert issue[alias]==plan.folder(step)/"inputs.tsv"
        if step!="07B":
            assert issue[alias]==previous[alias]
    if preview:
        line,=[v for v in Path(preview).read_text().splitlines() if "07H_robustness.py " in v]
        args=shlex.split(line)
        assert json.loads(args[args.index("--settings")+1])==opts
        assert json.loads(args[args.index("--sources")+1])=={
            alias:str(Path(cfg["data_root"])/issue[alias].relative_to(root)) for alias in parents.values()}
        assert args[args.index("--reserved")-2:args.index("--reserved")]==[cfg["study"],plan.run["07H"]]
    return root,up,previous,b,issue,opts


def counts(steps,p,full,peff):
    single=set(steps).intersection(SINGLE)
    return (len(single),sum(p[s]<full for s in single),sum(p[s]<peff for s in single),len(steps)-len(single))


def level(area,direct,summary):
    _,a1,a2,b=direct
    if summary:
        return "NOT_GRADED","SUMMARY_ONLY"
    if a1*b>0:
        return "Tier 1","STRICT_AND_MULTI"
    if a1>=3:
        return "Tier 1","STRICT_SINGLE_ONLY"
    if area[1]>0:
        return "Tier 2","REGIONAL_A1"
    if a2*b>0:
        return "Tier 2","LINKED_A2_AND_MULTI"
    return "Tier 3","INSUFFICIENT_SUPPORT"


def members(x):
    return set() if x=="NA" else set(x.split(","))


def check_region(q,row,removed,peaks,p,calls,obs,full,peff,base,strict,models):
    for item in [row,*removed.values()]:
        assert all(item[col]==q[col] for col in ("Trait_ID","Region_ID","CHR","Start","End","Rep_SNP","Fusion_Rule"))
        assert item["Original_Tier"]==q["Evidence_Tier"]
    assert row["Rep_Priority"]==q["Rep_Priority"] and row["QC_Flag"]==q["QC_Flag"]=="PASS"
    assert float(row["Baseline_r2"])==base and float(row["Strict_r2"])==strict
    assert int(row["Panel_N"])==len(obs) and int(row["Observed_N"])==obs.sum()
    assert set(removed)==set(models)
    summary_mode=peff is None
    rep=calls[q["Rep_SNP"]]
    linked=set()
    for branch,threshold in (("Baseline",base),("Strict",strict),("Observed",base)):
        selected=set()
        for s,k in peaks.items():
            other=calls[k]
            if branch=="Observed":
                n,value=ld(rep[obs],other[obs])
                prefix="Observed"
            else:
                n,value=ld(rep,other)
                prefix="Panel"
            r=removed[s]
            assert r["Lead"]==k and int(r[prefix+"_Paired_N"])==n
            assert np.isclose(float(r[prefix+"_r2"]),value,atol=ATOL,rtol=0)
            # 这些模拟批次没有缺失的必要 LD。该分支有手算测试，不能用缺失替代零。
            assert int(r[("Linked" if branch=="Baseline" else branch+"_Linked")])==int(value>=threshold)
            if value>=threshold:
                selected.add(s)
        area=counts(peaks,p,full,peff or 0)
        direct=counts(selected,p,full,peff or 0)
        tier,reason=level(area,direct,summary_mode)
        assert row[branch+"_Tier"]==tier and row[branch+"_Reason"]==reason
        assert members(row[branch+"_Models"])==selected
        if branch=="Baseline":
            linked=selected
            assert tier==q["Evidence_Tier"] and reason==q["Tier_Reason"]
        else:
            assert row[branch+"_Changed"]==("NA" if summary_mode else str(int(tier!=q["Evidence_Tier"])))
    assert row["Observed_Status"]==("NOT_GRADED" if summary_mode else "OK")
    assert row["Observed_Missing_LD"]=="NA"
    dependent=set()
    for s,r in removed.items():
        assert r["Model_Status"]=="OK"
        if s not in peaks:
            assert r["Lead_Status"]=="NO_REGIONAL_HIT"
            assert all(r[k]=="NA" for k in ("Lead","Panel_r2","Observed_r2","Panel_Paired_N","Observed_Paired_N",
                                           "Linked","Strict_Linked","Observed_Linked"))
        if summary_mode:
            assert r["Without_Tier"]=="NOT_GRADED" and r["Changed"]=="NA" and r["Status"]=="NOT_GRADED"
            continue
        area=counts(set(peaks)-{s},p,full,peff)
        direct=counts(linked-{s},p,full,peff)
        keys="Remaining_A A1 A2 B Linked_A Linked_A1 Linked_A2 Linked_B".split()
        assert tuple(int(r[k]) for k in keys)==area+direct
        tier,reason=level(area,direct,False)
        assert r["Status"]==("OK" if s in peaks else "NO_REGIONAL_HIT")
        assert r["Without_Tier"]==tier and r["Without_Reason"]==reason and members(r["Without_Models"])==linked-{s}
        assert int(r["Changed"])==int(tier!=q["Evidence_Tier"])
        if tier!=q["Evidence_Tier"]:
            dependent.add(s)
    assert int(row["LOO_Tested"])==(0 if summary_mode else len(models))
    assert int(row["LOO_With_Hit"])==(0 if summary_mode else len(peaks))
    assert int(row["LOO_Changed"])==len(dependent) and members(row["Dependent_Models"])==dependent


def verify(config,copy=None,preview=None):
    root,up,previous,b,issue,opts=files(Path(config),copy,preview)
    calls,phenos=genotypes(root,up)
    traits={r["Trait_ID"]:r for r in records(up["06A"]["plan"]) if r["Use"]=="RUN"}
    alpha=embedded(up["06A"]["report"])["alpha"]
    full=alpha/len(calls)
    peff=alpha/int(next(records(up["05H"]["meff"]))["M_eff"]) if "05H" in up else None
    baseline=list(records(previous["regions"]))
    summaries=list(records(issue["tier"]))
    detail=list(records(issue["leave"]))
    keys=Counter((r["Trait_ID"],r["Region_ID"]) for r in baseline)
    assert all(n==1 for n in keys.values())
    assert keys==Counter((r["Trait_ID"],r["Region_ID"]) for r in summaries)
    assert Counter((r["Trait_ID"],r["Region_ID"],r["Model"]) for r in detail)==Counter(
        (*k,s) for k in keys for s in opts["models"])
    assert all(t in traits for t,k in keys)
    accepted=compressed(previous["hit_qc"])
    for t,design in traits.items():
        obs=np.array([r[t]!="NA" for r in phenos])
        raw,_,kept=read_models(up,t,alpha,full,len(calls))
        valid={}
        for (s,k),r in kept.items():
            if s not in opts["models"]:
                continue
            if all(min((x==0).sum(),(x==2).sum())>=b["min_hom"] for x in (calls[k],calls[k][obs])):
                valid[s,k]=r
        hits={(r["Step"],r["Variant_ID"]):r for r in accepted if r["Trait_ID"]==t}
        rows=unique((r for r in summaries if r["Trait_ID"]==t),"Region_ID")
        nleads=0
        for q in baseline:
            if q["Trait_ID"]!=t:
                continue
            rid=q["Region_ID"]
            nleads+=region_check(t,q,valid,raw,hits,calls,full,peff,float(design["Study_Threshold"]),b["direct_r2"])
            # 上一行已独立核对原始主峰、四档选点和区域级别。
            peaks=dict(v.split("=") for v in q["Model_Leads"].split(","))
            p={s:float(valid[s,k]["P"]) for s,k in peaks.items()}
            removed=unique((r for r in detail if r["Trait_ID"]==t and r["Region_ID"]==rid),"Model")
            check_region(q,rows[rid],removed,peaks,p,calls,obs,full,peff,b["direct_r2"],opts["strict_r2"],opts["models"])
        print(t,"N",int(obs.sum()),"regions",len(rows),"lead comparisons",nleads,"LOO",len(rows)*len(opts["models"]))
    print("PASS",issue["report"].parent.name,len(summaries),"regions",len(detail),"rows",
          dict(Counter(r["Status"] for r in detail)),"changed",sum(r["Changed"]=="1" for r in detail))


if __name__=="__main__":
    verify(*sys.argv[1:])
