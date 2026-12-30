"""07H 固定区间复核。基线独立选一次代表，其余对照只改直接门槛、样本或设置。"""
from collections import defaultdict
from typing import NamedTuple

from region_logic import counts, decision, r2


class Evaluation(NamedTuple):
    tier: str
    initial: str
    regional: tuple
    direct: tuple
    models: str
    reason: str


def assess(hits,ld,cutoff,bonf,peff,qc,omit=None):
    """区域计全部合格命中，直接证据只计主峰。去除某设置时删除它的全部命中。"""
    keep = [h for h in hits if h["step"]!=omit and h.get("qc","PASS")=="PASS"]
    peaks = [h for h in keep if h["lead"]]
    linked = [h for h in peaks if ld[h["step"]] is not None and ld[h["step"]]>=cutoff]
    regional = counts(keep,bonf,peff)
    direct = counts(linked,bonf,peff)
    names = ",".join(sorted(h["step"] for h in linked)) or "NA"
    if peff is None or qc=="REVIEW_MISSING_LD" or any(ld[h["step"]] is None for h in peaks):
        initial = final = "NOT_GRADED"
        reason = "SUMMARY_ONLY" if peff is None else "MISSING_REQUIRED_LD"
    elif qc!="PASS":
        initial = final = "Tier 3"
        reason = qc
    else:
        initial = decision(regional,regional)[0]
        final,reason = decision(regional,direct)
    return Evaluation(final,initial,regional,direct,names,reason)


def paired(rep,marker,calls,obs):
    x,y = calls[rep],calls[marker]
    return r2(x,y),r2(x[obs],y[obs])


def text(value):
    return "NA" if value is None else str(value)


def flag(value,threshold):
    return "NA" if value is None else int(value>=threshold)


def verify_fields(row,expected,where):
    for name,value in expected.items():
        if row[name]!=text(value):
            raise ValueError(f"{where} 的 {name} 与 07B 不符，原值 {row[name]}，复算 {text(value)}")


def model_peaks(hits):
    """不使用 07B 的主峰标记确定候选。按模型各自取最小 P。"""
    peaks = {}
    for h in sorted(hits,key=lambda h:(h["p"],h["pos"],h["key"])):
        peaks.setdefault(h["step"],h)
    return peaks


def reproduce_rep(q,peaks,calls,base,bonf,peff):
    """按变异合并不同提名；独立重算各候选的局部证据和完整性，不调用 07B 选点。"""
    by_key = defaultdict(list)
    for h in peaks.values():
        by_key[h["key"]].append(h)
    ranks = {}
    for key,nominations in by_key.items():
        support,paired_n,missing = [],[],[]
        for other in sorted(by_key):
            if by_key[other][0]["qc"]!="PASS":
                continue
            n,v = r2(calls[key],calls[other])
            paired_n.append(f"{other}={n}")
            if v is None:
                reason = "NO_COMMON_CALL" if n==0 else "ZERO_VARIANCE"
                missing.append(f"{other}={reason}")
            elif v>=base:
                support.extend(by_key[other])
        a,a1,a2,b = counts(support,bonf,peff)
        if missing:
            priority = 4
        elif a1>=3 or (a1>=1 and b>=1):
            priority = 1
        elif a1>=1 or (a2 is not None and a2>=1 and b>=1):
            priority = 2
        else:
            priority = 3
        for h in nominations:
            verify_fields(h["original"],dict(Rep_Priority=priority,Direct_Count=len(support),
                Exact_N=len(nominations),Candidate_A=a,Candidate_A1=a1,Candidate_A2=a2,Candidate_B=b,
                Candidate_Paired_N=",".join(paired_n) or "NA",Candidate_Missing_LD=",".join(missing) or "NA"),
                f"{q['Trait_ID']} {q['Region_ID']} 候选 {h['step']} {key}")
        p,s = min((h["p"],h["step"]) for h in nominations)
        gemma = any(h["step"]=="06B" for h in nominations)
        ranks[key] = (priority,-len(support),-len(nominations),not gemma,p,nominations[0]["pos"],key,s)
    rep = min(ranks,key=ranks.get)
    verify_fields(q,dict(Rep_SNP=rep,Rep_Priority=ranks[rep][0],Rep_BP=by_key[rep][0]["pos"]),
                  f"{q['Trait_ID']} {q['Region_ID']} 代表位点")
    return rep


def cross_status(q,anchors,rows,calls,obs,threshold):
    """以其他染色体上的严格 A1 区间为正式参照，原始 QC 不因移除或调高直接门槛而重选。"""
    rep = q["Rep_SNP"]
    if set(rows)!=(anchors or {"NA"}):
        raise ValueError(f"{q['Trait_ID']} {q['Region_ID']} 跨染色体参照不完整")
    flags = []
    for k,row in rows.items():
        if k=="NA":
            verify_fields(row,dict(Rep_SNP=rep,Status="LD_NOT_TESTED",Observed_Status="LD_NOT_TESTED",
                              Panel_N="NA",Panel_r2="NA",Observed_N="NA",Observed_r2="NA"),"跨染色体无参照")
            continue
        (n,x),(m,y) = paired(rep,k,calls,obs)
        def classify(v):
            if v is None:
                return "LD_PARTIAL_MISSING"
            return "WARN_INTERCHR_LD" if v>=threshold else "PASS"
        verify_fields(row,dict(Rep_SNP=rep,Anchor_CHR=k.split(":")[0],Panel_N=n,Panel_r2=x,
                          Observed_N=m,Observed_r2=y,Status=classify(x),Observed_Status=classify(y)),
                      f"{q['Trait_ID']} {rep} 与 {k} 跨染色体 LD")
        flags.append(classify(x))
    if not flags:
        return "LD_NOT_TESTED"
    return next((s for s in ("LD_PARTIAL_MISSING","WARN_INTERCHR_LD") if s in flags),"PASS")


def reproduce_baseline(q,hits,peaks,pairs,calls,obs,base,bonf,peff,inter):
    """核查原始 QC、主峰和分级。所有不一致先报错，绝不用新值替换旧值。"""
    rep = q["Rep_SNP"]
    label = f"{q['Trait_ID']} {q['Region_ID']}"
    full = {s:v[0][1] for s,v in pairs.items()}
    for h in hits:
        s = h["step"]
        is_lead = peaks[s] is h and h["qc"]=="PASS"
        v = full[s] if is_lead else None
        verify_fields(h["original"],dict(Model_Lead=int(is_lead),Direct_r2=v,Direct_Support=flag(v,base)),
                      f"{label} {s} {h['key']} 主峰")
    qc = next(h["qc"] for h in peaks.values() if h["key"]==rep)
    if inter=="WARN_INTERCHR_LD":
        qc = inter
    if q["Rep_Priority"]=="4" or inter=="LD_PARTIAL_MISSING" or "REVIEW_MISSING_LD" in q["Signal_Status"]:
        qc = "REVIEW_MISSING_LD"
    original = assess(hits,full,base,bonf,peff,qc)
    names = ",".join(f"{s}={h['key']}" for s,h in sorted(peaks.items()))
    x = calls[rep]
    verify_fields(q,dict(Model_Leads=names,Linked_Models=original.models,InterChr_LD_Status=inter,
                  Minor_Hom=min((x==0).sum(),(x==2).sum()),Missing=(x<0).mean(),
                  Minor_Hom_Pheno=min((x[obs]==0).sum(),(x[obs]==2).sum()),Missing_Pheno=(x[obs]<0).mean(),
                  QC_Flag=qc,Evidence_Tier=original.tier,Regional_Tier=original.initial,Tier_Reason=original.reason),
                  label+" 基线")
    for prefix,values in (("",original.regional),("Linked_",original.direct)):
        verify_fields(q,{prefix+k:v for k,v in zip(("A","A1","A2","B"),values,strict=True)},label+" 模型计数")
    return original
