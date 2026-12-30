"""07I 以 03E 的 ALT 剂量作亚群比较与描述性评分。方向只来自 04D。"""
from collections import defaultdict
from itertools import combinations
from math import ceil
import numpy as np
from scipy.stats import linregress

NA="NA"


def groups(ids,meta,ancestry=None):
    """同一张比较表只使用一种分组。缺个别标签时不混用祖源簇。"""
    raw=[meta[s]["Subspecies"].strip() for s in ids]
    labels=[None if x.upper() in ("","NA","UNASSIGNED","UNKNOWN",".") else x for x in raw]
    if any(labels):
        return "Subspecies",labels
    if ancestry is None:
        return "NO_GROUPS",labels
    if set(ancestry)!=set(ids):
        raise ValueError("05D 材料编号与正式面板不同")
    return "Ancestry",[x if x not in ("MIXED","UNASSIGNED","K1","NA","") else None
                       for x in (ancestry[s]["Ancestry"] for s in ids)]


def frequencies(regions,calls,source,labels,minimum):
    """按位点重新计数。每个合格组对一行，未达到标准的组在计数表中说明。"""
    membership=defaultdict(list)
    for i,g in enumerate(labels):
        if g is not None:
            membership[g].append(i)
    comparisons,groups_seen=[],[]
    for r in regions:
        x=calls[r["Rep_SNP"]]
        usable={}
        info={k:r[k] for k in ("Trait_ID","Region_ID","Rep_SNP")}
        info.update(Group_Source=source,ALT=r["Rep_SNP"].split(":")[3])
        for name in sorted(membership):
            g=x[membership[name]]
            called=g[g>=0]
            n=len(called)
            p=float(called.mean())/2 if n else NA
            groups_seen.append(dict(**info,Group=name,Group_N=len(g),Called_N=n,Freq_ALT=p,
                                    Status="OK" if n>=minimum else "TOO_FEW_CALLS"))
            if n>=minimum:
                usable[name]=(n,p)
        for a,b in combinations(usable,2):
            na,pa=usable[a]
            nb,pb=usable[b]
            # 两组等权的 Wright 分化描述量。两组固定在同一等位基因时没有分母。
            den=(pa+pb)*(2-pa-pb)
            comparisons.append(dict(**info,Group_A=a,Group_B=b,Called_A=na,Called_B=nb,
                        Freq_A=pa,Freq_B=pb,Delta_A_minus_B=pa-pb,Eligible_Groups=len(usable),
                        Wright_Fst=(pa-pb)**2/den if den>0 else NA,Status="OK" if den>0 else "FIXED_SAME_ALLELE"))
    return comparisons,groups_seen


def spaced(rows,cfg):
    """按同一 GEMMA 口径的区间最小 P 排序。并列用坐标，排除重复代表。"""
    chosen=[]
    def priority(r):
        p=r["Primary_Min_P"]
        return float(p) if p!="NA" else float("inf"),int(r["CHR"]),int(r["Rep_BP"]),r["Region_ID"]
    for r in sorted(rows,key=priority):
        if any(r["Rep_SNP"]==q["Rep_SNP"] or r["CHR"]==q["CHR"] and
               abs(int(r["Rep_BP"])-int(q["Rep_BP"]))<cfg["min_distance_bp"] for q in chosen):
            continue
        chosen.append(r)
        if len(chosen)==cfg["max_loci"]:
            break
    return chosen


def orientation(x,y,sign,minimum=1):
    """以有效观测中的两个纯合组均值确定 ALT 或 REF 作为计分等位基因。"""
    a,b=(y[(x==v)&np.isfinite(y)] for v in (0,2))
    if min(len(a),len(b))<minimum:
        return None
    return sign*(b.mean()-a.mean())>=0


def score(g,alt,required):
    """杂合给半份。缺失位点不参与求和，不把缺失当成杂合。"""
    n,m=g.shape
    count=np.zeros(n,int)
    total=np.zeros(n,float)
    for x,forward in zip(g.T,alt,strict=True):
        if forward is None:
            continue
        valid=x>=0
        count+=valid
        total+=np.where(valid,(x if forward else 2-x)/2,0.)
    return np.divide(total*m,count,out=np.full(n,np.nan),where=count>=required),count


def cross_validate(g,y,sign,required,seed,minimum):
    """固定位点，五折各自在训练集确定方向和斜率。只解释为发现群体内复核。"""
    result=dict(CV5_Status="INSUFFICIENT_DATA",CV5_N_Evaluated=0,CV5_Coverage=NA,
                CV5_Signed_R2=NA,CV5_RMSE=NA)
    if len(y)<minimum:
        return result
    held=np.full(len(y),np.nan)
    for test in np.array_split(np.random.default_rng(seed).permutation(len(y)),5):
        train=np.ones(len(y),bool)
        train[test]=False
        directions=[orientation(x[train],y[train],sign,5) for x in g.T]
        values,_=score(g,directions,required)
        fit=train&np.isfinite(values)
        if fit.sum()>=20 and np.ptp(values[fit])>0 and np.ptp(y[fit])>0:
            model=linregress(values[fit],y[fit])
            held[test]=model.intercept+model.slope*values[test]
    valid=np.isfinite(held)
    n=int(valid.sum())
    result.update(CV5_Status="INSUFFICIENT_PREDICTIONS",CV5_N_Evaluated=n,CV5_Coverage=n/len(y))
    if n>=30:
        den=float(np.sum((y[valid]-y[valid].mean())**2))
        error=float(np.sum((y[valid]-held[valid])**2))
        if den>0:
            result.update(CV5_Status="OK",CV5_Signed_R2=1-error/den,CV5_RMSE=(error/n)**.5)
        else:
            result["CV5_Status"]="CONSTANT_EVALUATED_PHENOTYPE"
    return result


def breeding(d,regions,calls,meta,cfg):
    """输出方向、实际分母、五折结果及本批材料表。未知方向仅作数值升高的描述。"""
    rankings,checks,markers,scaled=[],[],[],{}
    total=np.zeros(d.n)
    used=np.zeros(d.n,int)
    ordered=sorted(t for t,r in d.plan.items() if r["Role"]==d.rules["role"])
    for t in d.traits:
        direction=d.plan[t]["Direction"]
        if direction not in ("high","low","unknown"):
            raise ValueError("无效育种方向 "+t)
        sign=-1 if direction=="low" else 1
        y=d.y[t]
        seed=cfg["seed"]+ordered.index(t)
        audit=dict(Trait_ID=t,Direction=direction,Status="NO_USABLE_LOCI",Loci=0,Minimum_Called=NA,
                   N_Observed=0,Slope=NA,InSample_R2=NA,CV5_Status="NOT_RUN",CV5_N_Evaluated=0,
                   CV5_Coverage=NA,CV5_Signed_R2=NA,CV5_RMSE=NA,Fold_Seed=seed,
                   Ranking_Status="UNKNOWN_DIRECTION" if direction=="unknown" else "NOT_ELIGIBLE")
        checks.append(audit)
        genotypes,directions=[],[]
        for r in spaced((r for r in regions if r["Trait_ID"]==t),cfg):
            x=calls[r["Rep_SNP"]]
            n=int(((x>=0)&np.isfinite(y)).sum())
            flag=orientation(x,y,sign) if n>=cfg["min_samples"] else None
            reason="TOO_FEW_OBSERVED" if n<cfg["min_samples"] else "MISSING_HOMOZYGOTE" if flag is None else "OK"
            markers.append(dict(Trait_ID=t,Region_ID=r["Region_ID"],Rep_SNP=r["Rep_SNP"],N=n,
                Direction=direction,Scored_Allele=NA if flag is None else "ALT" if flag else "REF",Status=reason))
            if flag is not None:
                genotypes.append(x)
                directions.append(flag)
        if not genotypes:
            continue
        g=np.column_stack(genotypes)
        m=g.shape[1]
        minimum=ceil(cfg["min_call_rate"]*m)
        values,called=score(g,directions,minimum)
        ok=np.isfinite(y)&np.isfinite(values)
        audit.update(Loci=m,Minimum_Called=minimum,N_Observed=int(ok.sum()))
        if ok.sum()<3 or np.ptp(values[ok])==0 or np.ptp(y[ok])==0:
            audit["Status"]="INSUFFICIENT_DATA" if ok.sum()<3 else "CONSTANT_SCORE_OR_PHENOTYPE"
            continue
        model=linregress(values[ok],y[ok])
        audit.update(Status="OK",Slope=float(model.slope),InSample_R2=float(model.rvalue**2))
        # 样本按 ID 固定顺序。换输入行序或先后输出不同批次，不改变折的划分。
        order=sorted(np.flatnonzero(ok),key=d.ids.__getitem__)
        audit.update(cross_validate(g[order],y[order],sign,minimum,seed,cfg["min_samples"]))
        scaled[t]=(values[ok],y[ok])
        if direction=="unknown":
            continue
        audit["Ranking_Status"]="OK"
        valid=np.isfinite(values)
        total[valid]+=np.rint(values[valid])/m
        used[valid]+=1
        order.sort(key=lambda i:(-round(float(values[i])),-int(called[i]),-sign*y[i],d.ids[i]))
        for rank,i in enumerate(order[:cfg["top_n"]],1):
            sid=d.ids[i]
            rankings.append(dict(Trait_ID=t,Direction=direction,Rank=rank,Sample_ID=sid,Name=meta[sid]["Name"],
                     Subspecies=meta[sid]["Subspecies"],Rounded_Score=round(float(values[i])),
                     Continuous_Score=float(values[i]),Called_Loci=int(called[i]),Total_Loci=m,Phenotype=float(y[i])))
    composite=[dict(Sample_ID=sid,Name=meta[sid]["Name"],Composite_N_Traits=int(used[i]),
                    Composite_Score=float(total[i]/used[i]) if used[i] else NA) for i,sid in enumerate(d.ids)]
    return checks,markers,rankings,composite,scaled
