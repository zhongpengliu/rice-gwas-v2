"""07I 展示多位点命中。逐键核对 06 最终命中与 07B 附表；区域与同位点证据分别展示。"""
from collections import Counter, defaultdict
import csv
import math
import shutil

from common.candidate_tables import index
from common.files import content, records, unique
from common.post import A_MODELS, B_MODELS, EXPLORATORY, FORMAL, DELIVERY_FILES
from model_evidence import MODELS
from post_data import probability
from supplementary import COLUMNS, UNIQUE, UNAVAILABLE, compare

HIT_KEY = ("Trait_ID","Step","Variant_ID")
MULTI = B_MODELS+EXPLORATORY
COMPARISON = COLUMNS[COLUMNS.index("Expected_N"):COLUMNS.index("Region_ID")]


def native(d,status):
    """06M 的原始表含等号。正式多位点取严格小于，06N 只取可核验的最终 LOD。"""
    audit=unique(records(d.task.read("06N","audit","fit_audit.tsv")),"Trait_ID")
    if set(audit)!=set(d.traits):
        raise ValueError("06N 审计性状不完整")
    expected={}
    for s in MULTI:
        meta=d.summary(s)
        if s=="06N":
            for t in d.traits:
                a=audit[t]
                if (a["Status"]!=status[t,s]["Status"] or a["Hits"]!=status[t,s]["Hit_N"]
                        or a["Status"]=="OK" and (a["Variance_Fit"]!="CONVERGED"
                        or not 0<=float(a["Gradient"])<float(a["Tolerance"])<math.inf)):
                    raise ValueError("06N 探索证据与拟合状态不同 "+t)
        for raw in records(d.task.read(s,"hits","hits.tsv")):
            t,k=raw["Trait_ID"],raw["Variant_ID"]
            if (t not in d.traits or status[t,s]["Status"]!="OK" or raw["Model"]!=MODELS[s]
                    or raw["N"]!=d.plan[t]["N"] or raw["Status"]!="OK"
                    or k!=":".join(raw[x] for x in ("CHR","POS","REF","ALT"))
                    or not math.isfinite(float(raw["Beta"])) or (t,s,k) in expected):
                raise ValueError(f"{t} {s} 上游命中重复或身份不一致 {k}")
            if s=="06N":
                if raw["P"]!="NA" or not 3<=float(raw["LOD"])<math.inf:
                    raise ValueError(f"{t} 06N 只能交付最终 LOD 命中 {k}")
                limit,passed="LOD>=3","NA"
            else:
                p=probability(raw["P"])
                full=float(d.plan[t]["Trait_Threshold"])
                limit=full if s=="06M" else float(meta[t]["Threshold_HD"])
                if s=="06M" and p==full:
                    continue
                if not 0<p<limit or s=="06I" and raw["Selected"]!="1":
                    raise ValueError(f"{t} {s} 原生命中门槛或入选状态错误 {k}")
                passed=str(int(p<full))
            expected[t,s,k]=dict(raw,Threshold=str(limit),Pass_P_Full=passed)
    return expected


def verify_same_site(row,status,strict_hits):
    """只用已登记的限制原因与同位点正式过线集合核对六类比较状态。"""
    t,s,k=(row[c] for c in HIT_KEY)
    controls=set(FORMAL)-{s}
    reasons=[item.split("=",1) for item in row["Limitation_Reasons"].split(",") if item!="NA"]
    limits=dict(reasons)
    if len(limits)!=len(reasons) or not limits.keys()<=controls or limits.keys() & strict_hits:
        raise ValueError(f"{t} {s} 同位点限制原因重复或与命中冲突 {k}")
    states={}
    for other in FORMAL:
        state=status[t,other]["Status"]
        reason=limits.get(other)
        if other in controls and (state!="OK" and state!=reason or state=="OK" and reason in UNAVAILABLE or
                reason=="NOT_IN_PANEL" and other not in ("06H","06I") or reason=="DISABLED"):
            raise ValueError(f"{t} {s} 对照可比性与已交付模型状态不一致 {k}")
        states[other]=reason or ("HIT" if other in strict_hits else "TESTED_NEGATIVE")
    expected=compare(s,states)
    for name,value in zip(COMPARISON,expected,strict=True):
        if name in ("Other_Hit_Models","Limitation_Reasons"):
            match=sorted(row[name].split(","))==sorted(str(value).split(","))
        else:
            match=row[name]==str(value)
        if not match:
            raise ValueError(f"{t} {s} {name} 与同位点证据不一致 {k}")


def partner_status(row,partners,cutoff,panel_n):
    """从原始伙伴明细核对分母和 LD 分类。无区域、无可比对、实测低于门槛分别保留。"""
    source=row["Step"]
    expected={(s,k) for s,k in partners if s!=source}
    checked,linked=set(),set()
    comparable=0
    for item in row["Partner_Details"].split(";"):
        if item=="NA":
            continue
        s,k,n,v=item.split("@")
        if (s,k) in checked or not 0<=int(n)<=panel_n:
            raise ValueError("多位点伙伴重复或配对样本数无效")
        checked.add((s,k))
        if v!="NA":
            if not 0<=float(v)<=1 or int(n)<2:
                raise ValueError("无效的伙伴 LD")
            comparable+=1
            if float(v)>=cutoff:
                linked.add(s)
    if row["Region_ID"]=="NA":
        status="NO_REGION"
    elif not expected:
        status="NO_OTHER_REGIONAL_HIT"
    elif not comparable:
        status="NO_COMPARABLE_PAIR"
    elif linked:
        status="DIRECT_SUPPORT"
    else:
        status="BELOW_THRESHOLD" if comparable==len(expected) else "PARTIAL_LD"
    if (checked!=expected or int(row["Partner_N"])!=len(checked) or int(row["LD_Comparable_N"])!=comparable
            or row["LD_Status"]!=status or set(row["Direct_LD_Models"].split(","))-{"NA"}!=linked
            or set(row["Other_Regional_Models"].split(","))-{"NA"}!={s for s,k in checked}):
        raise ValueError(f"多位点附表区域或 LD 可比性不一致 {row['Trait_ID']} {row['Variant_ID']}")
    return status


def verify_native(rows,expected):
    actual=index(rows,HIT_KEY)
    if actual.keys()!=expected.keys():
        missing=expected.keys()-actual.keys()
        extra=actual.keys()-expected.keys()
        raise ValueError(f"07B 附表与 06 命中键不一致，遗漏 {len(missing)}，多出 {len(extra)}，例 {min(missing or extra)}")
    for identity,r in actual.items():
        t,s,k=identity
        raw=expected[identity]
        layer="EXPLORATORY" if s in EXPLORATORY else "MODEL"
        if (r["Layer"]!=layer or r["Effect_Allele"]!=raw["ALT"] or
                any(r[c]!=raw.get(c,"NA") for c in ("Model","CHR","POS","REF","ALT","N","Beta","P","LOD",
                    "Selected","Threshold","Pass_P_HD","Pass_P_Full"))):
            raise ValueError(f"多位点附表与 06 原统计不一致 {t} {s} {k}")


def classify(rows,traits,status):
    """给每个性状和每个多位点设置一行。无结果的模型保留原状态及 NA。"""
    buckets=defaultdict(Counter)
    for r in rows:
        name=r["Comparison_Status"]
        if name not in UNIQUE or str(UNIQUE[name])!=r["Unique_Hit"]:
            raise ValueError("独有性与六类比较状态矛盾")
        counts=buckets[r["Trait_ID"],r["Step"]]
        counts[name]+=1
        counts["Outside"]+=r["Region_ID"]=="NA"
        counts["Panel_Full"]+=name=="PANEL_LIMITED" and r["Pass_P_Full"]=="1"
        counts["No_Comparable_LD"]+=r["LD_Status"]=="NO_COMPARABLE_PAIR"
    result=[]
    for t in traits:
        for s in MULTI:
            role=status[t,s]
            counts=buckets.pop((t,s),Counter())
            total=sum(counts[k] for k in UNIQUE)
            if total!=(0 if role["Hit_N"]=="NA" else int(role["Hit_N"])):
                raise ValueError(f"多位点状态合计不闭合 {t} {s}")
            stats={k:counts[k] if role["Hit_N"]!="NA" else "NA"
                   for k in (*UNIQUE,"Panel_Full","Outside","No_Comparable_LD")}
            result.append(dict(Trait_ID=t,Step=s,Model=MODELS[s],Layer=role["Layer"],Status=role["Status"],
                               Hit_N=role["Hit_N"],**stats))
    if buckets:
        raise ValueError("附表中出现未声明的性状或模型")
    return result


def load(d,reg,status,hits):
    task=d.task
    path=task.read("07B","supplementary","supplementary_hits.tsv")
    with path.open(encoding="utf-8-sig",newline="") as f:
        if next(csv.reader(f,delimiter="\t"),[])!=COLUMNS:
            raise ValueError("07B 多位点附表表头不符")
    d.multi=list(records(path))
    verify_native(d.multi,native(d,status))
    strict=defaultdict(set)
    partners=defaultdict(set)
    for (t,s,k),r in hits.items():
        if s not in A_MODELS or probability(r["P"])<float(d.plan[t]["Trait_Threshold"]):
            strict[t,k].add(s)
        if r["Region_ID"]!="NA" and r["GT_QC"]=="PASS":
            partners[t,r["Region_ID"]].add((s,k))
    for row in d.multi:
        t,s,k=(row[c] for c in HIT_KEY)
        verify_same_site(row,status,strict[t,k])
        if s in B_MODELS:
            r=hits.get((t,s,k))
            if not r or any(row[c]!=r[c] for c in ("GT_QC","Minor_Hom","Missing","Minor_Hom_Pheno","Missing_Pheno")):
                raise ValueError(f"附表与 07B 正式命中不同 {t} {s} {k}")
        match=[q for (trait,rid),q in reg.items() if trait==t and q["CHR"]==row["CHR"]
               and int(q["Start"])<=int(row["POS"])<=int(q["End"])]
        if len(match)>1 or any(row[c]!=(match[0][c] if match else "NA") for c in ("Region_ID","Evidence_Tier","QC_Flag")):
            raise ValueError(f"附表的正式区间或等级不符 {t} {k}")
        partner_status(row,partners[t,row["Region_ID"]],d.settings["07B"]["direct_r2"],d.n)
    d.multi_summary=classify(d.multi,d.traits,status)
    d.unique=[r for r in d.multi if r["Comparison_Status"]=="UNIQUE_CONFIRMED"]
    d.panel_limited=[r for r in d.multi if r["Comparison_Status"]=="PANEL_LIMITED" and r["Pass_P_Full"]=="1"]
    d.exploratory_hits=[r for r in d.multi if r["Step"] in EXPLORATORY]
    d.multi_path=path


def copy_original(d):
    """直接复制已验证的 07B 字节。空表也必须交付表头，禁止重写数值精度。"""
    path=d.out/DELIVERY_FILES["supplementary"]
    with d.multi_path.open("rb") as src,path.open("xb") as dst:
        shutil.copyfileobj(src,dst)
    if content(path)!=d.task.tables["07B"]["supplementary"]["Content_ID"]:
        raise ValueError("交付的 supplementary_hits.tsv 与 07B 不同")
    return path
