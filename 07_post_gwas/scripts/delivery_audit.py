"""07I 只读对账。核对主效应层次、窗口、代表和移除结果，不重新选点、建区或分级。"""
from collections import Counter, defaultdict

from common.candidate_tables import index, key, REGION, WINDOW, read_gz
from common.files import records
from common.post import FORMAL, EXPLORATORY, FUSION_RULE, check_fusion
from robust_sources import model_layers
from supplementary import UNIQUE
from post_data import probability
from study_data import threshold

VALID_TIERS = {"Tier 1","Tier 2","Tier 3","NOT_GRADED"}


def sources(task,settings):
    for step in ("07B","07C","07D","07E","07F","07G","07H","07I"):
        check_fusion(step,settings[step])
    cfg,b,h = settings["07I"],settings["07B"],settings["07H"]
    if (b["grading"]!="legacy" or set(cfg["extensions"])!=set(b["extensions"])
            or set(h["models"])!=set(FORMAL) or h["strict_r2"]<b["direct_r2"]):
        raise ValueError("07I 必须使用同一套完整分级模型、融合规则和有效 LD 门槛")
    for s in ("07C","07D","07E","07F","07H"):
        if task.read(s,"consensus_table")!=task.sources["consensus_table"]:
            raise ValueError(f"{s} 引用了其他 07B 批次")


def roles(d):
    traits = {t:d.plan[t] for t in d.traits}
    lookup = model_layers(d.comparisons,traits,FORMAL,EXPLORATORY)
    d.models = [lookup[t,s] for t in d.traits for s in FORMAL]
    d.exploration = [lookup[t,s] for t in d.traits for s in EXPLORATORY]
    for s in (*FORMAL,*EXPLORATORY):
        branch = "discovery" if s=="06D" else ""
        for t,row in d.summary(s,branch).items():
            report = lookup[t,s]
            if row["Status"]!=report["Status"] or any(row[k]!=report[k] for k in ("Valid","Invalid","Tested")):
                raise ValueError(f"{t} {s} 状态或统计分母与 07B 不同")
            if s=="06N" and row["Hits"]!=report["Hit_N"]:
                raise ValueError(f"{t} 06N 最终命中数与探索层不一致")
    if any(r["Trait_ID"] not in traits for r in d.comparisons):
        raise ValueError("07B 比较表存在批次外性状")
    return lookup


def validate_omissions(q,audit,rows,models,status):
    """移除所有正式设置，按 Changed 的可比性计分母，单列区间内确有命中的行数。"""
    t,rid = key(q,REGION)
    old = q["Evidence_Tier"]
    if (old not in VALID_TIERS or q["Fusion_Rule"]!=FUSION_RULE or audit["Fusion_Rule"]!=FUSION_RULE
            or audit["Baseline_Tier"]!=old or audit["Original_Tier"]!=old
            or audit["Baseline_Reason"]!=q["Tier_Reason"] or audit["Baseline_Models"]!=q["Linked_Models"]
            or any(q[k]!=audit[k] for k in ("Rep_SNP","CHR","Start","End","Rep_Priority","QC_Flag"))):
        raise ValueError(f"07H 与 07B 的原等级、主峰或依据不同 {t} {rid}")
    if q["Rep_Priority"]=="4" and old!="NOT_GRADED":
        raise ValueError("第 4 档原区间不可分级")
    for branch in ("Strict","Observed"):
        tier = audit[branch+"_Tier"]
        expected = "NA" if "NOT_GRADED" in (old,tier) else str(int(tier!=old))
        if (tier not in VALID_TIERS or audit[branch+"_Changed"]!=expected
                or old=="NOT_GRADED" and tier!=old
                or branch=="Observed" and (audit["Observed_Status"]=="OK")!=(tier!="NOT_GRADED")):
            raise ValueError(f"07H {branch} 变级状态不一致 {t} {rid}")
    nominations = q["Model_Leads"].split(",")
    leads = dict(v.split("=",1) for v in nominations)
    if len(leads)!=len(nominations) or q["Rep_SNP"] not in leads.values():
        raise ValueError(f"07B 模型提名重复或不包含代表位点 {t} {rid}")
    for field in ("Baseline_Models","Strict_Models","Observed_Models"):
        names=[] if audit[field]=="NA" else audit[field].split(",")
        if len(names)!=len(set(names)) or not set(names)<=leads.keys():
            raise ValueError(f"07H 的 {field} 混入非正式或重复设置 {t} {rid}")
    omitted = index(rows,("Model",))
    if set(omitted)!={(s,) for s in models} or not set(leads)<=set(models):
        raise ValueError(f"07H 逐设置移除清单与正式模型不符 {t} {rid}")
    tested,with_hit,changed = 0,0,set()
    for s in models:
        r = omitted[s,]
        available = status[t,s]["Status"]
        state = ("NOT_GRADED" if old=="NOT_GRADED" else "MODEL_UNAVAILABLE" if available!="OK"
                 else "NO_REGIONAL_HIT" if s not in leads else "OK")
        if (key(r,REGION)!=(t,rid) or r["Fusion_Rule"]!=FUSION_RULE or r["Original_Tier"]!=old
                or any(q[k]!=r[k] for k in ("CHR","Start","End","Rep_SNP"))
                or r["Model_Status"]!=available or r["Lead"]!=leads.get(s,"NA") or r["Status"]!=state):
            raise ValueError(f"07H 移除来源或状态不一致 {t} {rid} {s}")
        if state in ("NOT_GRADED","MODEL_UNAVAILABLE"):
            if r["Changed"]!="NA" or r["Without_Tier"]!=("NOT_GRADED" if state=="NOT_GRADED" else "NA"):
                raise ValueError("07H 不可比较的记录进入了变级分母")
            continue
        new = r["Without_Tier"]
        if (new not in VALID_TIERS-{"NOT_GRADED"} or r["Changed"]!=str(int(new!=old))
                or state=="NO_REGIONAL_HIT" and new!=old or s in r["Without_Models"].split(",")):
            raise ValueError(f"07H 移除变级标记不符 {t} {rid} {s}")
        tested+=1
        with_hit+=r["Lead_Status"] in ("OK","MISSING_LD")
        if new!=old:
            changed.add(s)
    if ((tested,with_hit,len(changed))!=tuple(int(audit[k]) for k in ("LOO_Tested","LOO_With_Hit","LOO_Changed"))
            or changed!=set(audit["Dependent_Models"].split(","))-{"NA"}):
        raise ValueError(f"07H 有效比较或依赖设置分母不同 {t} {rid}")


def regions(d,status):
    reg = index(d.regions,REGION)
    audits = index(d.robust,REGION)
    clusters = index(d.clusters,REGION)
    by_region = defaultdict(list)
    for r in d.leave:
        by_region[key(r,REGION)].append(r)
    if reg.keys()!=audits.keys() or clusters.keys()!=reg.keys() or by_region.keys()!=reg.keys():
        raise ValueError("07B 与 07H 的区间或逐模型记录不齐")
    for k,q in reg.items():
        audit = audits[k]
        if (k[0] not in d.traits or audit["Observed_N"]!=d.plan[k[0]]["N"]
                or int(audit["Panel_N"])!=d.n or clusters[k]["Cluster_ID"]!=q["SameChr_LD_Cluster"]
                or clusters[k]["Rep_SNP"]!=q["Rep_SNP"]
                or float(audit["Baseline_r2"])!=d.settings["07B"]["direct_r2"]
                or float(audit["Strict_r2"])!=d.settings["07H"]["strict_r2"]):
            raise ValueError(f"区间材料数、连锁簇或门槛不一致 {k}")
        validate_omissions(q,audit,by_region[k],FORMAL,status)
    d.kept=[q for q in d.regions if q["Evidence_Tier"] in ("Tier 1","Tier 2")]
    d.windows=list(records(d.task.read("07B","windows","windows.tsv")))
    wins=index(d.windows,WINDOW)
    fine=index(d.fine,WINDOW)
    function=index(d.window_qc,WINDOW)
    if (fine.keys()!=wins.keys() or function.keys()!=wins.keys() or
            {k[:2] for k in wins}!={key(r,REGION) for r in d.kept}):
        raise ValueError("07B、07C、07D 的窗口不齐")
    for k,w in wins.items():
        q=reg[k[:2]]
        if (any(w[c]!=q[c] for c in ("CHR","Rep_SNP","Evidence_Tier"))
                or any(w[c]!=r[c] for r in (fine[k],function[k]) for c in ("CHR","Start","End"))
                or w["SNPs"]!=fine[k]["Input_SNPs"] or w["SNPs"]!=function[k]["SNPs"]
                or fine[k]["N"]!=d.plan[k[0]]["N"]
                or (fine[k]["Score_Eligible"]=="1")!=(fine[k]["Status"]=="CONVERGED")
                or not int(q["Start"])<=int(w["Start"])<=int(w["End"])<=int(q["End"])):
            raise ValueError(f"窗口与原区间不同 {k}")
    selected={key(q,REGION) for q in d.kept}
    for rows in (d.depth,d.complete):
        checked=index(rows,REGION)
        if checked.keys()!=selected or any(r["Variant_ID"]!=reg[k]["Rep_SNP"] or
                r["N"]!=d.plan[k[0]]["N"] for k,r in checked.items()):
            raise ValueError("07C 深度或完整病例记录与原区间不一致")
    if {r["Trait_ID"] for r in d.magma}!=set(d.traits) or len(d.magma)!=len(d.traits):
        raise ValueError("07A 性状覆盖与本批不一致")
    return reg,fine


PRIMARY = ("Trait_ID Variant_ID CHR POS REF ALT N Beta P Scope Trait_Threshold Study_Threshold "
           "Lead_06C GT_QC Region_ID Evidence_Tier QC_Flag Tier_Reason Window_ID Fine_Status Destination")


def primary_route(r,q,window,fine):
    """GEMMA 的显著发现逐条保留，坐标重叠不能把未通过质控的 SNP 变成支持。"""
    if r["GT_QC"]!="PASS":
        return "GT_REJECTED"
    if q is None:
        return "NO_REGION"
    if q["Evidence_Tier"]=="NOT_GRADED":
        return "NOT_GRADED"
    if q["QC_Flag"]!="PASS":
        return "REGION_QC"
    if q["Evidence_Tier"]=="Tier 3":
        return "TIER_3"
    if not window or not fine:
        raise ValueError("入选区间内合格的主检验命中没有定位窗口")
    return "IN_WINDOW" if fine["Score_Eligible"]=="1" else "WINDOW_NOT_ELIGIBLE"


def formal_hits(d,status):
    """只保留 07B 正式命中。无效检验不加入同位点命中集合。"""
    rows={}
    for r in read_gz(d.task.read("07B","hit_qc","hit_qc.tsv.gz")):
        if r["Status"]!="OK":
            continue
        t,s,k=r["Trait_ID"],r["Step"],r["Variant_ID"]
        if (s not in FORMAL or (t,s) not in status or status[t,s]["Status"]!="OK"
                or (t,s,k) in rows or not 0<probability(r["P"])<=1):
            raise ValueError(f"正式命中重复或模型不可用 {t} {s} {k}")
        rows[t,s,k]=r
    n=Counter((t,s) for t,s,_ in rows)
    d.model_leads=[r for r in rows.values() if r["Rep_Priority"]!="NA"]
    for r in d.models:
        if n[r["Trait_ID"],r["Step"]]!=(int(r["Hit_N"]) if r["Hit_N"]!="NA" else 0):
            raise ValueError("07B 正式命中记录数与模型层不符 "+r["Trait_ID"]+" "+r["Step"])
    return rows


def primary(d,reg,fine,hits):
    """06C 是所有主检验显著位点，06B 在绘制全量图时逐一对账。"""
    task=d.task
    cols=("Trait_ID","Variant_ID")
    original=index(records(task.read("06C","hits","hits.tsv")),cols)
    lead=index(records(task.read("06C","leads","leads.tsv")),("Trait_ID","Lead"))
    d.primary_leads=list(lead.values())
    for k,r in lead.items():
        if k not in original or any(r[c]!=original[k][c] for c in ("Position","Beta","Scope","P","Chrom_ID")):
            raise ValueError(f"06C 主峰与主检验不一致 {k}")
    windows=defaultdict(list)
    for w in d.windows:
        windows[key(w,REGION)].append(w)
    d.primary_source=defaultdict(dict)
    d.primary=[]
    for (t,k),r in original.items():
        h=hits.get((t,"06B",k))
        if (not h or t not in d.traits or r["Status"]!="OK" or r["N"]!=d.plan[t]["N"]
                or threshold(d.plan[t],probability(r["P"]))!=r["Scope"] or r["Scope"]=="NONE"
                or probability(h["P"])!=probability(r["P"]) or h["Beta"]!=r["Beta"]):
            raise ValueError(f"主检验命中与 06A 或 07B 不一致 {t} {k}")
        d.primary_source[t][k]=r
        rid=h["Region_ID"]
        q=reg.get((t,rid))
        if rid!="NA" and (not q or r["CHR"]!=q["CHR"] or not int(q["Start"])<=int(r["POS"])<=int(q["End"])):
            raise ValueError(f"主检验区间错配 {t} {k}")
        covering=[w for w in windows[t,rid] if int(w["Start"])<=int(r["POS"])<=int(w["End"])]
        if len(covering)>1:
            raise ValueError(f"同一主检验命中重复入窗 {t} {k}")
        w=covering[0] if covering else None
        fit=fine[key(w,WINDOW)] if w else None
        row={col:r[col] for col in PRIMARY.split()[:10]}
        row.update(Trait_Threshold=d.plan[t]["Trait_Threshold"],Study_Threshold=d.plan[t]["Study_Threshold"],
                   Lead_06C=int((t,k) in lead),GT_QC=h["GT_QC"],Region_ID=rid,
                   Evidence_Tier=q["Evidence_Tier"] if q else "NA",QC_Flag=q["QC_Flag"] if q else "NA",
                   Tier_Reason=q["Tier_Reason"] if q else "NA",Window_ID=w["Window_ID"] if w else "NA",
                   Fine_Status=fit["Status"] if fit else "NA",Destination=primary_route(h,q,w,fit))
        d.primary.append(row)
    for t in d.traits:
        a=d.main[t]
        if a["Status"]=="OK":
            data=d.primary_source[t]
            if len(data)!=int(a["Trait_Hits"]) or sum(r["Scope"]=="STUDY" for r in data.values())!=int(a["Study_Hits"]):
                raise ValueError("06B 与 06C 显著发现数不一致 "+t)


def check_scan_hit(d,t,k,row,p,remaining):
    """复用一次 06B 全量扫描。比较未舍入的 P，等号属于主检验发现。"""
    if p<=float(d.plan[t]["Trait_Threshold"]) and remaining.pop(k,None)!=row:
        raise ValueError(f"06B 原表与 06C 主检验发现不同 {t} {k}")

def candidate_counts(reg,candidates,coverage,traits,top_n):
    """逐区按实际选中行核计。不足名额与零入选都合法。"""
    chosen=index(candidates)
    counts=Counter()
    for (t,rid,g),r in chosen.items():
        q=reg.get((t,rid))
        if (not q or t not in traits or q["Evidence_Tier"] not in ("Tier 1","Tier 2")
                or r["Is_TE"]!="NO" or r["Selected"]!="1"
                or r["Rep_SNP"]!=q["Rep_SNP"] or r["Evidence_Tier"]!=q["Evidence_Tier"]
                or r["Independent_Validation_Status"]!=q["Independent_Validation_Status"]
                or int(r["M_Batch"])!=len(chosen)):
            raise ValueError(f"候选来源、入选或批次分母不同 {t} {rid} {g}")
        counts[t,rid]+=1
        if counts[t,rid]>top_n:
            raise ValueError(f"入选候选超出本批名额 {t} {rid}")
    by_trait=Counter(t for t,rid,g in chosen)
    for t in traits:
        if str(by_trait[t])!=coverage[t]["Candidates"]:
            raise ValueError("候选数与 07G 覆盖不同 "+t)
    return counts


def depth_status(d,candidates):
    """逐候选核对深度诊断的材料集合，不能把缺少深度解释为没有入选。"""
    ids=set(d.ids)
    seen=defaultdict(set)
    states=defaultdict(Counter)
    for r in records(d.task.read("07F","depth","depth_diagnostics.tsv")):
        g,s=key(r),r["Sample_ID"]
        if g not in candidates or s not in ids or s in seen[g] or not r["Depth_Audit_Status"]:
            raise ValueError(f"07F 深度复核材料或候选键错误 {g} {s}")
        seen[g].add(s)
        states[g][r["Depth_Audit_Status"]]+=1
    d.depth_states=Counter()
    d.candidate_depth=[]
    for k,r in candidates.items():
        if seen[k]!=ids:
            raise ValueError(f"07F 缺少深度复核材料 {k}")
        d.depth_states.update(states[k])
        d.candidate_depth.append({**r,"Depth_Audit_Status":",".join(sorted(states[k])),
                                  "Depth_Audit_N":len(seen[k])})


def summary(d,counts):
    """首页、工作簿、方法和图注共用这些按实际记录统计的分母。"""
    d.region_evidence=[]
    audit=index(d.robust,REGION)
    for q in d.regions:
        k=key(q,REGION)
        r=audit[k]
        d.region_evidence.append(dict(q,Candidates=counts[k],**{
            c:r[c] for c in ("Baseline_Tier","Strict_Tier","Strict_Reason","Observed_Tier","Observed_Status",
                             "Observed_Reason","Observed_Missing_LD","LOO_Tested","LOO_With_Hit","LOO_Changed",
                             "Dependent_Models")}))
    d.single_only=[r for r in d.region_evidence if r["Tier_Reason"]=="STRICT_SINGLE_ONLY"]
    path=d.task.read("07B","regions","regions.tsv")
    with path.open() as f:
        d.region_fields=f.readline().strip()+" Candidates Baseline_Tier Strict_Tier Strict_Reason Observed_Tier Observed_Status Observed_Reason Observed_Missing_LD LOO_Tested LOO_With_Hit LOO_Changed Dependent_Models"
    d.primary_out=[r for r in d.primary if r["Window_ID"]=="NA"]
    for r in d.trait_rows:
        t=r["Trait_ID"]
        group=[q for q in d.regions if q["Trait_ID"]==t]
        models=[m for m in d.models if m["Trait_ID"]==t]
        exp,=[m for m in d.exploration if m["Trait_ID"]==t]
        r.update(Declared_Settings=len(models)+1,Formal_Available=sum(m["Status"]=="OK" for m in models),
                 LOO_Settings=len({m["Model"] for m in d.leave if m["Trait_ID"]==t}),
                 Exploratory_Status=exp["Status"],Exploratory_Hits=exp["Hit_N"],
                 Consensus_Regions=len(group),LD_Clusters=len({q["SameChr_LD_Cluster"] for q in group}),
                 Windows=sum(w["Trait_ID"]==t for w in d.windows),
                 Primary_No_Window=sum(q["Trait_ID"]==t for q in d.primary_out))
    totals=Counter(r["Comparison_Status"] for r in d.multi)
    d.info.update(Fusion_Rule=FUSION_RULE,Traits_Planned=len(d.coverage),
        Declared_Settings=len(FORMAL+EXPLORATORY),Formal_Settings=len(FORMAL),
        Exploratory_Settings=len(EXPLORATORY),Formal_Models=", ".join(FORMAL),Exploratory_Models=", ".join(EXPLORATORY),
        Available_Formal_Trait_Models=sum(r["Status"]=="OK" for r in d.models),Formal_Trait_Models=len(d.models),
        Available_Exploratory_Trait_Models=sum(r["Status"]=="OK" for r in d.exploration),
        LOO_Settings=len({r["Model"] for r in d.leave}),LOO_Rows=len(d.leave),
        LOO_Tested=sum(r["Changed"] in ("0","1") for r in d.leave),LOO_Changed=sum(r["Changed"]=="1" for r in d.leave),
        LOO_With_Hit=sum(int(r["LOO_With_Hit"]) for r in d.robust),
        LD_Clusters=sum(r["LD_Clusters"] for r in d.trait_rows),Windows=len(d.windows),
        Primary_Hits=len(d.primary),Primary_Study_Hits=sum(r["Scope"]=="STUDY" for r in d.primary),
        Primary_No_Window=len(d.primary_out),Strict_Single_Only=len(d.single_only),
        Supplementary_Rows=len(d.multi),Exploratory_Hits=len(d.exploratory_hits),Panel_Limited_Full=len(d.panel_limited),
        M_Batch=len(d.candidates),Zero_Candidate_Traits=sum(r["Candidates"]=="0" for r in d.trait_rows),
        Independent_Status="PENDING" if d.candidates and all(r["Independent_Validation_Status"]=="PENDING" for r in d.candidates)
                           else "NO_CANDIDATES" if not d.candidates else ", ".join(sorted({r["Independent_Validation_Status"] for r in d.candidates})))
    d.info.update({name:totals[name] for name in UNIQUE})
    for branch in ("Strict","Observed"):
        d.info[branch+"_Tested"]=sum(r[branch+"_Changed"] in ("0","1") for r in d.robust)
        d.info[branch+"_Changed"]=sum(r[branch+"_Changed"]=="1" for r in d.robust)
