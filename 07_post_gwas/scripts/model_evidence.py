"""07B 的 06 适配层。按键读取所有实际受检位点，用主峰清单而非全表行数作复现率分母。"""
from collections import Counter, defaultdict
from itertools import chain
import csv
import gzip
import math

import numpy as np

from common.files import records, unique
from common.post import A_MODELS, B_MODELS, FORMAL, MAIN_EFFECTS, EXPLORATORY
from supplementary import compare, native_hits, SITE_LIMITS, UNAVAILABLE
from post_data import probability, read_stats
from study_data import threshold

MODELS = dict(zip(MAIN_EFFECTS,("GEMMA","EMMAX_PC","RMVP_MLM","EMMAX_K",
                                     "RMVP_FARMCPU","BLINK","MLMM","BLUPmrMLM"),strict=True))
COMPARISON = ("Trait_ID Layer Step Analysis N Status Lead Lead_Status Beta P Selected Replicated "
              "Leads Comparable Reproduced Replication_Rate Shared_Valid Same_Direction "
              "Mean_Abs_Delta_Beta Mean_Abs_Delta_Log10P Not_In_Panel Filtered Tested Valid Invalid "
              "Strict_Hits BH_Hits Note Hit_N").split()


def add(out,t,layer,step,analysis,n,status,**values):
    extra = set(values)-set(COMPARISON)
    if extra:
        raise ValueError("对照表未知字段 "+str(extra))
    out.append([t,layer,step,analysis,n,status,*[values.get(k,"NA") for k in COMPARISON[6:]]])


def hit(row,step,lod=None):
    return dict(step=step,key=row["Variant_ID"],c=row["CHR"],pos=int(row["POS"]),
                p=None if lod is not None else probability(row["P"]),beta=row["Beta"],lod=lod)


def eligible(step,r,full,hd,m):
    """同位点复现看各模型的正式门槛，建区时 A 组另带 1/M 提示位点。"""
    p = probability(r["P"])
    if step in A_MODELS:
        return p<1/m, p<full
    passed = p<(hd if step in ("06H","06I") else full)
    if step=="06I":
        if r["Selected"] not in ("1","0"):
            raise ValueError("缺少 MLMM 入选状态")
        passed = passed and r["Selected"]=="1"
    return passed,passed


def totals(summary,m):
    """分母以 03E 全集为准，06N 另核对两轮筛选。"""
    outside = int(summary.get("Not_In_Model_Panel",summary.get("Not_In_Panel",0)))
    if summary["Tested"]=="NA":
        return dict(Not_In_Panel=outside)
    filtered = int(summary.get("Filtered",summary.get("Filtered_In_Trait",0)))
    a,b,c = (int(summary[k]) for k in ("Tested","Valid","Invalid"))
    if min(outside,filtered,a,b,c)<0 or outside+filtered+a!=m or a!=b+c:
        raise ValueError("模型检验与 03E 分母不相符 "+summary["Trait_ID"])
    return dict(Not_In_Panel=outside,Filtered=filtered,Tested=a,Valid=b,Invalid=c)


def check_accounting(step,summary,counts,metrics):
    """rMVP 的入模前与入模后共线在行表同名。两者分别用 Collinear 与 Model_Collinear 核算。"""
    filtered = sum(counts[k] for k in ("MISSING","MAF","MONOMORPHIC","COLLINEAR"))
    if step in ("06K","06M"):
        before = int(summary["Collinear"])
        after = int(summary.get("Model_Collinear",0))
        if before<0 or after<0 or counts["MODEL_COLLINEAR"]!=before+after:
            raise ValueError(step+" 的入模前后共线数不符")
        filtered+=before
    if (counts["NOT_IN_PANEL"]!=metrics["Not_In_Panel"] or filtered!=metrics["Filtered"]
            or counts["OK"]!=metrics["Valid"]):
        raise ValueError(step+" 面板或过滤计数不符 "+summary["Trait_ID"])


def check_leads(d,t,refs,matched):
    if set(refs)!=set(matched):
        raise ValueError("06C 存在未交付的 06B 主峰 "+t)
    for key,lead in refs.items():
        row = matched[key][0]
        if (row["Status"]!="OK" or row["Scope"]=="NONE" or
                any(lead[k]!=row[k] for k in ("Beta","P","Position","Chrom_ID","Scope")) or
                lead["VCF_Chrom"]!=d.names[row["CHR"]] or
                not 1<=int(lead["Start"])<=int(row["POS"])<=int(lead["End"])<=d.limits[row["CHR"]]):
            raise ValueError(f"06C 主峰与 06B 主检验不一致 {t} {key}")


def check_sxx(d,t):
    """EMMAX 的同 K 对照必须与 06A 有效 ID、缺失掩码、中心化表型和 PC 完全相符。"""
    from mixed_model import centered_response
    cfg = unique(records(d.task.read("06D","branches","branches.tsv")),"Branch")["sxx_check"]
    if (cfg["Source_Step"]!="05C" or cfg["Kinship"]!="sXX" or cfg["Status"]!="COMPLETED"
            or d.task.root/cfg["Source_Path"]!=d.k):
        raise ValueError("EMMAX 同 K 的来源与 06B 不一致")
    y = centered_response(d.y[t],d.cov)
    for name,array in (("phenotype",y[:,None]),("covariates",d.cov)):
        path = d.task.read("06D","sxx_check_"+name+"_"+t)
        with path.open() as f:
            for sample,values,line in zip(d.ids,array,f,strict=True):
                row = line.rstrip().split("\t")
                x = np.array([float(v) if v!="NA" else np.nan for v in row[2:]])
                if row[:2]!=[sample,sample] or not np.array_equal(x,values,equal_nan=True):
                    raise ValueError("EMMAX 同 K 的样本、协变量或表型不一致 "+t)


def logp(value):
    p = float(value)
    return math.log10(p) if p>0 else float(probability(value).log10())


def replication(out,t,step,name,summary,refs,calls,metrics,comparable=True):
    n,status = summary["N"],summary["Status"]
    counts = metrics.copy()
    common = reproduced = 0
    for key in refs:
        row,passed = calls.get(key,({},False))
        state = row.get("Status",status if status!="OK" else "NOT_IN_PANEL")
        ok = comparable and state=="OK" and status=="OK"
        common+=ok
        reproduced+=int(ok and passed)
        add(out,t,"LEAD",step,name,n,status,Lead=key,Lead_Status=state,
            Beta=row.get("Beta","NA") if state=="OK" else "NA",
            P=row.get("P","NA") if state=="OK" else "NA",
            Selected=row.get("Selected",row.get("Stage","NA")),Replicated=int(passed) if ok else "NA")
    layer = "EXPLORATORY" if step in EXPLORATORY else "MODEL" if comparable else "ROBUSTNESS"
    add(out,t,layer,step,name,n,status,Leads=len(refs),
        Comparable=common if comparable else "NA",Reproduced=reproduced if common else "NA",
        Replication_Rate=reproduced/common if common else "NA",**counts)


def main_effects(d,t,refs,out):
    """完整面板各表逐行对照，不把 06B 的无效状态转移给其他软件。"""
    selected = [s for s in FORMAL if s == "06B" or s in d.task.cfg["extensions"]]
    # 先取得 06N 最终键，沿用一次全量扫描核对所有多位点命中，不为附表重读大矩阵。
    exploratory = sparse(d,t,refs,out) if "06N" in d.task.tables else []
    queries = defaultdict(list)
    for h in exploratory:
        queries[h["key"]].append(h)
    native = {s:native_hits(d,s,t) for s in B_MODELS if s in selected}
    scans,info,counts,matched = {},{},defaultdict(Counter),defaultdict(dict)
    dense = None
    if "06D" in selected:
        branches = unique(records(d.task.read("06D","branches","branches.tsv")),"Branch")
        if (set(branches)!={"discovery","sxx_check"} or branches["discovery"]["Status"]!="COMPLETED"
                or branches["sxx_check"]["Status"] not in ("COMPLETED","DISABLED")):
            raise ValueError("06D 分支状态错误")
        if branches["sxx_check"]["Status"]=="COMPLETED":
            selected.append("sxx")
    full = float(d.plan[t]["Trait_Threshold"])
    for label in selected:
        step = "06D" if label=="sxx" else label
        branch = "sxx_check" if label=="sxx" else ("discovery" if step=="06D" else "")
        r = d.summary(step,branch)[t]
        if (r["Status"] not in UNAVAILABLE | {"OK"} or r.get("Model",MODELS[step]) != MODELS[step]
                or r["Status"]=="OK" and (r["Tested"]=="NA" or int(r["Valid"])<1)):
            raise ValueError(f"{step} 模型、状态或有效计数不符 {t}")
        if step=="06D" and (r["Branch"]!=branch or r["Kinship"]!=("sXX" if label=="sxx" else "BN")):
            raise ValueError("06D 分支或亲缘矩阵不符")
        hd = full
        if step in ("06H","06I"):
            dense = d.hd_keys(step)
            h = len(dense) if dense is not None else d.m
            if (r["H"] != (str(h) if dense is not None else "NA") or int(r["Full_SNPs"])!=d.m
                    or int(r["Not_In_Model_Panel"])!=d.m-h
                    or not math.isclose(float(r["Threshold_Full"]),full,rel_tol=1e-12)):
                raise ValueError("多位点面板或全量阈值错误 "+t)
            hd = d.rules["alpha"]/h
            if h!=int(r["Panel_SNPs"]) or not math.isclose(hd,float(r["Threshold_HD"]),rel_tol=1e-12):
                raise ValueError("HD 分母错误 "+t)
        info[label] = (step,branch,r,hd)
        if r["Status"] in ("OK","NO_VALID_TEST") and r["Tested"]!="NA":
            if label=="sxx":
                check_sxx(d,t)
            scans[label] = d.gemma(t) if step=="06B" else d.verified_rows(step,t,r,branch)
    unavailable = {s:info[s][2]["Status"] if s in info else "DISABLED" for s in FORMAL}
    hits,invalid,background = [],[],{}
    # 06B 可能完全不可估计。以实际存在的已交付表为准，其他模型仍能提供证据。
    p_main = np.full(d.m,np.nan)
    for i,rows in enumerate(zip(*scans.values(),strict=True)):
        point = dict(zip(scans,rows))
        primary = point["06B"][1] if "06B" in point else None
        key = rows[0][0][1]
        outside = dense is not None and key not in dense
        for label,(marker,r) in point.items():
            step,branch,summary,hd = info[label]
            if marker[1]!=key:
                raise ValueError(f"{step} 同位点比较键错位 {t} {key}")
            c = counts[label]
            if r["Model"]!=MODELS[step] or (branch and (r["Branch"]!=branch or r["Kinship"]!=summary["Kinship"])):
                raise ValueError(f"{step} 统计表模型或分支错误 {key}")
            state = r["Status"]
            c[state]+=1
            if (state=="NOT_IN_PANEL") != (step in ("06H","06I") and outside):
                raise ValueError(f"{step} 面板覆盖与交接标记不符 {key}")
            if state not in ("OK","NOT_IN_PANEL") and state not in SITE_LIMITS:
                raise ValueError(f"{step} 未知位点状态 {state} {t} {key}")
            if state!="OK":
                if key in refs:
                    matched[label][key] = (r,False)
                if state not in ("NOT_IN_PANEL","MISSING","MONOMORPHIC","MAF","COLLINEAR"):
                    invalid.append(dict(step=label,key=key,c=r["CHR"],pos=int(r["POS"]),
                                        p=None,beta="NA",lod=None,state=state))
                continue
            take,passed = eligible(step,r,full,hd,d.m)
            if r["Pass_Legacy"]!=str(int(passed)):
                raise ValueError(f"{step} 与原表过线标记不一致 {key}")
            if step=="06B" and r["Scope"]!=threshold(d.plan[t],probability(r["P"])):
                raise ValueError(f"06B 主检验标记与 06A 阈值不符 {key}")
            if step in ("06H","06I"):
                p = probability(r["P"])
                if r["Pass_P_HD"]!=str(int(p<hd)) or r["Pass_P_Full"]!=str(int(p<full)):
                    raise ValueError(f"{step} 过线标记错误 {t} {key}")
            if key in refs:
                matched[label][key] = r,passed
            if step in B_MODELS:
                # 06M 原命中表按 ≤ 交付，分级及附表按严格 < 取数。
                reported = probability(r["P"]) <= full if step=="06M" else passed
                if reported and native[step].pop(key, None) != r:
                    raise ValueError(f"{step} 命中表与逐位点记录不同 {t} {key}")
            if take and label!="sxx":
                h = hit(r,step)
                hits.append(h)
                if step in B_MODELS:
                    h.update(raw=r,threshold=hd,pass_full=int(h["p"] < full))
                    queries[key].append(h)
            if label=="06B":
                p_main[i] = float(r["P"])
                token = (p_main[i],marker[2],key)
                if marker[0] not in background or token<background[marker[0]]:
                    background[marker[0]]=token
            if primary is not None and primary["Status"]=="OK":
                c["shared"]+=1
                x,y = float(primary["Beta"]),float(r["Beta"])
                c["same"]+=int(np.sign(x)==np.sign(y))
                c["b"]+=abs(x-y)
                c["lp"]+=abs(logp(primary["P"])-logp(r["P"]))
        if key in queries:
            states = unavailable.copy()
            for s in FORMAL:
                if states[s] == "OK":
                    other = point[s][1]
                    states[s] = other["Status"]
                    if states[s] == "OK":
                        states[s] = "HIT" if other["Pass_Legacy"]=="1" else "TESTED_NEGATIVE"
            for query in queries.pop(key):
                query["comparison"] = compare(query["step"],states)
    if any(native.values()) or (queries and scans):
        raise ValueError("未匹配的多位点命中 "+t)
    for group in queries.values():  # 没有任何可扫描的正式模型，仍保留合格探索命中。
        for query in group:
            query["comparison"] = compare(query["step"],unavailable)
    check_leads(d,t,refs,matched["06B"])
    for label,(step,branch,r,hd) in info.items():
        metrics = totals(r,d.m)
        c = counts[label]
        if label != "sxx" and r["Status"] == "OK":
            metrics["Hit_N"] = sum(h["step"] == step for h in hits)
            if step in ("06H","06I") and int(r["Hits"])!=metrics["Hit_N"]:
                raise ValueError(f"{step} 汇总与实际命中数不符 {t}")
        if label in scans:
            check_accounting(step,r,c,metrics)
        if c["shared"]:
            metrics.update(Shared_Valid=c["shared"],Same_Direction=c["same"],
                           Mean_Abs_Delta_Beta=c["b"]/c["shared"],Mean_Abs_Delta_Log10P=c["lp"]/c["shared"])
        replication(out,t,step,branch or MODELS[step],r,refs,matched[label],metrics,label!="sxx")
    return hits,invalid,background,p_main,exploratory


def sparse(d,t,refs,out):
    """06N 只交付探索证据。初筛 P 不代表最终 LOD。"""
    summary = d.summary("06N")[t]
    audits = unique(records(d.task.read("06N","audit","fit_audit.tsv")),"Trait_ID")
    if (list(audits)!=d.traits or summary["Model"]!=MODELS["06N"]
            or summary["Status"] not in UNAVAILABLE | {"OK"}):
        raise ValueError("06N 未知状态或性状错配 "+t)
    audit = audits[t]
    found = native_hits(d,"06N",t)
    keys = d.sparse_keys("06N")
    if (int(summary["M_full"])!=d.m or int(summary["Panel_SNPs"])!=len(keys)
            or int(summary["Not_In_Model_Panel"])!=d.m-len(keys) or audit["Status"]!=summary["Status"]):
        raise ValueError("06N 面板或拟合状态与审计表不一致 "+t)
    matched,hits = {},[]
    if summary["Status"]=="OK":
        if (audit["Variance_Fit"]!="CONVERGED" or not 0 <= float(audit["Gradient"]) < float(audit["Tolerance"]) < math.inf
                or len(found)!=int(summary["Hits"]) or audit["Hits"]!=summary["Hits"]):
            raise ValueError("06N 拟合或最终命中不符 "+t)
        counts,phases = Counter(),Counter()
        prev = (0,0)
        for r in read_stats(d.stats("06N",t)):
            key = r["Variant_ID"]
            coord = (int(r["CHR"]),int(r["POS"]))
            if (coord<=prev or key not in keys or key!=":".join(r[k] for k in ("CHR","POS","REF","ALT")) or
                    r["Trait_ID"]!=t or r["Model"]!="BLUPmrMLM" or r["N"]!=summary["N"]):
                raise ValueError("06N 标记顺序或身份错误 "+key)
            prev = coord
            if (r["Status"] not in ("OK","MONOMORPHIC","INVALID_VARIANCE","INVALID_EFFECT") or
                    r["Stage"] not in ("NOT_SCREENED","SCREENED","SELECTED","HIT") or
                    r["Status"]!="OK" and r["Stage"]!="NOT_SCREENED"):
                raise ValueError("06N 无效记录进入后续估计 "+key)
            phases[r["Stage"]]+=1
            passed = r["Stage"]=="HIT"
            counts[r["Status"]]+=1
            if passed:
                row = found.pop(key,None)
                if (not row or row["P"]!="NA" or r["Status"]!="OK" or row["Status"]!="OK" or not 3<=float(row["LOD"])<math.inf
                        or not math.isfinite(float(row["Beta"])) or row["N"]!=r["N"]
                        or any(r[k]!=row[k] for k in ("CHR","POS","REF","ALT","Model"))):
                    raise ValueError("06N 最终效应或 LOD 不符")
                h = hit(row,"06N",float(row["LOD"]))
                h.update(raw=row,threshold="LOD>=3",pass_full="NA")
                hits.append(h)
            if key in refs:
                matched[key] = ({**r,"Beta":row["Beta"] if passed else "NA","P":"NA"},passed)
        selected = phases["SELECTED"]+phases["HIT"]
        if (selected!=int(audit["Selected"]) or selected+phases["SCREENED"]!=int(audit["Screened"])):
            raise ValueError("06N 初筛、选模及最终命中不闭合 "+t)
        if (found or counts["OK"]!=int(summary["Valid"]) or sum(counts.values())!=int(summary["Panel_SNPs"])
                or counts["MONOMORPHIC"]!=int(summary["Filtered_In_Trait"])):
            raise ValueError("06N 稀疏面板计数不一致")
    elif (found or summary["Hits"]!="NA" or audit["Hits"]!="NA"
          or audit["Variance_Fit"] != (summary["Status"] if summary["Status"] in ("NOT_CONVERGED","UNVERIFIED") else "NA")):
        raise ValueError("06N 不可估计的性状出现命中")
    metrics = totals(summary,d.m)
    metrics["Hit_N"] = summary["Hits"]
    replication(out,t,"06N","BLUPmrMLM",summary,refs,matched,metrics)
    return hits


def robustness(d,t,refs,out):
    """主模型复核逐性状保留 N 和方向。分群只作组内比较，不进入主效应计数。"""
    task = d.task
    if "06E" in task.tables:
        cond = unique((r for r in records(task.read("06E","conditional","conditional.tsv")) if r["Trait_ID"]==t),"Lead")
        if set(cond)!=set(refs):
            raise ValueError("06E 主峰与 06C 不一致 "+t)
        for key,r in cond.items():
            add(out,t,"ROBUSTNESS","06E","CONDITIONAL",d.plan[t]["N"],r["Status"],
                Lead=key,Lead_Status=r["Status"],P=r["Min_P"],Tested=r["Tested"],Valid=r["Valid"],
                Invalid=r["Invalid"],Note="Best="+r["Best_Marker"]+", residual_hits="+r["Trait_Hits"])
        if not cond:
            add(out,t,"ROBUSTNESS","06E","CONDITIONAL",d.plan[t]["N"],"NO_LEADS")
    for step in ("06F","06G","06J"):
        if step not in task.tables:
            continue
        groups = {}
        if step=="06G":
            groups = unique(records(task.read(step,"groups","groups.tsv")),"Group_ID")
        table = [r for r in records(task.read(step,"summary","summary.tsv")) if r["Trait_ID"]==t]
        if not table:
            add(out,t,"ROBUSTNESS",step,"GROUPS" if step=="06G" else step,"NA","NO_ANALYSIS")
        for r in table:
            name,status = r["Analysis"],r["Status"]
            label = groups[name]["Subspecies"] if step=="06G" else name
            calls = {}
            if status=="BASELINE":
                if step!="06J" or int(r["PCs"])!=d.rules["pcs"]:
                    raise ValueError("06J 基线 PC 数不一致")
                calls = {key:({**row,"Status":"OK"},True) for key,row in refs.items()}
            elif status=="OK":
                if step=="06F":
                    chroms = records(task.read(step,"chromosomes","chromosomes.tsv"))
                    filenames = [t+"_"+q["Chrom_ID"] for q in chroms if q["Trait_ID"]==t and int(q["Target_SNPs"])>0]
                else:
                    filenames = [name+"_"+t if step=="06G" else t+"_"+name]
                paths = [task.read(step,"statistics.tsv.gz_"+x) for x in filenames]
                for row in chain.from_iterable(map(read_stats,paths)):
                    key = row["Variant_ID"]
                    if key not in refs:
                        continue
                    if (key in calls or row["N"]!=r["N"] or row["Trait_ID"]!=t or
                            key!=":".join(row[k] for k in ("CHR","POS","REF","ALT"))):
                        raise ValueError(f"{step} 主峰身份不一致 {key}")
                    calls[key] = (row,row["Scope"]!="NONE")
                if set(calls)!=set(refs):
                    raise ValueError(step+" 缺少复核的主峰行")
            replication(out,t,step,name,r,refs,calls,
                        {"Note":f"{label},PCs={r['PCs']}","Tested":r["Tested"],"Valid":r["Valid"],
                         "Invalid":r["Invalid"],"Filtered":r["Excluded"]},False)


def bpea_intervals(d,t,out):
    intervals = defaultdict(list)
    task = d.task
    if "06P" not in task.tables:
        return intervals
    r = d.summary("06P")[t]
    seen = set()
    for q in records(task.read("06P","intervals","intervals.tsv")):
        if q["Trait_ID"]!=t:
            continue
        c,l,h = q["CHR"],int(q["START"]),int(q["END"])
        if (q["QTL_ID"] in seen or q["VCF_Chrom"]!=d.names.get(c) or not 1<=l<=h<=d.limits[c]
                or int(q["Length_bp"])!=h-l+1 or q["Source_Model"]!=r["Source_Model"]):
            raise ValueError("06P 区间或来源无效")
        intervals[c].append((l,h))
        seen.add(q["QTL_ID"])
    if (r["Intervals"]=="NA" and seen) or (r["Intervals"]!="NA" and int(r["Intervals"])!=len(seen)):
        raise ValueError("06P 区间数不符")
    add(out,t,"BOUNDARY","06P",r["Source_Model"],r["N"],r["Status"],Note="intervals="+r["Intervals"])
    return intervals


def interaction(d,out):
    """未收敛保留 NA。只有能核实原生方差、效应等位基因和全对数阈值的正式互作才入表。"""
    task = d.task
    if "06O" not in task.tables:
        return {}
    summaries = d.summary("06O")
    keys = d.sparse_keys("06O")
    hubs = unique(records(task.read("06O","hub","hub_audit.tsv")),"Trait_ID")
    audit = {r["Trait_ID"]:r for r in records(task.read("06O","fit_audit","fit_audit.tsv"))}
    data = {}
    for t,s in summaries.items():
        m = int(s["Polymorphic"])
        if (not 0<=m<=len(keys)==int(s["Panel_SNPs"]) or int(s["M_pairs"])!=m*(m-1)//2
                or s["N"]!=audit[t]["N"] or hubs[t]["Status"]!=s["Status"] or int(s["M_full"])!=d.m):
            raise ValueError("06O 方差、样本或总对数不符")
        ok = s["Status"]=="OK"
        if ok and (s["Variance_Fit"]!="CONVERGED" or audit[t]["Status"]!="CONVERGED"
                   or not 0<=float(audit[t]["Gradient"])<1e-6 or not 0<=float(audit[t]["Relative_Update"])<1e-8
                   or not math.isclose(float(s["Bonf_Threshold"]),d.rules["alpha"]/int(s["M_pairs"]),rel_tol=1e-12)):
            raise ValueError("06O 存在未收敛正式扫描")
        if not ok and (s["Strict_Hits"]!="NA" or s["BH_Hits"]!="NA"):
            raise ValueError("06O 不可估计的命中数必须为 NA")
        data[t] = dict(status=s["Status"],pairs=[],seen=set(),n=0,warning=hubs[t]["Warning"])
    with gzip.open(task.read("06O","pairs","epistasis_pairs.tsv.gz"),"rt") as stream:
        table = csv.DictReader(stream,delimiter="\t")
        if not {"Trait_ID","SNP1","SNP2","P","SIG_BONF","SIG_BH_FDR","Variance_Fit"}<=set(table.fieldnames or []):
            raise ValueError("06O 缺少互作字段")
        for row in table:
            t = row["Trait_ID"]
            s,info = summaries[t],data[t]
            if (info["status"]!="OK" or row["Status"]!="OK" or row["Variance_Fit"]!="CONVERGED"
                    or row["N"]!=s["N"] or row["SNP1"]==row["SNP2"]):
                raise ValueError("06O 无效互作进入交付")
            points = []
            for i in "12":
                c,pos,ref,alt = [row[k+i] for k in ("CHR","BP","REF","ALT")]
                if (row["SNP"+i] not in keys or row["SNP"+i]!=":".join((c,pos,ref,alt)) or row["Effect_Allele"+i]!=ref
                        or not 0<int(pos)<=d.limits[c]):
                    raise ValueError("06O 位点或效应方向不明")
                points.append((c,int(pos)))
            p,q = float(row["P"]),float(row["BH_FDR_FullSet"])
            alpha = d.rules["alpha"]
            strict,bh = p<alpha/int(s["M_pairs"]),q<alpha
            if (row["Model"]!="REMMAX_AA" or row["SIG_BONF"] not in ("Yes","No")
                    or row["SIG_BH_FDR"] not in ("Yes","No")):
                raise ValueError("06O 模型或校正标签错误")
            if not (0<p<=q<=1 and strict==(row["SIG_BONF"]=="Yes") and bh==(row["SIG_BH_FDR"]=="Yes")):
                raise ValueError("06O 互作阈值不一致")
            info["n"]+=1
            if strict or bh:
                pair = tuple(sorted(points))
                if pair in info["seen"]:
                    raise ValueError("06O 重复互作命中")
                info["seen"].add(pair)
                info["pairs"].append((points,strict,bh))
    for t,info in data.items():
        s = summaries[t]
        if s["Status"]=="OK" and (info["n"]+int(s["Invalid"])!=int(s["Approx_Pairs"]) or
                sum(strict for _,strict,_ in info["pairs"])!=int(s["Strict_Hits"]) or
                sum(bh for _,_,bh in info["pairs"])!=int(s["BH_Hits"])):
            raise ValueError("06O 精检或命中数与摘要不符")
        if s["Status"]=="OK":
            count=Counter(item for pair,_,bh in info["pairs"] if bh for item in pair)
            maximum = max(count.values(),default=0)
            total = int(s["BH_Hits"])
            proportion = maximum/total if total else 0.
            warning = "Yes" if total>=20 and proportion>=.2 else "No"
            if (int(hubs[t]["BH_Hits"])!=total or int(hubs[t]["Top_Count"])!=maximum
                    or not math.isclose(float(hubs[t]["Share"]),proportion) or info["warning"]!=warning):
                raise ValueError("06O 互作集中度或警告不一致")
        add(out,t,"INTERACTION","06O","REMMAX_AA",s["N"],s["Status"],
            Strict_Hits=s["Strict_Hits"],BH_Hits=s["BH_Hits"],Note="hub_warning="+info["warning"])
    return data
