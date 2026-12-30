"""07B。按事先声明的模型建区，输出 regions.tsv 与 07C 所需的 windows.tsv。"""
from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
from pathlib import Path
import csv
import gzip
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import RELEASE, records, save, unique
from common.settings import embedded
from common.post import MAIN_EFFECTS, FUSION_RULE, CONSENSUS_FILES, check_fusion
import supplementary
from model_evidence import main_effects, robustness, bpea_intervals, interaction, COMPARISON, add
from post_data import Panel
from region_logic import Positions, gt_check, form_regions, plink_ld, r2, clusters, counts, tier, decision, tiles

REGION = ("Trait_ID Region_ID CHR VCF_Chrom Start End Parent_Start Parent_End Signal_Index Signal_Count "
          "Signal_Status Max_Split_r2 Max_Split_r2_Pheno Rep_SNP Rep_BP Minor_Hom Minor_Hom_Pheno "
          "Missing Missing_Pheno Primary_Valid Primary_Min_P Primary_Trait Primary_Study A A1 A2 B Linked_A Linked_A1 "
          "Linked_A2 Linked_B Model_Leads Linked_Models QC_Flag Regional_Tier Evidence_Tier "
          "SameChr_LD_Cluster InterChr_LD_Status Robustness_Steps Interaction_Status Strict_Pairs "
          "BH_Only_Pairs Hub_Warning BPEA Independent_Validation_Status Rep_Priority Tier_Reason Fusion_Rule")
WINDOW = ("Trait_ID Region_ID Window_ID CHR VCF_Chrom Start End SNPs Region_Start Region_End "
          "Cut_Left Cut_Right Rep_SNP Evidence_Tier Split_Reason")
HIT = ("Trait_ID Step Variant_ID CHR POS Beta P LOD Status Minor_Hom Missing Minor_Hom_Pheno "
       "Missing_Pheno GT_QC Seed Region_ID Model_Lead Direct_r2 Direct_Support "
       "Rep_Priority Direct_Count Exact_N Candidate_A Candidate_A1 Candidate_A2 Candidate_B "
       "Candidate_Paired_N Candidate_Missing_LD")
CLUSTER = "Trait_ID Region_ID CHR Rep_SNP Cluster_ID Cluster_Size SameChr_Partners Status"
INTER = ("Trait_ID Region_ID Rep_SNP Reference Anchor Anchor_CHR Panel_N Panel_r2 "
         "Observed_N Observed_r2 Status Observed_Status")


def thresholds(d):
    if d.task.cfg["grading"]=="summary":
        return None
    path = d.task.read("05H","meff","meff.tsv")
    row, = records(path)
    meff = int(row["M_eff"])
    method = embedded(d.task.read("05H","report","report.md"))
    if (int(row["Window_SNPs"]),int(row["Step_SNPs"]),float(row["R2"]))!=(
            method["window"],method["step"],method["r2"]):
        raise ValueError("05H 剪枝配置和交付记录不一致")
    if not (int(row["M_full"])==d.m and 0<meff<=d.m):
        raise ValueError("05H 有效标记分母与 03E 不匹配")
    return d.rules["alpha"]/meff


def cross_check(t,q,regions,background,values,calls,obs,cfg,items):
    """正式跨染色体核对只用 Bonferroni 区间的代表。其他池只作补充。"""
    rep = q["rep"]["key"]
    others = [x for x in regions if x["c"]!=q["c"] and not x["rejected"]]
    anchors = {"BONF":{x["rep"]["key"] for x in others if x["counts"][1]},
               "P_EFF":{x["rep"]["key"] for x in others if x["counts"][2]},
               "BACKGROUND":{triplet[-1] for c,triplet in background.items() if c!=q["c"]}}
    formal = []
    for name,pool in anchors.items():
        if not pool:
            items.append([t,q["id"],rep,name,*(["NA"]*6),"LD_NOT_TESTED","LD_NOT_TESTED"])
        for key in sorted(pool):
            x,y = calls[rep],calls[key]
            n,v = r2(x,y)
            m,w = r2(x[obs],y[obs])
            if name=="BONF":
                v = values[tuple(sorted((rep,key)))]
            flag = "LD_PARTIAL_MISSING" if v is None else (
                "WARN_INTERCHR_LD" if v>=cfg["interchr_r2"] else "PASS")
            observed = "LD_PARTIAL_MISSING" if w is None else (
                "WARN_INTERCHR_LD" if w>=cfg["interchr_r2"] else "PASS")
            if name=="BONF":
                formal.append(flag)
            items.append([t,q["id"],rep,name,key,key.split(":")[0],n,v if v is not None else "NA",
                          m,w if w is not None else "NA",flag,observed])
    if not formal:
        return "LD_NOT_TESTED"
    return next((f for f in ("LD_PARTIAL_MISSING","WARN_INTERCHR_LD") if f in formal),"PASS")


def grade(q,values,inter,bonf,peff,cfg):
    """质控风险、证据缺失和等级分开。连通不等于每一对都有直接支持。"""
    rep = q["rep"]["key"]
    linked,missing = [],False
    for h in q["leads"].values():
        if h["qc"] != "PASS":
            continue
        v = 1. if h["key"]==rep else values[tuple(sorted((rep,h["key"])))]
        h["lead"] = 1
        if v is None:
            missing = True
            continue
        h["r2"] = v
        h["linked"] = int(v>=cfg["direct_r2"])
        if h["linked"]:
            linked.append(h)
    linked_counts = counts(linked,bonf,peff)
    qc = q["rep"]["qc"]
    if inter=="WARN_INTERCHR_LD":
        qc = inter
    if missing or inter=="LD_PARTIAL_MISSING" or "REVIEW_MISSING_LD" in q["signal"]:
        qc = "REVIEW_MISSING_LD"
    detail = q["rep"].get("candidate")
    if detail is not None and (tuple(detail[3:7]) != linked_counts or (detail[0]==4) != missing):
        raise ValueError("代表位点与 PLINK 复核的直接证据不一致 "+rep)
    if peff is None or qc=="REVIEW_MISSING_LD":
        initial = final = "NOT_GRADED"
        reason = "SUMMARY_ONLY" if peff is None else "MISSING_REQUIRED_LD"
    elif qc!="PASS":
        initial = final = "Tier 3"
        reason = qc
    else:
        initial = tier(q["counts"])
        final, reason = decision(q["counts"],linked_counts)
    q.update(tier=final, reason=reason, qc_flag=qc)
    return linked_counts,",".join(sorted(h["step"] for h in linked)) or "NA",qc,initial,final


def epi_region(q,info,pad=100000):
    if not info or info["status"]!="OK":
        return [(info or {}).get("status","DISABLED"),"NA","NA","NA"]
    strict = exploratory = 0
    for points,a,b in info["pairs"]:
        if any(c==q["c"] and q["start"]-pad<=p<=q["end"]+pad for c,p in points):
            strict+=a
            exploratory+=int(b and not a)
    return ["OK",strict,exploratory,info["warning"]]


def describe(d,t,regions,calls,obs,background,info,bonf,peff,idx,outputs,p_main):
    cfg = d.task.cfg
    keys = {h["key"] for q in regions for h in q["leads"].values()}
    values = plink_ld(d,keys,calls)
    labels = clusters(regions,values,cfg["cluster_r2"])
    sizes = Counter(labels.values())
    for q in regions:
        q["counts"] = counts(q["hits"],bonf,peff)
    for q in regions:
        region,c,rep = q["id"],q["c"],q["rep"]
        k = rep["key"]
        left,right = q["start"],q["end"]
        label = labels[region]
        partners,unknown = [],False
        for other in regions:
            if other["c"]!=c or other is q or other["rejected"] or q["rejected"]:
                continue
            val = values[tuple(sorted((k,other["rep"]["key"])))]
            if val is None:
                unknown = True
            elif val>=cfg["local_r2"]:
                partners.append(other["id"]+"="+format(val,".8g"))
        outputs["clusters"].append([t,region,c,k,label,sizes[label],",".join(partners) or "NA",
             "QC_REJECTED" if q["rejected"] else "LD_PARTIAL_MISSING" if unknown else "OK"])
        inter = cross_check(t,q,regions,background,values,calls,obs,cfg,outputs["interchr"])
        linked,names,qc,initial,final = grade(q,values,inter,bonf,peff,cfg)
        a,one,two,b = q["counts"]
        if peff is None:
            two = "NA"
            linked = (*linked[:2],"NA",linked[3])
        # 报告区间内全部有效主检验的最小值。计票仍只使用通过纯合数核查的信号。
        positions,offset = idx.positions[c],idx.offset[c]
        main = p_main[offset+bisect_left(positions,left):offset+bisect_right(positions,right)]
        valid = int(np.isfinite(main).sum())
        primary = float(np.nanmin(main)) if valid else "NA"
        sig = [int(primary<=float(d.plan[t][cut])) for cut in ("Trait_Threshold","Study_Threshold")] if valid else ["NA","NA"]
        leads = ",".join(s+"="+h["key"] for s,h in sorted(q["leads"].items()))
        selected = [s for s in ("06E","06F","06G","06J") if s in d.task.tables]
        if "06D" in d.task.tables and "sxx_check_summary" in d.task.tables["06D"]:
            selected.append("06D.sxx_check")
        hom,miss,hom_obs,miss_obs = rep["gt"]
        outputs["regions"].append([t,region,c,d.names[c],left,right,*q["parent"],q["part"],q["nparts"],
                q["signal"],*q["maxima"],k,rep["pos"],hom,hom_obs,miss,miss_obs,valid,primary,*sig,a,one,two,b,
                *linked,leads,names,qc,initial,final,label,inter,",".join(selected) or "DISABLED",
                *epi_region(q,info),"ENABLED" if "06P" in d.task.tables else "DISABLED","PENDING",
                rep["candidate"][0],q["reason"],FUSION_RULE])
        if final in ("Tier 1","Tier 2"):
            spans = list(tiles(idx.positions[c],left,right,cfg["max_window_bp"],cfg["max_snps"]))
            if not all(any(l<=h["pos"]<=r for l,r,_ in spans) for h in q["leads"].values()):
                raise ValueError("定位窗口未覆盖模型主峰 "+region)
            reasons = []
            if right-left+1>cfg["max_window_bp"]:
                reasons.append("SPAN")
            if sum(n for _,_,n in spans)>cfg["max_snps"]:
                reasons.append("SNP_LIMIT")
            for i,(l,r,n) in enumerate(spans,1):
                outputs["windows"].append([t,region,f"{region}_W{i:04d}",c,d.names[c],l,r,n,
                                           left,right,int(l>left),int(r<right),k,final,"+".join(reasons) or "UNSPLIT"])


def check_coverage(outputs):
    """只有 Tier 1/2 可以交付定位窗口。空结果也必须具备完整表头。"""
    regions = outputs["regions"]
    keys = {(r[0],r[1]) for r in regions}
    i = REGION.split().index("Evidence_Tier")
    wanted = {(r[0],r[1]) for r in regions if r[i] in ("Tier 1","Tier 2")}
    windows = outputs["windows"]
    if (len(keys)!=len(regions) or len(outputs["clusters"])!=len(keys)
            or {(r[0],r[1]) for r in outputs["clusters"]}!=keys
            or any(r[i] not in ("Tier 1","Tier 2","Tier 3","NOT_GRADED") for r in regions)
            or wanted!={(r[0],r[1]) for r in windows}
            or len({tuple(r[:3]) for r in windows})!=len(windows)):
        raise ValueError("07B 区间、簇或定位窗口键不符")


def run(task):
    check_fusion("07B",task.cfg)
    models = ["06B", *(s for s in task.cfg["extensions"] if s in MAIN_EFFECTS)]
    if (len(set(models))!=len(models) or set(models)!=set(task.tables).intersection(MAIN_EFFECTS)
            or task.cfg["grading"]=="legacy" and set(models)!=set(MAIN_EFFECTS)):
        raise ValueError("07B 交付的主效应模型集合不符")
    d = Panel(task)
    idx = Positions(d)
    peff = thresholds(d)
    reports = []
    epi = interaction(d,reports)
    leads = defaultdict(dict)
    for r in records(task.read("06C","leads","leads.tsv")):
        t,k = r["Trait_ID"],r["Lead"]
        if t not in d.traits or k in leads[t] or not 0<float(r["P"])<=float(d.plan[t]["Trait_Threshold"]):
            raise ValueError("06C 重复或无效的主峰 "+k)
        leads[t][k] = r
    report = unique(records(task.read("06C","summary","summary.tsv")),"Trait_ID")
    if list(report)!=list(d.plan):
        raise ValueError("06C 计划性状与 06A 不一致")
    for t in d.traits:
        r = report[t]
        if (r["Status"]!=d.main[t]["Status"] or r["N"]!=d.plan[t]["N"] or
                (int(r["Regions"]) if r["Regions"]!="NA" else 0)!=len(leads[t])):
            raise ValueError("06C 主峰数或交接性状不符 "+t)
    outputs = {name:[] for name in ("regions","windows","clusters","interchr","supplementary")}
    summary = []
    with gzip.open(task.out/CONSENSUS_FILES["hit_qc"],"xt",compresslevel=4,newline="") as f:
        out = csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(HIT.split())
        for t in d.traits:
            obs = np.isfinite(d.y[t])
            bonf = float(d.plan[t]["Trait_Threshold"])
            hits,bad,background,p_main,exploratory = main_effects(d,t,leads[t],reports)
            supplementary.check_layers(reports,t,models)
            robustness(d,t,leads[t],reports)
            blocks = bpea_intervals(d,t,reports)
            keys = {h["key"] for h in hits+exploratory} | {x[-1] for x in background.values()}
            calls = idx.calls(keys)
            for h in hits+exploratory:
                h["qc"],h["gt"] = gt_check(calls[h["key"]],obs,task.cfg["min_hom"])
            regions = form_regions(hits,calls,obs,blocks,d.limits,task.cfg,bonf,peff)
            describe(d,t,regions,calls,obs,background,epi.get(t),bonf,peff,idx,outputs,p_main)
            # 边界、代表和等级已冻结。06N 到这里才与正式区间建立只读关系。
            extra = list(supplementary.rows(t,hits,exploratory,regions,calls,task.cfg["direct_r2"]))
            supplementary.check_totals(t,extra,reports,COMPARISON.index("Hit_N"))
            outputs["supplementary"].extend(extra)
            for h in hits+bad:
                candidate = h.get("candidate",["NA"]*9)
                out.writerow([t,h["step"],h["key"],h["c"],h["pos"],h["beta"],
                     h["p"] if h["p"] is not None else "NA",h["lod"] or "NA",h.get("state","OK"),
                     *h.get("gt",["NA"]*4),h.get("qc","NOT_TESTED"),int(h.get("seed",False)),
                     h.get("region","NA"),h.get("lead",0),h.get("r2","NA"),h.get("linked","NA"),
                     *("NA" if x is None else x for x in candidate)])
            results = [row for row in outputs["regions"] if row[0]==t]
            fields = REGION.split()
            groups = {r[fields.index("SameChr_LD_Cluster")] for r in results}
            totals = Counter(r[fields.index("Evidence_Tier")] for r in results)
            model_rows = [r for r in reports if r[0]==t and r[1]=="MODEL"]
            usable = sum(r[5]=="OK" for r in model_rows)
            status = "NO_VALID_MODEL" if not usable else "OK" if regions else "NO_REGIONS"
            summary.append(f"| {t} | {usable}/{len(model_rows)} | {status} | {len(results)} | {len(groups)} | {totals['Tier 1']} | {totals['Tier 2']} | "
                           f"{totals['Tier 3']} | {totals['NOT_GRADED']} |")
            add(reports,t,"REGIONS","07B",task.cfg["grading"],int(obs.sum()),
                status,Note=f"regions={len(regions)}, clusters={len(groups)}")
    check_coverage(outputs)
    files = {name:task.out/filename for name,filename in CONSENSUS_FILES.items()}
    save(files["comparison"],COMPARISON,reports)
    for alias,columns in [("regions",REGION),("windows",WINDOW),("clusters",CLUSTER),
                          ("interchr",INTER),("supplementary",supplementary.COLUMNS)]:
        save(files[alias],columns,outputs[alias])
    status_counts = Counter(r[supplementary.COLUMNS.index("Comparison_Status")] for r in outputs["supplementary"])
    stats = "，".join(f"{s} {status_counts[s]}" for s in supplementary.UNIQUE)
    formal = ", ".join(s for s in models if s != "06N")
    task.save(f"版本 {RELEASE}，单步目标 `snakemake post_consensus`，Fusion_Rule={FUSION_RULE}。"
              f"分级方式 {task.cfg['grading']}。M = {d.m}，P_eff = {peff if peff else 'NA'}。"
              f"正式设置 {formal}。06N {'仅进入探索层' if '06N' in models else '未启用'}。"
              f"直接 LD r² ≥ {task.cfg['direct_r2']}。先看 regions.tsv 的 Tier_Reason 和 Rep_Priority，再核对窗口与附表。"
              f"\n\n多位点附表共 {len(outputs['supplementary'])} 行。{stats}。\n\n"
              "主检验按 06A 判定。模型支持为优先级，同一群体对照不属于独立验证。"
              "STRICT_SINGLE_ONLY 表示仅单位点一致。未收敛、未入面板和无效统计不作阴性。"
              "comparison.tsv 的 Hit_N 统计分型复核前的 A 提示、正式多位点过线或探索层最终 LOD 命中，不可估计留 NA。"
              "跨染色体的补充参照不改变原等级。严格互作与仅 BH 命中分开。"
              "\n\n| 性状 | 可用正式设置 | 状态 | 区间 | 连锁簇 | Tier 1 | Tier 2 | Tier 3 | 未分级 |\n"
              "|---|---:|---|---:|---:|---:|---:|---:|---:|\n"+"\n".join(summary),**files)


if __name__=="__main__":
    run(stage("07B"))
