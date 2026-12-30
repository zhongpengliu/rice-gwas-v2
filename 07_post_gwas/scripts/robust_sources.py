"""07H 的只读输入。沿 07B 核对来源、模型层次、原始命中与分型。只在给定区间内取证。"""
from collections import Counter, defaultdict
import math

from common.candidate_tables import index, read_gz, REGION
from common.files import records, receive, unique
from common.post import B_MODELS, FORMAL, EXPLORATORY, FUSION_RULE, check_fusion, post_parents
from common.settings import embedded
from model_evidence import MODELS, check_sxx, eligible
from post_data import probability
from region_logic import gt_check
from supplementary import UNAVAILABLE


def sources(d):
    """只认 07B 原本使用的批号。05H 经 07B 取得，不接受另给的 M_eff。"""
    task = d.task
    check_fusion("07H",task.cfg)
    settings = embedded(task.read("07B","report","report.md"))
    check_fusion("07B",settings)
    if task.cfg["strict_r2"] < settings["direct_r2"]:
        raise ValueError("07H 严格 LD 门槛低于 07B 的直接 LD 门槛")
    parents = post_parents("07B",settings)
    declared = {s for s in FORMAL if s in parents}
    if (declared != set(task.cfg["models"]) or declared != set(task.tables).intersection(FORMAL)
            or set(task.tables).intersection(EXPLORATORY)):
        raise ValueError("07H 正式设置与 07B 的声明不符")
    tables = {name for name,r in task.tables["07B"].items() if r["Path"].endswith("/inputs.tsv")}
    if tables != set(parents.values()):
        raise ValueError("07B 上游交接清单与实际声明不同")
    for step in ("03E","06A",*declared):
        alias = parents[step]
        if task.read("07B",alias)!=task.sources[alias]:
            raise ValueError(f"07H 与 07B 引用的 {step} 不同")
    if settings["grading"]=="summary":
        return settings,None
    path = task.read("07B","meff_table")
    folder = path.parent
    if (path.name!="inputs.tsv" or not folder.name.startswith("05H_")
            or folder.parent!=task.sources["export_table"].parent.parent):
        raise ValueError("07B 的 05H 来源不符")
    files = receive(task.root,folder,folder.parent.name,verified=task.verified)
    for p in files.values():
        task.track(p)
    row, = records(files["meff"])
    method = embedded(files["report"])
    m = int(row["M_eff"])
    if (files["export_table"]!=task.sources["export_table"] or not 0<m<=d.m==int(row["M_full"])
            or (int(row["Window_SNPs"]),int(row["Step_SNPs"]),float(row["R2"])) !=
               (method["window"],method["step"],method["r2"])):
        raise ValueError("07B 的 05H 剪枝分母、参数或面板不符")
    return settings,d.rules["alpha"]/m


def model_layers(rows,traits,formal,exploratory):
    """含零区间性状。发现、探索与同 K 对照的清单分别核对。"""
    expected = {(t,s):"MODEL" for t in traits for s in formal}
    expected.update({(t,s):"EXPLORATORY" for t in traits for s in exploratory})
    found = index((r for r in rows if r["Layer"] in ("MODEL","EXPLORATORY")),("Trait_ID","Step"))
    if {key:r["Layer"] for key,r in found.items()} != expected:
        raise ValueError("07B 正式或探索模型汇总缺失、多出或层次错误")
    for (t,s),r in found.items():
        name = "discovery" if s=="06D" else MODELS[s]
        if (r["Analysis"]!=name or r["N"]!=traits[t]["N"] or r["Status"] not in UNAVAILABLE | {"OK"}
                or (int(r["Hit_N"])<0 if r["Status"]=="OK" else r["Hit_N"]!="NA")):
            raise ValueError(f"07B 模型标识、N、状态或命中数无效 {t} {s}")
    return found


def summaries(d,settings):
    task = d.task
    models = task.cfg["models"]
    exploration = set(settings["extensions"]).intersection(EXPLORATORY)
    rows = list(records(task.read("07B","comparison","comparison.tsv")))
    plan = {t:d.plan[t] for t in d.traits}
    status = model_layers(rows,plan,models,exploration)
    info = {}
    for s in models:
        branch = "discovery" if s=="06D" else ""
        info[s] = d.summary(s,branch)
        for t,row in info[s].items():
            old = status[t,s]
            if (row["Status"]!=old["Status"] or row.get("Model",MODELS[s])!=MODELS[s]
                    or s=="06D" and (row["Branch"]!="discovery" or row["Kinship"]!="BN")
                    or any(old[k]!=row[k] for k in ("Tested","Valid","Invalid") if row["Tested"]!="NA")):
                raise ValueError(f"07B 与正式模型汇总不符 {t} {s}")
    controls = unique((r for r in rows if r["Layer"]=="ROBUSTNESS" and r["Step"]=="06D"),"Trait_ID")
    if "06D" in models:
        enabled = embedded(task.read("06D","report","report.md"))["sxx_check"]
        branches = unique(records(task.read("06D","branches","branches.tsv")),"Branch")
        if (branches["discovery"]["Status"]!="COMPLETED" or
                branches["sxx_check"]["Status"]!=("COMPLETED" if enabled else "DISABLED")
                or enabled!=("sxx_check_summary" in task.tables["06D"])):
            raise ValueError("06D 同 K 对照声明与实际交付不同")
        if enabled:
            for t,row in d.summary("06D","sxx_check").items():
                old = controls.pop(t,None)
                if (not old or old["Analysis"]!="sxx_check" or old["N"]!=row["N"]
                        or old["Status"]!=row["Status"] or row["Kinship"]!="sXX" or row["Branch"]!="sxx_check"):
                    raise ValueError("06D 同 K 对照与 07B 不符 "+t)
                if row["Status"] in ("OK","NO_VALID_TEST") and row["Tested"]!="NA":
                    check_sxx(d,t)
    if controls:
        raise ValueError("07B 多出未声明的同 K 对照")
    return status,info


def read_evidence(d,status):
    task = d.task
    regions = index(records(task.read("07B","regions","regions.tsv")),REGION)
    groups = defaultdict(list)
    for (t,rid),q in regions.items():
        c = q["CHR"]
        if (t not in d.traits or rid=="NA" or q["Fusion_Rule"]!=FUSION_RULE or c not in d.limits
                or q["VCF_Chrom"]!=d.names[c] or
                not 1<=int(q["Start"])<=int(q["Rep_BP"])<=int(q["End"])<=d.limits[c]):
            raise ValueError(f"07B 区间身份、规则或范围不符 {t} {rid}")
    hits = defaultdict(dict)
    for r in read_gz(task.read("07B","hit_qc","hit_qc.tsv.gz")):
        t,s,k,rid = (r[x] for x in ("Trait_ID","Step","Variant_ID","Region_ID"))
        if t not in d.traits or s not in task.cfg["models"]:
            if t in d.traits and s=="sxx" and r["Status"]!="OK" and rid=="NA" and r["Model_Lead"]=="0":
                continue  # 旧交付可能列出同 K 对照的无效检验。
            raise ValueError(f"07B 命中表混入未声明性状或非正式模型 {t} {s}")
        if r["Status"]!="OK":
            if rid!="NA" or r["Model_Lead"]!="0":
                raise ValueError("无效检验进入 07B 正式区间 "+k)
            continue
        if (k in hits[t,s] or status[t,s]["Status"]!="OK" or r["Model_Lead"] not in ("0","1")
                or r["LOD"]!="NA" or rid=="NA" and r["Model_Lead"]!="0"):
            raise ValueError(f"07B 位点重复、状态错误或主峰无区间 {t} {s} {k}")
        h = dict(key=k,step=s,pos=int(r["POS"]),p=probability(r["P"]),lead=r["Model_Lead"]=="1",
                 qc=r["GT_QC"],original=r)
        hits[t,s][k] = h
        if rid!="NA":
            q = regions.get((t,rid))
            if not q or q["CHR"]!=r["CHR"] or not int(q["Start"])<=h["pos"]<=int(q["End"]):
                raise ValueError(f"07B 位点与区间不符 {t} {rid} {k}")
            groups[t,rid].append(h)
    if groups.keys()!=regions.keys():
        raise ValueError("07B 区间与命中不齐")
    # 附表只用于检查正式与探索记录的分母，不参与逐一移除。
    supplementary = Counter()
    seen = set()
    for row in records(task.read("07B","supplementary","supplementary_hits.tsv")):
        t,s,k = row["Trait_ID"],row["Step"],row["Variant_ID"]
        if ((t,s) not in status or s not in B_MODELS+EXPLORATORY or (t,s,k) in seen
                or row["Layer"]!=status[t,s]["Layer"] or s in B_MODELS and k not in hits[t,s]):
            raise ValueError(f"07B 多位点交付重复或与模型层次不一致 {t} {s} {k}")
        seen.add((t,s,k))
        supplementary[t,s]+=1
    for (t,s),row in status.items():
        count = int(row["Hit_N"]) if row["Status"]=="OK" else 0
        if (s in FORMAL and len(hits[t,s])!=count or
                s in B_MODELS+EXPLORATORY and supplementary[t,s]!=count):
            raise ValueError(f"07B 命中数量与模型汇总不一致 {t} {s}")
    return regions,groups,hits


def verify_hits(d,t,info,hits):
    """各正式设置流式读一次 06 原始统计，检查漏行、阈值、选模和效应方向。"""
    full = float(d.plan[t]["Trait_Threshold"])
    for s,summaries_by_trait in info.items():
        summary = summaries_by_trait[t]
        if summary["Status"]!="OK":
            continue
        limit = full
        if s in ("06H","06I"):
            panel = d.hd_keys(s)
            n = len(panel) if panel is not None else d.m
            limit = d.rules["alpha"]/n
            if (int(summary["Panel_SNPs"])!=n or summary["H"]!=(str(n) if panel is not None else "NA")
                    or not math.isclose(float(summary["Threshold_HD"]),limit,rel_tol=1e-12)
                    or not math.isclose(float(summary["Threshold_Full"]),full,rel_tol=1e-12)):
                raise ValueError(f"{t} {s} 面板或门槛不符")
        branch = "discovery" if s=="06D" else ""
        scan = d.gemma(t) if s=="06B" else d.verified_rows(s,t,summary,branch)
        missing = set(hits[t,s])
        for marker,r in scan:
            k = marker[1]
            if (r["Model"]!=MODELS[s] or s=="06D" and (r["Branch"]!=branch or r["Kinship"]!="BN")):
                raise ValueError(f"{t} {s} 模型或分支错误 {k}")
            if r["Status"]!="OK" or not eligible(s,r,full,limit,d.m)[0]:
                continue
            if k not in missing:
                raise ValueError(f"{t} {s} 07B 遗漏正式命中 {k}")
            missing.remove(k)
            h = hits[t,s][k]
            if (h["p"]!=probability(r["P"]) or h["original"]["Beta"]!=r["Beta"]
                    or h["original"]["CHR"]!=r["CHR"] or h["pos"]!=marker[2]):
                raise ValueError(f"{t} {s} 07B 统计或坐标与 06 不符 {k}")
        if missing:
            raise ValueError(f"{t} {s} 07B 多出未经核实的命中 {min(missing)}")


def check_genotypes(t,regions,groups,hits,calls,observed,minimum):
    """按固定边界核对每条合格命中的归属。拒绝点只可在独立风险记录中出现。"""
    local = [q for (name,_),q in regions.items() if name==t]
    for h in hits:
        r = h["original"]
        qc,gt = gt_check(calls[h["key"]],observed,minimum)
        if (qc!=h["qc"] or [int(r["Minor_Hom"]),float(r["Missing"]),int(r["Minor_Hom_Pheno"]),
                            float(r["Missing_Pheno"])]!=gt):
            raise ValueError(f"{t} 分型 QC 与 07B 不同 {h['key']}")
        if qc=="PASS":
            inside = [q["Region_ID"] for q in local if q["CHR"]==r["CHR"]
                      and int(q["Start"])<=h["pos"]<=int(q["End"])]
            if inside!=([] if r["Region_ID"]=="NA" else [r["Region_ID"]]):
                raise ValueError(f"{t} 合格命中区间错配 {h['key']}")
    for q in local:
        group = groups[t,q["Region_ID"]]
        rejected = q["Signal_Status"]=="QC_REJECTED"
        if any((h["qc"]!="PASS")!=rejected for h in group):
            raise ValueError(f"{t} 拒绝位点与合格命中混用 {q['Region_ID']}")
