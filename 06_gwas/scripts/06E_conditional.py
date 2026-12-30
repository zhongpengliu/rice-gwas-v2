"""06E 对每个显著区间单独加入该区间的主位点剂量，重算周边标记。结果不回写主检验。"""
from collections import defaultdict
from pathlib import Path
import csv
import gzip
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import per_trait,stage
from common.files import records,save,valid
from study_data import Design,check_response,decode,marker_rows
from mixed_model import CENTER_NOTE,batches,collinear,fit

COLUMNS = ("Trait_ID Region Lead Chrom_ID Left Right Lead_Missing Nearby Quality_Excluded Collinear "
           "Tested Valid Invalid Status Best_Marker Min_P Trait_Hits Study_Hits").split()


def windows(d,leads,distance):
    groups = defaultdict(list)
    for r in leads:
        trait,region,lead = r["Trait_ID"],valid(r["Region"]),r["Lead"]
        chrom,pos = r["Chrom_ID"],int(r["Position"])
        if trait not in d.traits or chrom not in d.chr or not int(r["Start"])<=pos<=int(r["End"]):
            raise ValueError("主位点与分析计划不一致")
        left = max(1,pos-distance)
        right = min(int(d.chr[chrom]["Length"]),pos+distance)
        groups[chrom].append(([trait,region,lead,chrom,left,right],{}))
    if not groups:
        return []
    for i,marker in enumerate(marker_rows(d.bim)):
        c,key,pos = marker[:3]
        for info,subset in groups.get(c,()):
            if info[4]<=pos<=info[5]:
                subset[key] = (i,marker)
    return [item for values in groups.values() for item in values]


def conditional(item):
    d,info,subset = item
    trait,region,lead = info[:3]
    folder = d.out/"traits"/trait/region
    g = decode(d.packed()[subset.pop(lead)[0]],d.n).astype(float)
    obs = np.isfinite(d.y[trait])
    valid_gt = (g>=0)&obs
    if not valid_gt.any():
        raise ValueError("当前材料中主位点全部缺测 "+lead)
    missing = int((obs & (g<0)).sum())
    g[g<0] = g[valid_gt].mean()
    cov = np.column_stack((d.cov,g))
    reason = check_response(d.y[trait],cov,d.rules["min_observed"])
    quality = aliases = 0
    keep = {}
    if reason=="OK":
        q = np.linalg.qr(cov[obs])[0]
        for rows,values,(_,af,reasons) in batches(d,obs,subset):
            for i,row in enumerate(rows):
                if reasons[i]:
                    quality+=1
                elif collinear(values[i],af[i],q):
                    aliases+=1
                else:
                    keep[row[1]] = subset[row[1]]
        if not keep:
            reason = "NO_INDEPENDENT_MARKER"
    first = [*info,missing,len(subset),quality,aliases]
    if reason!="OK":
        return first+[0,0,0,reason,"NA","NA",0,0],[],{}
    summary = fit(d,trait,folder,cov,keep)
    signals,best = [],None
    with gzip.open(folder/"statistics.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["Status"]!="OK":
                continue
            if best is None or float(r["P"])<float(best["P"]):
                best = r
            if r["Scope"]!="NONE":
                signals.append([trait,region,lead,*(r[k] for k in ("Marker","ALT","Beta","SE","P","Scope"))])
    state = "OK" if best else "NO_VALID_TEST"
    stats = [summary[k] for k in ("Tested","Valid","Invalid")]
    if len(keep)!=summary["Tested"] or summary["Filtered"] or len(signals)!=summary["Trait_Hits"]:
        raise ValueError("条件检验覆盖或计数异常 "+lead)
    last = [state,best["Marker"] if best else "NA",best["P"] if best else "NA",
            len(signals),summary["Study_Hits"]]
    files = {name+"_"+trait+"_"+region:folder/name for name in ("statistics.tsv.gz","gemma.log","gemma.stdout")}
    return first+stats+last,signals,files


def run(task):
    d = Design(task)
    leads = list(records(task.read("06C","leads","leads.tsv")))
    if len(leads)!=len({(r["Trait_ID"],r["Region"]) for r in leads}):
        raise ValueError("重复的条件检验区间")
    for trait in {valid(r["Trait_ID"]) for r in leads}:
        (task.out/"traits"/trait).mkdir(parents=True)
    cases = windows(d,leads,task.cfg["window_bp"])
    results = per_trait(conditional,[(d,info,subset) for info,subset in cases],task.jobs)
    save(task.out/"conditional.tsv",COLUMNS,(r[0] for r in results))
    signals = [row for _,rows,_ in results for row in rows]
    save(task.out/"signals.tsv","Trait_ID Region Lead Marker ALT Beta SE P Scope",signals)
    outputs = {key:path for _,_,files in results for key,path in files.items()}
    note = (f"共 {len(cases)} 个主位点，{sum(r[0][13]=='OK' for r in results)} 个窗口有有效条件检验。"
            f"条件后仍达到原性状内阈值的标记共 {len(signals)} 条。") if cases else "NO_LEADS　无性状内显著主位点，未调用 GEMMA。"
    if not cases:
        main = list(records(task.read("06B","summary","summary.tsv")))
        if [r["Trait_ID"] for r in main]!=d.traits:
            raise ValueError("06B 性状与 06A 不一致")
        if not any(r["Status"]=="OK" for r in main):
            note = "NO_VALID_TRAIT　主检验无可用性状，未进行条件分析。"
        elif any(int(r["Trait_Hits"]) for r in main if r["Status"]=="OK"):
            raise ValueError("06B 有显著位点，06C 却未交付主峰")
    task.save(note+"\n\n每次仅增加该区间一个主位点。其缺失剂量用该性状有效样本的已知均值补入协变量。"
              "剔除主位点自身和共线标记。使用原主检验阈值作探索性对照，未对额外窗口数作新一轮校正，"
              "不能据此确认独立因果效应。"+(CENTER_NOTE if cases else ""),
              conditional=task.out/"conditional.tsv",signals=task.out/"signals.tsv",**outputs)


if __name__=="__main__":
    run(stage("06E"))
