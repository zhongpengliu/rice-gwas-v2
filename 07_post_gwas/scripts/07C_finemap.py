"""07C。只读 07B 的 Tier 1/2 窗口，逐窗定位，并独立记录深度与条件检验。"""
from collections import Counter
from pathlib import Path
import csv
import gzip
import sys

import pysam

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import save
from common.study_workers import ordered
from study_data import marker_rows
from post_data import Panel
from region_logic import Positions
from fine_model import load_windows,kinship,null_model,window,SUMMARY,PIPS,CS
from regional_checks import raw_input,diagnostics,ld_plot,DEPTH,COMPLETE,SPLIT


def region_markers(d,t,idx,regions,windows):
    """遍历一次该性状的 06B 表。只保留各窗口和双向条件复核所需的记录。"""
    needed = {idx.index(q["Rep_SNP"]) for q in regions.values()}
    for row in windows:
        needed.update(range(row["lo"],row["hi"]))
    if d.main[t]["Status"]=="OK":
        rows = d.gemma(t)
    else:
        rows = ((marker,{"Status":"NO_VALID_NULL"}) for marker in marker_rows(d.bim))
    result = {}
    for i,(marker,row) in enumerate(rows):
        if i in needed:
            stats = [row["Beta"],row["P"]] if row["Status"]=="OK" else ["NA","NA"]
            result[i] = (marker,row["Status"],*stats)
    if set(result)!=needed:
        raise ValueError("07C 窗口位点未完整匹配 03E")
    for q in regions.values():
        key = q["Rep_SNP"]
        if result[idx.index(key)][0][1]!=key:
            raise ValueError("07B 代表位点的等位基因与 03E 冲突 "+key)
    return result


def run(task):
    d = Panel(task)
    idx = Positions(d)
    regions,windows = load_windows(d,idx)
    path,index = raw_input(d)
    k = kinship(d)
    (task.out/"ldblocks").mkdir()
    files = {"pips":task.out/"susie_pips.tsv.gz"}
    summaries,credible,depth,complete,split,report = [],[],[],[],[],[]
    # 每个有窗口的性状独立打开原始 VCF，避免跨进程共享文件游标。
    if windows:
        task.read("03E","vcf","panel.vcf.gz")
        task.read("03E","index")
    def evaluate(t):
        rows=windows[t]
        local_files={}
        local_summary,local_pips,local_cs,local_report=[],[],[],[]
        with pysam.VariantFile(str(path),index_filename=str(index)) as raw:
            metadata = region_markers(d,t,idx,regions[t],rows)
            obs,model = null_model(d,t,k)
            dp,cc,cond = diagnostics(d,t,regions[t],idx,metadata,obs,raw,task.cfg)
            counts = Counter()
            nsets = 0
            for row in rows:
                summary,pips,cs = window(d,t,row,idx,metadata,obs,model,task.cfg)
                status = summary[-2]
                if status!="CONVERGED" and (pips or cs or summary[-1]):
                    raise ValueError("非收敛结果不可交给计分")
                if any(len(p)!=len(PIPS.split()) for p in pips):
                    raise ValueError("PIP 字段数不符")
                plot = ld_plot(d,t,row,idx,obs,metadata,task.cfg,local_files)
                local_summary.append(summary+[plot])
                counts[status]+=1
                nsets+=len({s[9] for s in cs})
                local_pips.extend(pips)
                local_cs.extend(cs)
            ok = counts["CONVERGED"]
            if sum(counts.values())!=len(rows):
                raise ValueError("窗口数与终态数不符 "+t)
            states = ", ".join(f"{key}={num}" for key,num in sorted(counts.items()))
            local_report.append(f"| {t} | {len(rows)} | {ok} | {len(rows)-ok} | {nsets} | {states} |")
        return local_summary,local_pips,local_cs,dp,cc,cond,local_files,local_report

    active=[t for t in d.traits if windows.get(t)]
    pieces=dict(zip(active,ordered(task,evaluate,active),strict=True))
    with gzip.open(files["pips"],"xt",encoding="utf8",newline="") as output:
        writer=csv.writer(output,delimiter="\t",lineterminator="\n")
        writer.writerow(PIPS.split())
        for t in d.traits:
            if t not in pieces:
                report.append(f"| {t} | 0 | 0 | 0 | 0 | NO_ELIGIBLE_WINDOW |")
                continue
            ss,ps,cs,dp,cc,cond,local_files,notes=pieces.pop(t)
            if local_files.keys() & files.keys():
                raise ValueError("07C 重复的 LD 文件键 "+t)
            summaries.extend(ss)
            writer.writerows(ps)
            credible.extend(cs)
            depth.extend(dp)
            complete.extend(cc)
            split.extend(cond)
            files.update(local_files)
            report.extend(notes)
    for alias,name,fields,table in [
            ("summary","susie_summary.tsv",SUMMARY,summaries),("credible_sets","credible_sets.tsv",CS,credible),
            ("depth","depth_audit.tsv",DEPTH,depth),("complete","complete_case.tsv",COMPLETE,complete),
            ("split","split_conditional.tsv",SPLIT,split)]:
        files[alias] = task.out/name
        save(files[alias],fields,table)
    task.save("06B 原样本、协变量与零模型方差比共同生成匹配的 z 和 LD。仅收敛窗口输出 PIP 和可信集。"
              "LDBlockShow 展示原始连锁，独立于模型白化后的 LD。02B 只用于深度核查。"
              "完整病例和双向条件复核只用于诊断，保持原区间和等级不变。"
              "\n\n| 性状 | 窗口 | 收敛 | 未计分 | 可信集 | 状态 |\n"
              "|---|---:|---:|---:|---:|---|\n"+"\n".join(report),**files)


if __name__=="__main__":
    run(stage("07C"))
