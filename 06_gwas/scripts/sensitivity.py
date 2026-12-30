"""06F、06G、06J 独立扫描，基线对齐留给汇总阶段。"""
import csv
import gzip
import math
import numpy as np
from scipy.special import chdtri
from common.files import save
from mixed_model import CENTER_NOTE,STAT
from study_data import Design as inputs,marker_rows,threshold

SUMMARY = ("Trait_ID Analysis N PCs Status Panel_SNPs Tested Valid Invalid Excluded "
           "Trait_Hits Study_Hits Best_Marker Min_P Lambda_GC").split()
HITS = "Trait_ID Analysis Variant_ID CHR POS REF ALT N Beta SE P Scope Status".split()
NOTE = ("每个复核方案单独记录，采用 06A 预设阈值。研究级命中也计入性状内命中。"
        "这里只列出本方案显著位点，不能事后选择最小 P 值作为主结论。")


def table(path):
    with gzip.open(path,"rt") as f:
        reader = csv.DictReader(f,delimiter="\t")
        if reader.fieldnames!=STAT:
            raise ValueError(f"统计表格式异常 {path}")
        yield from reader


def omitted(d,trait,case,n,pcs,reason):
    return [trait,case,n,pcs,reason,d.m,*(["NA"]*(len(SUMMARY)-6))]


def compare(d,trait,case,n,pcs,rows):
    hits = []
    values = np.empty(d.m)
    valid = bad = drop = study = 0
    best,low = "NA",math.inf
    for (chrom,key,pos,ref,alt),s in zip(marker_rows(d.bim),rows,strict=True):
        observed = tuple(s[k] for k in ("Trait_ID","Marker","Variant_ID","CHR","POS","REF","ALT","N"))
        if observed!=(trait,key,key,chrom,str(pos),ref,alt,str(n)):
            raise ValueError("复核结果与设计或标记不一致 "+key)
        if s["Status"]=="OK":
            p,b = float(s["P"]),float(s["Beta"])
            if not (0<p<=1 and math.isfinite(b) and s["Scope"]==threshold(d.plan[trait],p)):
                raise ValueError("复核结果数值或阈值异常 "+key)
            values[valid] = p
            valid+=1
            if p<low:
                best,low = key,p
            if s["Scope"]!="NONE":
                hits.append([trait,case,*(s[k] for k in HITS[2:])])
                study+=s["Scope"]=="STUDY"
        elif s["Scope"]!="NONE":
            raise ValueError("无效记录被计入命中")
        elif s["Status"]=="INVALID_STAT":
            bad+=1
        elif s["Status"] in ("MAF","MISSING","MONOMORPHIC","COLLINEAR"):
            drop+=1
        else:
            raise ValueError("未知筛选状态 "+s["Status"])
    if valid+bad+drop!=d.m:
        raise ValueError("复核计数未覆盖完整面板")
    gc = "NA"
    if valid:
        middle = np.sort(values[:valid])[(valid-1)//2:valid//2+1]
        gc = float(np.mean(chdtri(1,middle))/chdtri(1,.5))
    return [trait,case,n,pcs,"OK" if valid else "NO_VALID_TEST",d.m,valid+bad,valid,bad,drop,
            len(hits),study,best,low if valid else "NA",gc],hits


def deliver(task,summary,hits,notes,files):
    out = task.out
    if len({(s[0],s[1]) for s in summary})!=len(summary):
        raise ValueError("性状或复核方案重复")
    save(out/"summary.tsv",SUMMARY,summary)
    save(out/"hits.tsv",HITS,hits)
    ok = sum(r[4]=="OK" for r in summary)
    reused = sum(r[4]=="BASELINE" for r in summary)
    invalid = sum(int(r[8]) for r in summary if r[8]!="NA")
    msg = (f"新检验 {ok} 项，留待主检验对齐 {reused} 项，未能评估 {len(summary)-ok-reused} 项。"
           f"未计入命中的无效或数值受限记录 {invalid} 条。详见 summary.tsv。")
    if task.out.name[:3] in ("06F","06G","06J"):
        notes+=CENTER_NOTE
    task.save(msg+"\n\n"+notes+"\n\n"+NOTE,summary=out/"summary.tsv",hits=out/"hits.tsv",**files)


def gemma_files(folder,code,tested=True):
    names = ("statistics.tsv.gz","gemma.log","gemma.stdout") if tested else ("statistics.tsv.gz",)
    return {name+"_"+code:folder/name for name in names}
