"""06C 按预先固定的分母汇总显著性，检查每个性状的标记数，生成 Manhattan 和 QQ 图。"""
from collections import Counter
from pathlib import Path
import csv
import gzip
import sys

import numpy as np
from scipy.special import chdtri

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import per_trait,stage
from common.files import records, save, unique
from common.population import figure, save_figure
from mixed_model import COUNTS,STAT
from study_data import Design,threshold


def regions(hits,sizes,cfg):
    """1 起始闭区间。按相邻区间之间真正未覆盖的碱基数合并，同 P 时选靠前位点。"""
    pad,gap = cfg["flank_bp"],cfg["merge_gap_bp"]
    result = []
    for row in hits:
        c,pos = row["Chrom_ID"],int(row["Position"])
        start,end = max(1,pos-pad),min(int(sizes[c]["Length"]),pos+pad)
        if result and c==result[-1][0] and start-result[-1][2]-1<=gap:
            result[-1][2] = end
            result[-1][3].append(row)
        else:
            result.append([c,start,end,[row]])
    for i,(c,start,end,group) in enumerate(result,1):
        lead = min(group,key=lambda r:float(r["P"]))
        yield [f"R{i:04d}",c,sizes[c]["VCF_Chrom"],start,end,len(group),
               lead["Marker"],lead["Position"],lead["Beta"],lead["P"],lead["Scope"]]


def inflation(sorted_p):
    center = len(sorted_p)//2
    middle = sorted_p[(len(sorted_p)-1)//2:center+1]
    return float(np.mean(chdtri(1,middle))/chdtri(1,.5))


def plots(d,trait,pos,prob,path):
    """横坐标按 02B 的序列长度排列。QQ 极端尾部全部保留，主体按秩抽点。"""
    info = d.plan[trait]
    trait_p,study_p = float(info["Trait_Threshold"]),float(info["Study_Threshold"])
    ordered = np.sort(prob)
    gc = inflation(ordered)
    title = trait if len(trait)<45 else trait[:41]+"..."
    y = -np.log10(prob)
    # 极强信号时完整展示全量程，并增加一个明确标注的第二行，仅放大背景。
    detail = max(6.,1.3*-np.log10(study_p))
    show_detail = y.max()>3*detail
    fig = figure("Association scan   /   "+title,
                 f"GEMMA LMM    /    {info['Role']}    /    N = {info['N']}    /    {len(prob):,} valid tests    /    {d.rules['pcs']} PCs",
                 12,8.8 if show_detail else 6.2)
    n = len(ordered)
    ranks = np.unique(np.r_[np.arange(min(n,1000)),np.linspace(0,n-1,min(n,4000),dtype=int)])
    xq,yq = -np.log10((ranks+.5)/n),-np.log10(ordered[ranks])
    levels = [(.555,.258,None),(.132,.258,detail)] if show_detail else [(.20,.565,None)]
    for bottom,height,zoom in levels:
        ax = fig.add_axes([.074,bottom,.575,height])
        qq = fig.add_axes([.743,bottom,.226,height])
        offset,ticks,names = 0,[],[]
        for i,(c,r) in enumerate(d.chr.items()):
            length = int(r["Length"])
            ids = pos[:,0]==int(c)
            if ids.any():
                x = pos[ids,1]+offset
                ax.scatter(x,y[ids],s=8 if len(y)<20000 else 1.25,c=("#106E5B","#629DB2")[i%2],
                           edgecolors="none",rasterized=True)
                strong = prob[ids]<=trait_p
                if strong.any():
                    ax.scatter(x[strong],y[ids][strong],color="#C76A28",s=15,edgecolors="none",zorder=3,rasterized=True)
            ticks.append(offset+length/2)
            names.append(c)
            offset+=length
        stride = max(1,(len(names)+19)//20)
        ax.set_xticks(ticks[::stride],names[::stride])
        ax.set(xlim=(0,offset),ylim=(0,zoom or max(y.max(),-np.log10(study_p))*1.1),
               xlabel="Chromosome ID",ylabel="Observed -log10(P)")
        ax.axhline(-np.log10(trait_p),ls="--",lw=1,c="#AE742C",label="Trait threshold")
        if study_p<trait_p:
            ax.axhline(-np.log10(study_p),ls=":",lw=1.4,c="#903444",label="Study threshold")
        if zoom is None:
            ax.legend(loc="lower left",bbox_to_anchor=(-.015,1.005),frameon=False,ncol=2)
        else:
            ax.set_title(f"Detail    /    Background up to {zoom:.1f} on the vertical axis",loc="left",fontsize=10,pad=9)
        qq.plot([0,xq[0]],[0,xq[0]],color="#92A6A3",lw=1,ls="--")
        qq.scatter(xq,yq,s=9,c="#126F5B",edgecolors="none",rasterized=True)
        qq.set(xlim=(0,1.06*xq[0]),ylim=(0,zoom or max(xq[0],yq[0])*1.07),
               xlabel="Expected -log10(P)",ylabel="Observed -log10(P)")
        qq.set_title(f"QQ    /    lambda GC = {gc:.3f}" if zoom is None else "QQ    /    Detail",loc="left",fontsize=10,pad=9)
        for panel in (ax,qq):
            panel.grid(axis="y",color="#E5EEEB",linewidth=.7)
    fig.text(.074,.035,"Effect allele ALT     /     Thresholds use the predeclared SNP and trait counts.     /     QQ points are sampled by rank.",
             fontsize=8.5,color="#526966")
    save_figure(fig,path)
    return gc


def collect(path,d,trait,expected):
    counts,by_chr = Counter(),Counter()
    positions = np.empty((d.m,2),dtype=np.int64)
    probs = np.empty(d.m)
    previous,best,hits = (0,0),None,[]
    with gzip.open(path,"rt") as f:
        table = csv.DictReader(f,delimiter="\t")
        if table.fieldnames!=STAT:
            raise ValueError("06B 全表字段不符")
        for row in table:
            c,p = row["Chrom_ID"],int(row["Position"])
            key = (int(c),p)
            if (c not in d.chr or p<1 or p>int(d.chr[c]["Length"]) or key<=previous
                    or row["Marker"]!=f"{c}:{p}:{row['REF']}:{row['ALT']}" or None in row or None in row.values()):
                raise ValueError("06B 标记顺序或字段不一致")
            previous = key
            by_chr[c]+=1
            counts["Scoped"]+=1
            status = row["Status"]
            if status!="OK":
                if row["Scope"]!="NONE":
                    raise ValueError("过滤或无效位点混入显著结果")
                if status=="INVALID_STAT":
                    counts["Invalid"]+=1
                    counts["Tested"]+=1
                else:
                    label = {"MAF":"MAF","MISSING":"Missing","MONOMORPHIC":"Monomorphic","COLLINEAR":"Collinear"}[status]
                    counts[label]+=1
                    counts["Filtered"]+=1
                continue
            prob = float(row["P"])
            if not 0<prob<=1 or row["Scope"]!=threshold(d.plan[trait],prob):
                raise ValueError("06B 的 P 值或阈值标签不符")
            i = counts["Valid"]
            positions[i],probs[i] = key,prob
            counts["Valid"]+=1
            counts["Tested"]+=1
            if best is None or prob<float(best["P"]):
                best = row
            if row["Scope"]!="NONE":
                hits.append(row)
                counts["Trait_Hits"]+=1
                counts["Study_Hits"]+=row["Scope"]=="STUDY"
    if (best is None or counts["Scoped"]!=d.m or any(counts[k]!=int(expected[k]) for k in COUNTS)
            or any(by_chr[c]!=int(r["SNPs"]) for c,r in d.chr.items())):
        raise ValueError("06B 表中位点总数、染色体或分类计数不符 "+trait)
    return positions[:counts["Valid"]],probs[:counts["Valid"]],best,hits


def summarize(item):
    """按性状并行核对和绘图，不跨进程传回整张逐位点表。"""
    d,trait,expected,src,output = item
    if expected["N"]!=d.plan[trait]["N"] or int(expected["PCs"])!=d.rules["pcs"]:
        raise ValueError("模型有效样本或 PC 数与计划不同")
    positions,prob,best,hits = collect(src,d,trait,expected)
    gc = plots(d,trait,positions,prob,output)
    return best,hits,gc


def run(task):
    d = Design(task,need_genotypes=False)
    scans = unique(records(task.read("06B","summary","summary.tsv")),"Trait_ID")
    if list(scans)!=d.traits:
        raise ValueError("06B 提交性状与 06A 计划不同")
    folder = task.out/"figures"
    folder.mkdir()
    files,items = {},[]
    for trait,expected in scans.items():
        if expected["Status"]!="OK":
            continue
        src = task.read("06B","stats_"+trait,f"traits/{trait}/statistics.tsv.gz")
        output = folder/(trait+".pdf")
        files["plot_"+trait] = output
        items.append((d,trait,expected,src,output))
    results = dict(zip((item[1] for item in items),per_trait(summarize,items,task.jobs),strict=True))
    all_hits,leads,summary = [],[],[]
    for trait,plan in d.plan.items():
        base = list(plan.values())
        if trait not in results:
            state = scans[trait]["Status"] if trait in scans else plan["Use"]
            summary.append([*base,*(["NA"]*10),state])
            continue
        expected = scans[trait]
        best,hits,gc = results.pop(trait)
        signals = list(regions(hits,d.chr,task.cfg))
        all_hits.extend([row[k] for k in STAT] for row in hits)
        leads.extend([trait,*r] for r in signals)
        summary.append([*base,*(expected[k] for k in ("Tested","Valid","Invalid","Filtered","Trait_Hits","Study_Hits")),
                        best["Marker"],best["P"],gc,len(signals),"OK"])
    extra = "Tested Valid Invalid Filtered Trait_Hits Study_Hits Best_Marker Min_P Lambda_GC Regions Status".split()
    save(task.out/"summary.tsv",list(next(iter(d.plan.values())))+extra,summary)
    save(task.out/"hits.tsv",STAT,all_hits)
    save(task.out/"leads.tsv","Trait_ID Region Chrom_ID VCF_Chrom Start End Hits Lead Position Beta P Scope",leads)
    study = sum(int(r["Study_Hits"]) for r in scans.values() if r["Status"]=="OK")
    tested = len(items)
    note = (f"性状内显著 {len(all_hits):,} 条性状与位点组合，其中研究级显著 {study:,} 条。"
            f"按位置归并为 {len(leads):,} 个区间。" if tested else
            "NO_VALID_TRAIT　无可用的主检验，无法判断是否有显著位点。")
    task.save(f"有效性状 {tested}/{len(scans)} 个。其余性状的原因见 summary.tsv。{note}"
              "\n\n每个性状的分母为全部面板标记数，研究级再乘同角色全部性状数。"
              "零命中保留表头。λGC 仅作诊断，未修改任何 P 值。区间按 1 起始闭坐标报告，"
              "同一染色体按区间之间未覆盖的碱基数归并。区间数不能作为独立因果信号数。",
              summary=task.out/"summary.tsv",hits=task.out/"hits.tsv",leads=task.out/"leads.tsv",**files)


if __name__=="__main__":
    run(stage("06C"))
