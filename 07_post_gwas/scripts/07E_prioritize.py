"""07E。按已选模型、收敛主窗及注释排序。输出 top_candidates.tsv 和所有边界同分。"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.study_workers import ordered
from common.files import records, save, unique
from collections import defaultdict
from decimal import Decimal

from common.candidate_tables import REGION,WINDOW,index,key,read_gz,write_rows
from gene_evidence import (association,fine_stats,functional_hits,gene_annotations,localized,
                           rice_scores,select)

COLUMNS=("Trait_ID Region_ID Gene_ID CHR VCF_Chrom Start End Strand Window_Start Window_End "
         "Evidence_Tier Rep_SNP InterChr_LD_Status Independent_Validation_Status Known_Gene_Overlap "
         "Is_TE Mapping_Status Mode Rank Selected Score Dim1 Dim2 Dim3 Dim4 Max_PIP In_CS "
         "Covering_Windows Evidence_Window SuSiE_Window_Status Cross_Window_PIP_Note "
         "MAGMA_P MAGMA_BH MAGMA_Status Functional_Model High_Mod_SNPs Valid_Functional_Ps "
         "Functional_Status Min_Functional_P RicePilaf_Rank RicePilaf_Score RicePilaf_Window").split()


def gene_row(cfg,q,g,windows,m,func,values,summary,groups,rice,te,mapping,known,mode):
    t,region=key(q,REGION)
    gene=g["Gene_ID"]
    lo,hi=int(g["Window_Start"]),int(g["Window_End"])
    active=[w for w in windows if int(w["Start"])<=hi and int(w["End"])>=lo]
    if not active:
        raise ValueError("候选区域缺少相应的窗口 "+gene)
    win,status,pip,cs,d1,note=localized(lo,hi,active,summary,groups,cfg["pip_min"])
    d2="NA"
    if m["Status"]=="OK":
        p=Decimal(m["P"])
        if not p.is_finite() or not 0<p<=1:
            raise ValueError("MAGMA 有效 P 值错误 "+gene)
        d2=int(p<Decimal(str(cfg["magma_p_max"])))
    variants={v for v,(c,pos) in func.items() if c==g["CHR"] and lo<=pos<=hi
              and int(q["Start"])<=pos<=int(q["End"])}
    valid=[values[v] for v in variants if values[v] is not None]
    if not variants:
        reason,d3="NO_HIGH_MODERATE",0
    elif not valid:
        reason,d3="NO_VALID_P","NA"
    else:
        reason="OK" if len(valid)==len(variants) else "PARTIAL"
        d3=int(min(valid)<Decimal(str(cfg["functional_p_max"])))
    rank,points,rw=rice.get((t,region,gene),("NA","NA","NA"))
    if rank!="NA":
        points=-points
        d4=int(rank<=cfg["ricepilaf_top_n"] and points>=cfg["ricepilaf_min_score"])
    else:
        d4="NA"
    dims=[d1,d2,d3,d4] if not te else ["NA"]*4
    total=sum(v for v in dims if v!="NA") if not te else "NA"
    overlap=("YES" if gene in known else "NO") if known is not None else "NOT_RECORDED"
    return dict(Trait_ID=t,Region_ID=region,**g,Evidence_Tier=q["Evidence_Tier"],Rep_SNP=q["Rep_SNP"],
        InterChr_LD_Status=q["InterChr_LD_Status"],Independent_Validation_Status=q["Independent_Validation_Status"],
        Known_Gene_Overlap=overlap,Is_TE="YES" if te else "NO",Mapping_Status=mapping,Mode=mode,
        Rank="NA",Selected=0,Score=total,**dict(zip(("Dim1","Dim2","Dim3","Dim4"),dims)),
        Max_PIP=pip,In_CS=cs,Covering_Windows=",".join(w["Window_ID"] for w in active),
        Evidence_Window=win,SuSiE_Window_Status=status,Cross_Window_PIP_Note=note,
        MAGMA_P=m["P"],MAGMA_BH=m["BH_Trait"],MAGMA_Status=m["Status"],
        Functional_Model=cfg["source_model"],High_Mod_SNPs=len(variants),Valid_Functional_Ps=len(valid),
        Functional_Status=reason,Min_Functional_P=min(valid,default="NA"),
        RicePilaf_Rank=rank,RicePilaf_Score=points,RicePilaf_Window=rw)


def run(task):
    # 不允许在同一批次内混用不同性状集合、面板或基因范围。
    model="06K" if task.cfg["source_model"]=="rmvp_mlm" else "06B"
    design=task.read("07B","design_table")
    for step in ("07A","07C",model):
        if task.read(step,"design_table")!=design:
            raise ValueError("07E 上游引用了不同的性状设计 "+step)
    for step in ("07A","07C","07D"):
        if task.read(step,"export_table")!=task.read("07B","export_table"):
            raise ValueError("07E 发现面板不一致")
    regions=index(records(task.read("07B","regions","regions.tsv")),REGION)
    windows=index(records(task.read("07B","windows","windows.tsv")),WINDOW)
    by_region=defaultdict(list)
    for k,w in sorted(windows.items()):
        by_region[k[:2]].append(w)
    wanted={k for k,r in regions.items() if r["Evidence_Tier"] in ("Tier 1","Tier 2")}
    if wanted!=by_region.keys():
        raise ValueError("区间和精细定位窗口未对齐")
    summary,groups=fine_stats(task,windows)
    use,rice=rice_scores(task,windows)
    mode="4D" if use else "3D"
    coords=unique(records(task.read("07A","gene_loc","gene_loc.tsv")),"Gene_ID")
    source=unique(records(task.read("02E","annotations","annotations.tsv")),"Gene_ID")
    by_chr=defaultdict(list)
    for gene,g in coords.items():
        original=source[gene]
        if (g["CHR"]!=original["Chrom_ID"] or any(g[f]!=original[f] for f in ("Start","End","Strand"))):
            raise ValueError("07A 基因坐标不一致 "+gene)
        by_chr[g["CHR"]].append(g)
    te,aliases,known,mapping=gene_annotations(task,coords)
    mapping_status={g:code for g,ids,code in mapping}
    func=functional_hits(task,aliases)
    active=defaultdict(list)
    for k in sorted(wanted):
        q=regions[k]
        for g in by_chr[q["CHR"]]:
            if int(g["Window_Start"])<=int(q["End"]) and int(g["Window_End"])>=int(q["Start"]):
                active[k].append(g)
    need={(k[0],g["Gene_ID"]) for k in wanted for g in active[k]}
    magma=index((r for r in read_gz(task.read("07A","genes","magma_genes.tsv.gz"))
                 if (r["Trait_ID"],r["Gene_ID"]) in need),("Trait_ID","Gene_ID"))
    if magma.keys()!=need:
        raise ValueError("MAGMA 记录未覆盖所有候选")
    result,chosen,ties,empty=[],[],[],[]
    def evaluate(trait):
        result,chosen,ties,empty=[],[],[],[]
        targets=sorted(k for k in wanted if k[0]==trait)
        variants={v for k in targets for g in active[k] for v in func[g["Gene_ID"]]}
        values=association(task,trait,variants) if variants else {}
        for k in targets:
            rows=[]
            for g in active[k]:
                gene=g["Gene_ID"]
                rows.append(gene_row(task.cfg,regions[k],g,by_region[k],magma[trait,gene],func[gene],
                    values,summary,groups,rice,te[gene],mapping_status[gene],known,mode))
            all_rows,top,boundary=select(rows,task.cfg["top_n"])
            result.extend(all_rows)
            chosen.extend(top)
            ties.extend(boundary)
            if not top:
                empty.append("/".join(k))
        return result,chosen,ties,empty
    for genes,selected,boundaries,missing in ordered(task,evaluate,sorted({t for t,_ in wanted})):
        result.extend(genes)
        chosen.extend(selected)
        ties.extend(boundaries)
        empty.extend(missing)
    index(chosen)
    files={}
    for alias,name,rows in (("all_genes","all_genes.tsv.gz",result),("top","top_candidates.tsv",chosen),
                            ("ties","cutoff_ties.tsv",ties)):
        files[alias]=task.out/name
        write_rows(files[alias],COLUMNS,rows)
    files["mapping"]=task.out/"gene_id_mapping.tsv"
    save(files["mapping"],"Gene_ID Alternate_IDs Status",mapping)
    task.save(f"{mode}。{len(wanted)} 个 Tier 1/2 区间，{len(result)} 条基因记录，"
              f"{len(chosen)} 条入选。边界同分 {len(ties)} 条。零入选区间 {', '.join(empty) or '无'}。"
              "按总分、主窗 PIP、MAGMA 原始 P、可用 RicePilaf 分数和 ID 排名。"
              "未估计项单列 NA，仅累计已获证据。已知基因重叠不等于独立验证。",**files)


if __name__=="__main__":
    run(stage("07E"))
