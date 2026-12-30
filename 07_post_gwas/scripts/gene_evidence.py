"""07E。先按基因坐标确定主窗，再读该窗口内的 PIP。缺证据用 NA，身份不符停止。"""
from collections import defaultdict
from decimal import Decimal
from urllib.parse import unquote
import gzip
import math
import re

from common.files import records
from common.annotations import functional_mode
from common.candidate_tables import WINDOW,index,key,read_gz


def gene_annotations(task,coords):
    path=task.read("02E","gff3")
    te={}
    with (gzip.open if path.suffix in (".gz",".bgz") else open)(path,"rt",encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            row=line.rstrip().split("\t")
            if row[2]=="gene":
                attrs=dict(x.split("=",1) for x in row[8].split(";") if "=" in x)
                gene=unquote(attrs["ID"])
                note=" ".join(unquote(v) for k,v in attrs.items() if k.lower() in
                              ("note","description","product","gene_biotype","biotype","class","name"))
                te[gene]=bool(re.search(r"transposon|ty1[-_]copia|ty3[-_]gypsy|transposable[_ ]element",note,re.I))
    mapping=defaultdict(set)
    reverse=defaultdict(set)
    if "gene_map" in task.tables["02E"]:
        for r in records(task.read("02E","gene_map")):
            mapping[r["Gene_ID"]].add(r["Alternate_ID"])
            reverse[r["Alternate_ID"]].add(r["Gene_ID"])
    # 部分 SnpEff 数据库去掉 GFF3 的 gene: 前缀。只在一一对应时允许。
    aliases={g:g for g in coords}
    for g in coords:
        short=g.removeprefix("gene:")
        if aliases.setdefault(short,g)!=g:
            raise ValueError("GFF3 基因 ID 去前缀后冲突 "+g)
    status={}
    for g in coords:
        names=mapping[g]
        if len(names)==1 and len(reverse[next(iter(names))])==1 and not names.intersection(aliases):
            status[g]="ONE_TO_ONE"
            aliases[next(iter(names))]=g
        else:
            status[g]="AMBIGUOUS" if names else "NO_MAPPING"
    known=None
    flags={r["Resource"]:r["Status"] for r in records(task.read("02E","compatibility"))}
    if flags.get("known_genes")=="MATCH":
        from common.settings import load_yaml
        cfg=load_yaml(task.read("02E","annotation_manifest"))["known_genes"]
        column=cfg.get("id_column","Gene_ID") if isinstance(cfg,dict) else "Gene_ID"
        known={aliases[r[column]] for r in records(task.read("02E","known_genes")) if r[column] in aliases}
    report=[(g,",".join(sorted(mapping[g])) or "NA",status[g]) for g in sorted(coords)]
    return te,aliases,known,report


def choose_window(lo,hi,windows):
    """窗口次序按 07B 生成的原始序号。真实区间边缘不属于人工切口。"""
    if not windows:
        return None
    mid=(lo+hi)/2
    def priority(w):
        start,end=int(w["Start"]),int(w["End"])
        left=mid-start if int(w["Cut_Left"]) else math.inf
        right=end-mid if int(w["Cut_Right"]) else math.inf
        return (-min(left,right),abs(mid-(start+end)/2),int(w["Window_ID"].rsplit("_W",1)[1]))
    return min(windows,key=priority)


def fine_stats(task,windows):
    summary=index(records(task.read("07C","summary","susie_summary.tsv")),WINDOW)
    if summary.keys()!=windows.keys():
        raise ValueError("07C 窗口与 07B 不一致")
    groups=defaultdict(dict)
    expected=set()
    for w,s in summary.items():
        if (any(s[f]!=windows[w][f] for f in ("CHR","Start","End","Cut_Left","Cut_Right"))
                or s["Score_Eligible"] not in ("0","1")
                or (s["Score_Eligible"]=="1")!=(s["Status"]=="CONVERGED")):
            raise ValueError("窗口身份或收敛状态冲突 "+str(w))
    for r in read_gz(task.read("07C","pips","susie_pips.tsv.gz")):
        w=key(r,WINDOW)
        pos,pip=int(r["POS"]),float(r["PIP"])
        s=summary[w]
        if (s["Score_Eligible"]!="1" or not 0<=pip<=1 or not int(s["Start"])<=pos<=int(s["End"])
            or r["Variant_ID"]!=":".join([s["CHR"],r["POS"],r["REF"],r["ALT"]]) or pos in groups[w]):
            raise ValueError("PIP 来源或范围错误 "+str(w))
        groups[w][pos]=(pip,r["CS"]!="NA")
        if r["CS"]!="NA":
            expected.update((w,cs,r["Variant_ID"]) for cs in r["CS"].split(","))
    observed=[(key(r,WINDOW),r["CS"],r["Variant_ID"]) for r in
              records(task.read("07C","credible_sets","credible_sets.tsv"))]
    if len(observed)!=len(expected) or set(observed)!=expected:
        raise ValueError("PIP 表与可信集成员不同")
    for w,s in summary.items():
        if s["Score_Eligible"]=="1" and len(groups[w])!=int(s["Model_SNPs"]):
            raise ValueError("已收敛窗口 PIP 行数不全 "+str(w))
    return summary,groups


def localized(lo,hi,windows,summary,groups,limit):
    eligible=[w for w in windows if summary[key(w,WINDOW)]["Score_Eligible"]=="1"]
    main=choose_window(lo,hi,eligible)
    def stats(w):
        rows=[v for pos,v in groups.get(key(w,WINDOW),{}).items() if lo<=pos<=hi]
        if not rows:
            return "NA","NA","NA"
        pip=max(p for p,_ in rows)
        cs=any(in_cs for _,in_cs in rows)
        return pip,int(cs),int(cs or pip>=limit)
    if main is None:
        return "NA","NO_CONVERGED_WINDOW","NA","NA","NA","NO_CONVERGED_WINDOW"
    pip,cs,d1=stats(main)
    note="SINGLE_WINDOW" if len(eligible)==1 else "CONSISTENT"
    other=[]
    for w in eligible:
        p,c,d=stats(w)
        if d!=d1:
            other.append(f"{w['Window_ID']} PIP={p} CS={c}")
    status="ALL_CONVERGED" if len(windows)==len(eligible) else "PARTIAL_UNCONVERGED"
    if pip=="NA":
        status="NO_SNPS"
    if other:
        note="DISCORDANT_DIM1("+",".join(other)+")"
    return main["Window_ID"],status,pip,cs,d1,note


def rice_scores(task,windows):
    from common.settings import embedded
    cfg=embedded(task.read("07D","report","report.md"))
    flags={r["Resource"]:r["Status"] for r in records(task.read("02E","compatibility"))}
    use=functional_mode(flags,cfg["ricepilaf"])=="COMPATIBLE_4D"
    qc=index(records(task.read("07D","window_qc","window_qc.tsv")),WINDOW)
    if qc.keys()!=windows.keys():
        raise ValueError("RicePilaf 窗口未全部交付")
    scores=defaultdict(dict)
    for r in records(task.read("07D","scores","ricepilaf_scores.tsv")):
        w,g=key(r,WINDOW),r["Gene_ID"]
        if w not in qc or g in scores[w] or int(r["Score"])<0:
            raise ValueError("RicePilaf 记录缺失或重复")
        scores[w][g]=(int(r["Rank"]),int(r["Score"]))
    best={}
    for w,r in qc.items():
        a,n=int(r["Reference_Genes"]),int(r["Scored_Genes"])
        ranked=sorted(scores[w],key=lambda g:(-scores[w][g][1],g))
        if (len(ranked)!=n or n!=(a if use else 0)
            or r["Mode"]!=("COMPATIBLE_4D" if use else "DISABLED_3D")
            or r["Status"]!=(("SCORED" if a else "NO_REFERENCE_GENES") if use else "DISABLED_3D")):
            raise ValueError("RicePilaf 返回异常空表或计数不符 "+str(w))
        for i,g in enumerate(ranked,1):
            rank,points=scores[w][g]
            if rank!=i:
                raise ValueError("RicePilaf 排名断档")
            name=(*w[:2],g)
            best[name]=min(best.get(name,(math.inf,0,"")),(rank,-points,w[2]))
    return use,best


def functional_hits(task,aliases):
    genes=defaultdict(dict)
    for r in read_gz(task.read("07D","functional","functional_variants.tsv.gz")):
        if r["Impact"] not in ("HIGH","MODERATE"):
            continue
        gene=r["Gene_ID"]
        target=aliases.get(gene) or aliases.get(gene.removeprefix("gene:"))
        if target is None:
            raise ValueError(f"功能变异无法唯一对应参考基因 {gene}，请核实 02E 映射")
        v=r["Variant_ID"]
        if v!=":".join(r[k] for k in ("CHR","POS","REF","ALT")):
            raise ValueError("功能变异键错误 "+v)
        genes[target][v]=(r["CHR"],int(r["POS"]))
    return genes


def association(task,trait,variants):
    """只保留目标变异的有效 P。全表按性状流式读取，避免加载全基因组矩阵。"""
    step="06K" if task.cfg["source_model"]=="rmvp_mlm" else "06B"
    name=task.read(step,"stats_"+trait,f"traits/{trait}/statistics.tsv.gz")
    result={}
    for r in read_gz(name):
        v=r["Variant_ID"]
        if v not in variants:
            continue
        if (v in result or v!=":".join(r[k] for k in ("CHR","POS","REF","ALT"))
            or r["Trait_ID"]!=trait or r["Model"]!=("RMVP_MLM" if step=="06K" else "GEMMA")):
            raise ValueError(f"{step} 功能变异或性状不符 {trait} {v}")
        p=Decimal(r["P"]) if r["Status"]=="OK" else None
        if p is not None and not (p.is_finite() and 0<p<=1):
            raise ValueError("关联 P 值非法 "+v)
        result[v]=p
    if variants!=result.keys():
        raise ValueError(f"{step} 缺少功能变异记录 {trait}")
    return result


def order(row):
    def desc(value):
        return -float(value) if value!="NA" else 1.
    p=row["MAGMA_P"]
    return (-row["Score"],desc(row["Max_PIP"]),Decimal(p) if p!="NA" else Decimal(2),
            desc(row["RicePilaf_Score"]),row["Gene_ID"])


def select(rows,top):
    eligible=sorted([r for r in rows if r["Is_TE"]=="NO"],key=order)
    extra=[r for r in rows if r["Is_TE"]!="NO"]
    ties=[]
    for i,r in enumerate(eligible,1):
        r["Rank"]=i
        r["Selected"]=int(i<=top)
    if len(eligible)>top and eligible[top]["Score"]==eligible[top-1]["Score"]:
        ties=[r for r in eligible if r["Score"]==eligible[top]["Score"]]
    return eligible+sorted(extra,key=lambda r:r["Gene_ID"]),eligible[:top],ties
