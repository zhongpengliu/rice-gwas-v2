"""06G 可选。接收同一参考的已整理基因坐标，独立做基因统计和区间证据核对。"""
from bisect import bisect_left,bisect_right
from collections import defaultdict
import csv
import re
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,finish,records,receive,save,unique,content
from common.settings import load_yaml,identifier
from common.regions import local
from common.paths import required_file
from common.tools import tool,plink
from common.bed import samples

GENE="Reference_ID Assembly Chrom_ID Start End Strand Gene_ID Symbol RAP_ID".split()
COLUMNS = (
    "# Orthologs",
    "# QTL Analyses",
    "# PubMed Article IDs",
    "# Modules",
    "# Enriched Modules",
    "# Gene Ontology Terms",
    "# Enriched Gene Ontology Terms",
    "# Trait Ontology Terms",
    "# Enriched Trait Ontology Terms",
    "# Plant Ontology Terms",
    "# Enriched Plant Ontology Terms",
    "# Pathways",
    "# Enriched Pathways (Over-Representation)",
    "# Enriched Pathways (Pathway-Express)",
    "# Enriched Pathways (SPIA)",
)


def expand(start,end,strand,up,down,length):
    if not 1<=start<=end<=length or strand not in ("+","-") or min(up,down)<0:
        raise ValueError("基因位置、链方向或侧翼错误")
    left,right=(up,down) if strand=="+" else (down,up)
    return max(1,start-left),min(length,end+right)


def genes(path,reference,lengths,up,down):
    rows=unique(records(path),"Gene_ID")
    if not rows:
        raise ValueError("基因坐标表为空")
    for key,r in rows.items():
        if (list(r)!=GENE or not identifier(key) or r["Reference_ID"]!=reference["reference_id"]
                or r["Assembly"]!=reference["assembly"] or r["Chrom_ID"] not in lengths):
            raise ValueError("基因表的字段、编号或参考来源不符 "+key)
        if r["RAP_ID"] and not re.fullmatch(r"Os[0-9]{2}g[0-9]+",r["RAP_ID"]):
            raise ValueError("不能把其他命名空间的别名当作 RAP_ID "+key)
        r["Start"],r["End"]=int(r["Start"]),int(r["End"])
        r["Lo"],r["Hi"]=expand(r["Start"],r["End"],r["Strand"],up,down,lengths[r["Chrom_ID"]])
    return rows


def pilaf(path,overlap,assembly):
    if not path:
        return {}
    if assembly!="MSU7":
        raise ValueError("该 RicePilaf 接口只接受 MSU7 参考")
    values={}
    with path.open(encoding="utf-8-sig",newline="") as stream:
        reader=csv.reader(stream,delimiter="\t")
        if next(reader,None)!=["Chrom_ID","Start","End","Gene",*COLUMNS]:
            raise ValueError("RicePilaf 分项表头不符")
        for row in reader:
            if len(row)!=len(COLUMNS)+4 or not all(re.fullmatch(r"\d+",v) for v in row[4:]):
                raise ValueError("RicePilaf 分项不能缺失、为负或无法解析")
            key=tuple(row[:4])
            if key in values or not re.fullmatch(r"LOC_Os[0-9]{2}g[0-9]+",key[3]):
                raise ValueError("RicePilaf 基因编号重复或不属于 MSU 命名空间")
            values[key]=sum(map(int,row[4:]))
    if set(values)!=overlap:
        raise ValueError("RicePilaf 返回与区间基因集合不一致，不得把缺失解释为零分")
    return values


def magma(out,d,stats,annotation):
    # 先按链方向在 bp 层面截到实际序列，禁止在 MAGMA 内再次按整数 kb 扩展。
    positions=defaultdict(list)
    with (out/"snp.loc").open("x") as snp,(out/"p_values.txt").open("x") as p:
        print("SNP P",file=p)
        for row in records(stats):
            if row["Status"]!="OK":
                continue
            chrom,pos=row["Chrom_ID"],int(row["Position"])
            positions[chrom].append(pos)
            print(row["Marker"],chrom,pos,file=snp)
            print(row["Marker"],row["P"],file=p)
    lookup={}
    with (out/"gene.loc").open("x") as f:
        for j,(gene,row) in enumerate(annotation.items(),1):
            c,lo,hi=row["Chrom_ID"],row["Lo"],row["Hi"]
            count=bisect_right(positions[c],hi)-bisect_left(positions[c],lo)
            if count:
                lookup[str(j)]=(gene,c,lo,hi,count)
                print(j,c,lo,hi,row["Strand"],file=f)
    if not lookup:
        return {}
    with (out/"samples.txt").open("x") as f:
        for s,ok in zip(d.ids,d.use,strict=True):
            if ok:
                print(s,s,file=f)
    prefix=out/"observed"
    plink(d.prefix,len(d.lengths),["--keep",out/"samples.txt","--make-bed"],prefix,"gwas")
    if samples(prefix)!=[s for s,ok in zip(d.ids,d.use,strict=True) if ok]:
        raise ValueError("基因检验材料不匹配")
    tool("gwas",["magma","--annotate","nonhuman","window=0,0","--snp-loc","snp.loc",
                 "--gene-loc","gene.loc","--out","assigned"],out,"annotation.log")
    tool("gwas",["magma","--bfile",prefix,"--gene-annot","assigned.genes.annot",
                 "--pval","p_values.txt",f"N={d.n}","--out","model"],out,"magma.log")
    result={}
    with (out/"model.genes.out").open() as f:
        lines=(line.split() for line in f if line.strip() and not line.startswith("#"))
        header=next(lines)
        for values in lines:
            row=dict(zip(header,values,strict=True))
            key=row["GENE"]
            if key not in lookup:
                raise ValueError("MAGMA 返回重复或未知基因")
            gene,c,lo,hi,count=lookup.pop(key)
            p=float(row["P"])
            if (row["CHR"]!=c or int(row["N"])!=d.n or not 0<p<=1
                    or int(row["START"])!=lo or int(row["STOP"])!=hi or not 1<=int(row["NSNPS"])<=count):
                raise ValueError("MAGMA 的位置、样本、SNP 数或 P 值不合格 "+gene)
            result[gene]=[int(row["NSNPS"]),p]
    if lookup:
        raise ValueError("有可检验标记的基因缺行")
    return result


def run(root,study_id,run,region_run,gene_table,upstream_bp,downstream_bp,ricepilaf,skip_magma):
    out=fresh(location(root,"studies",study_id,"06G",run))
    r=location(root,"studies",study_id,"06D",region_run)
    d,fit,_,loci=local(root,study_id,r)
    files=receive(root,d.folder,study_id,"study","reference_table")
    rid=load_yaml(files["study"])["reference_id"]
    reference=required_file(root,"references/"+rid+"/reference.yaml")
    ref_items=unique(records(files["reference_table"]),"Name")
    if content(reference)!=ref_items["reference"]["Content_ID"]:
        raise ValueError("参考声明已变更")
    source=required_file(root,gene_table)
    assembly=load_yaml(reference)
    annotation=genes(source,assembly,d.lengths,upstream_bp,downstream_bp)
    found=defaultdict(list)
    overlaps=set()
    for locus in loci:
        left,right=int(locus["Start"]),int(locus["End"])
        for name,g in annotation.items():
            if g["Chrom_ID"]==locus["Chrom_ID"] and g["Start"]<=right and g["End"]>=left:
                found[locus["Region"]].append(name)
                overlaps.add((g["Chrom_ID"],str(left),str(right),name))
    extra={}
    if ricepilaf:
        extra["ricepilaf"]=required_file(root,ricepilaf)
    scores=pilaf(extra.get("ricepilaf"),overlaps,assembly["assembly"])
    state="NOT_REQUESTED" if skip_magma else "TOO_FEW_SAMPLES" if d.n<50 else "OK"
    results=magma(out,d,fit["statistics"],annotation) if state=="OK" else {}
    save(out/"genes.tsv","Gene_ID Symbol RAP_ID Chrom_ID Start End Strand Analysis_Start Analysis_End NSNPS P Status",
         ([gene,g["Symbol"],g["RAP_ID"],g["Chrom_ID"],g["Start"],g["End"],g["Strand"],g["Lo"],g["Hi"],
           *results.get(gene,["NA","NA"]),state if state!="OK" or gene in results else "NO_VALID_MARKERS"]
          for gene,g in annotation.items()))
    table=[]
    for locus in loci:
        label=locus["Region"]
        for gene in found[label]:
            score=scores.get((locus["Chrom_ID"],locus["Start"],locus["End"],gene))
            why="NOT_REQUESTED" if score is None else "ZERO" if score==0 else "SCORED"
            table.append([label,gene,annotation[gene]["Symbol"],annotation[gene]["RAP_ID"],
                          results.get(gene,[None,"NA"])[1],why,score if score is not None else "NA"])
    save(out/"overlap.tsv","Region Gene_ID Symbol RAP_ID MAGMA_P RicePilaf_Status RicePilaf_Total",table)
    save(out/"coverage.tsv","Region Genes RicePilaf_Status",
         ([l["Region"],len(found[l["Region"]]),"NO_REFERENCE_GENES" if not found[l["Region"]] else
          "CHECKED" if ricepilaf else "NOT_REQUESTED"] for l in loci))
    note=(f"{d.trait}，{len(annotation)} 个外部坐标，{len(table)} 个区间与基因对应。"
          f"按链方向上游 {upstream_bp} bp、下游 {downstream_bp} bp。MAGMA 状态 {state}，"
          f"{len(results)} 个基因有原始 P 值，未作基因层多重校正。区间重叠按基因本体。"
          "没有把不同来源的指标合并成分数。RicePilaf 仅核对外部提供的完整分项。")
    finish(root,out,study_id,note,dict(extra,genes=out/"genes.tsv",overlap=out/"overlap.tsv",
           coverage=out/"coverage.tsv",gene_table=source,region_table=r/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--region-run",required=True)
    p.add_argument("--gene-table",required=True,help="数据根下的基因坐标表，不读取原始注释")
    p.add_argument("--upstream-bp",type=int,default=2000)
    p.add_argument("--downstream-bp",type=int,default=1000)
    p.add_argument("--ricepilaf",help="可选，数据根下的 MSU7 区间全基因分项表")
    p.add_argument("--skip-magma",action="store_true")
    run(**vars(p.parse_args()))
