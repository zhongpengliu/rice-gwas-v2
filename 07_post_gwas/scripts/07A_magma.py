"""07A。独立读取 02E 基因坐标、03E 面板、06A 和 06B。先看 summary.tsv。"""
from array import array
from bisect import bisect_left, bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import math
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import MODEL_CPU, stage
from common.study_workers import ordered
from common.files import records, save, unique
from common.population import run_tool
from post_data import Panel

LOC = "Gene_ID CHR VCF_Chrom Start End Strand Window_Start Window_End"
SUMMARY = "Trait_ID N Input_Genes With_SNP Tested No_Marker Valid_SNPs BH_N Status"


def extend(start,end,strand,length,up,down):
    if strand not in ("+","-") or not 1<=start<=end<=length:
        raise ValueError("基因缺少明确链向或超出染色体范围")
    left,right = (up,down) if strand=="+" else (down,up)
    return max(1,start-left),min(length,end+right)


def genes(d):
    task = d.task
    task.read("02E","gff3")
    source = task.read("02E","annotations","annotations.tsv")
    entries = unique(records(source),"Gene_ID")
    result = {c:[] for c in d.chr}
    for gid,row in entries.items():
        c = row["Chrom_ID"]
        start,end = int(row["Start"]),int(row["End"])
        strand = row["Strand"]
        if c not in d.chr:
            raise ValueError("基因染色体不在 06A 清单 "+gid)
        left,right = extend(start,end,strand,d.limits[c],task.cfg["upstream_bp"],task.cfg["downstream_bp"])
        result[c].append([gid,c,d.names[c],start,end,strand,left,right])
    for values in result.values():
        values.sort(key=lambda x:(x[6],x[7],x[0]))
    return result


def bh(values):
    """每性状合并全部染色体后校正一次。未检验的基因没有 P 或 q。"""
    order = sorted(values,key=values.get)
    q = {}
    last = 1.
    for k in range(len(order),0,-1):
        gid = order[k-1]
        p = values[gid]
        if not 0<p<=1:
            raise ValueError("MAGMA 的 P 值无效或下溢，需要核查原始统计量")
        last = min(last,len(order)*p/k)
        q[gid] = last
    return q


def split_inputs(d,t,folder):
    positions = {c:array("q") for c in d.chr}
    with ExitStack() as files:
        outputs = {}
        for c in d.chr:
            sub = folder/c
            sub.mkdir()
            loc = files.enter_context((sub/"snp.loc").open("x"))
            pv = files.enter_context((sub/"p.tsv").open("x"))
            print("SNP","P",file=pv)
            outputs[c] = loc,pv
        for (c,key,pos,ref,alt),row in d.gemma(t):
            if row["Status"]!="OK":
                continue
            positions[c].append(pos)
            loc,pv = outputs[c]
            print(key,c,pos,file=loc)
            print(key,row["P"],file=pv)
    return positions


def chromosome(item):
    folder,c,group,pos,bed,n = item
    # 用内部编号交给 MAGMA，避免名称中的标点、同名转录本和数字前导零改变基因身份。
    expected = {}
    with (folder/"gene.loc").open("x") as f:
        for i,gene in enumerate(group):
            l,r = gene[-2:]
            count = bisect_right(pos,r)-bisect_left(pos,l)
            if count:
                code = f"g{i+1}"
                expected[code] = (gene[0],l,r,count)
                print(code,c,l,r,gene[5],file=f)
    if not expected:
        return {}
    def execute(name,args):
        run_tool("gwas",[*MODEL_CPU,"magma",*args,"--out",name],folder,folder/(name+".stdout"))
    # 上下游已经按链扩展，MAGMA 不再二次扩展。
    execute("assigned",["--annotate","nonhuman","window=0,0","--snp-loc","snp.loc","--gene-loc","gene.loc"])
    execute("score",["--bfile",bed.with_suffix(""),"--gene-annot","assigned.genes.annot","--pval","p.tsv",f"N={n}"])
    result = {}
    with (folder/"score.genes.out").open() as stream:
        data = (line.split() for line in stream if line.strip() and not line.startswith("#"))
        columns = next(data,[])
        if len(set(columns))!=len(columns) or not set("GENE CHR START STOP NSNPS N ZSTAT P".split())<=set(columns):
            raise ValueError("MAGMA 输出表头异常")
        for values in data:
            r = dict(zip(columns,values,strict=True))
            gid,l,stop,count = expected.pop(r["GENE"])
            if (r["CHR"]!=c or (int(r["START"]),int(r["STOP"]),int(r["N"]),int(r["NSNPS"]))!=(l,stop,n,count)
                    or not math.isfinite(float(r["ZSTAT"])) or not 0<float(r["P"])<=1):
                raise ValueError("MAGMA 基因位置、标记数、N 或统计值不符 "+gid)
            result[gid] = (count,r["ZSTAT"],float(r["P"]))
    if expected:
        raise ValueError(f"MAGMA 染色体 {c} 遗漏 {len(expected)} 个有标记的基因")
    return result


def run(task):
    d = Panel(task)
    by_chr = genes(d)
    rows = [gene for group in by_chr.values() for gene in group]
    save(task.out/"gene_loc.tsv",LOC,rows)
    summaries = []
    # 先按性状独立准备，只保留坐标。进程池关闭后才安排染色体作业。
    usable = [t for t in d.traits if int(d.plan[t]["N"])>=50 and d.main[t]["Status"]=="OK"]
    results = {t:{} for t in usable}
    with TemporaryDirectory(dir=task.out) as tmp:
        def prepare(t):
            part=Path(tmp)/t
            part.mkdir()
            return split_inputs(d,t,part)
        positions=ordered(task,prepare,usable)
        cases=[(Path(tmp)/t/c,c,by_chr[c],pos[c],d.bed,int(d.plan[t]["N"]))
               for t,pos in zip(usable,positions,strict=True) for c in d.chr]
        if cases:
            with ThreadPoolExecutor(max_workers=min(task.jobs,len(cases))) as pool:
                for j,(case,part) in enumerate(zip(cases,pool.map(chromosome,cases),strict=True),1):
                    results[case[0].parent.name].update(part)
                    if j%len(d.chr)==0:
                        print(f"MAGMA {j}/{len(cases)}",flush=True)
    del cases,positions
    with gzip.open(task.out/"magma_genes.tsv.gz","xt",compresslevel=4,newline="") as f:
        out = csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(("Trait_ID "+LOC+" N SNPs Z P BH_Trait Status").split())
        for t in d.traits:
            n = int(d.plan[t]["N"])
            status,found = d.main[t]["Status"],{}
            if n<50:
                status = "INSUFFICIENT_N"
            if status=="OK":
                found=results.pop(t)
                if not found:
                    status = "NO_TESTABLE_GENES"
            q = bh({gid:values[2] for gid,values in found.items()})
            tested = status in ("OK","NO_TESTABLE_GENES")
            for gene in rows:
                gid = gene[0]
                values = [*found[gid],q[gid],"OK"] if gid in q else [
                    0 if tested else "NA","NA","NA","NA","NO_MARKERS" if tested else status]
                out.writerow([t,*gene,n,*values])
            summaries.append([t,n,len(rows),len(found) if tested else "NA",len(q) if tested else "NA",
                              len(rows)-len(q) if tested else "NA",d.main[t]["Valid"],len(q) if tested else "NA",status])
    save(task.out/"summary.tsv",SUMMARY,summaries)
    task.save(f"MAGMA 1.10。{len(rows)} 个基因，{len(summaries)} 个性状。按链向扩展一次，"
              "使用 06B 全部有效 P 和实际 N。每个性状合并各染色体后做一次 BH。"
              "N 小于 50 不调用 MAGMA，无可用标记的基因不进入分母。先看 summary.tsv。",
              gene_loc=task.out/"gene_loc.tsv",genes=task.out/"magma_genes.tsv.gz",summary=task.out/"summary.tsv")


if __name__=="__main__":
    run(stage("07A"))
