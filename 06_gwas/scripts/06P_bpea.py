"""06P 用 BPEA qtl 定界。只读 02E、03E、06A 和选定的 06K 或 06B，不参与模型票数。"""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote
import csv
import gzip
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import MODEL_CPU, per_trait, stage
from common.files import manifest, records, save, unique
from common.population import run_tool
from study_data import Design, marker_rows


SUMMARY = ("Trait_ID Source_Model Source_Step Source_Status Status N Panel_N SNPs "
           "Valid Excluded P1 P_Le_P1 Intervals Members Gene_Overlaps")
INTERVALS = ("Trait_ID Source_Model QTL_ID CHR VCF_Chrom START END Length_bp "
             "Representative Representative_P Members Gene_Overlaps")


def annotations(task,d,path):
    """02E 已把原 GFF3 每条 gene 的名称映射到 02A。只在临时副本上改为 BIM 编号。"""
    reference = task.read("02E","reference_table")
    panel = task.read("06A","panel_table")
    original = manifest(panel.parent,panel.parent.parent.name)["reference_table"]
    if task.root/original["Path"]!=reference or original["Content_ID"]!=task.verified[reference]:
        raise ValueError("02E 注释与 06A 所用 02B 面板不属于同一份 02A")
    task.read("02E","gff3")
    status = unique(records(task.read("02E","compatibility","compatibility.tsv")),"Resource")
    if status["gff3"]["Status"]!="MATCH":
        raise ValueError("未通过 02E 的 GFF3 校验")
    table = task.read("02E","annotations","annotations.tsv")
    count = 0
    with path.open("x") as gff:
        print("##gff-version 3",file=gff)
        for gene in records(table):
            chrom = gene["Chrom_ID"]
            if not chrom:
                continue  # 02A 明确标记为非目标序列。
            a,b = int(gene["Start"]),int(gene["End"])
            if chrom not in d.chr or not 1<=a<=b<=int(d.chr[chrom]["Length"]):
                raise ValueError("02E 注释在 06A 面板坐标越界 "+gene["Gene_ID"])
            gene_id = quote(gene["Gene_ID"],safe=":._-")
            print(chrom,"02E","gene",a,b,".",gene["Strand"],".","ID="+gene_id,sep="\t",file=gff)
            count += 1
    if not count:
        raise ValueError("02E 在面板染色体上无 gene 注释")
    return count


def export_p(d,trait,source,path):
    """按 BIM 逐条核对，只有有效 P 送入 BPEA。不能将无效检验补成 1 或 0。"""
    p = np.full(d.m,np.nan)
    counts = Counter()
    with gzip.open(source,"rt") as f,path.open("x") as out:
        rows = csv.DictReader(f,delimiter="\t",strict=True)
        print("marker_id\tpvalue",file=out)
        for i,(row,marker) in enumerate(zip(rows,marker_rows(d.bim),strict=True)):
            c,key,pos,ref,alt = marker
            if (row["Trait_ID"]!=trait or row["Model"]!=d.label or row["N"]!=d.plan[trait]["N"]
                or (row["CHR"],row["Variant_ID"],int(row["POS"]),row["REF"],row["ALT"])!=marker
                or not 1<=pos<=int(d.chr[c]["Length"])):
                raise ValueError(f"{trait} GWAS 和 03E 标记、样本数或效应方向不符 {key}")
            counts[c] += 1
            if row["Status"]!="OK":
                continue
            p[i] = float(row["P"])
            if not 0<p[i]<=1:
                raise ValueError(f"{trait} 有效 P 越界 {key}")
            print(key,row["P"],sep="\t",file=out)
    if any(counts[k]!=int(r["SNPs"]) for k,r in d.chr.items()):
        raise ValueError(f"{trait} 按染色体核对位点总数失败")
    return p


def read_table(path,required):
    # 即使没有区间也要有完整表头，避免将工具异常或截断文件误作阴性结果。
    with path.open() as f:
        names = next(f,"").strip().split("\t")
    if not set(required.split())<=set(names):
        raise ValueError("BPEA 输出缺少字段 "+str(path))
    return records(path)


def validate(d,trait,folder,p):
    qtls = unique(read_table(folder/"qtl.intervals.tsv",
                  "qtl_id chrom start end length_bp representative representative_p n_members"),"qtl_id")
    counts,genes,leads = Counter(),Counter(),set()
    seen = {}
    for qid,r in qtls.items():
        c,a,b = r["chrom"],int(r["start"]),int(r["end"])
        if (c not in d.chr or not 1<=a<=b<=int(d.chr[c]["Length"]) or int(r["length_bp"])!=b-a+1
            or not 0<float(r["representative_p"])<=d.p1):
            raise ValueError(f"BPEA 区间或代表标记 P 值越界 {trait} {qid}")
    for r in read_table(folder/"qtl.members.tsv","qtl_id marker_id variant_index pos pvalue n_obs"):
        qid,i,key = r["qtl_id"],int(r["variant_index"]),r["marker_id"]
        q = qtls[qid]
        pos = int(r["pos"])
        if (not 0<=i<d.m or not int(q["start"])<=pos<=int(q["end"]) or not 0<=int(r["n_obs"])<=d.n
            or not math.isclose(p[i],float(r["pvalue"]),rel_tol=1e-8) or (qid,i) in seen):
            raise ValueError(f"BPEA 成员重复、坐标或 P 值与来源不符 {trait} {key}")
        seen[qid,i] = (q["chrom"],key,pos)
        counts[qid] += 1
        if key==q["representative"]:
            if not math.isclose(p[i],float(q["representative_p"]),rel_tol=1e-8):
                raise ValueError(f"BPEA 代表标记 P 值与来源不符 {trait} {key}")
            leads.add(qid)
    if seen:
        wanted = {item[1]:marker for item,marker in seen.items()}
        for i,marker in enumerate(marker_rows(d.bim)):
            if i in wanted and wanted[i]!=marker[:3]:
                raise ValueError("BPEA 成员与 BIM 编号或位置不一致 "+marker[1])
        if any(wanted[i]!=marker for (_,i),marker in seen.items()):
            raise ValueError("同一 BIM 行对应多个 BPEA 标记")
    for r in read_table(folder/"qtl.genes.tsv","qtl_id chrom gene_id overlap_bp"):
        q = qtls[r["qtl_id"]]
        if r["chrom"]!=q["chrom"] or not 0<int(r["overlap_bp"])<=int(q["length_bp"]):
            raise ValueError(f"BPEA 基因重叠异常 {trait} {r['gene_id']}")
        genes[r["qtl_id"]] += 1
    rows = []
    for qid,r in qtls.items():
        if qid not in leads or counts[qid]!=int(r["n_members"]):
            raise ValueError(f"BPEA 代表标记缺失或成员数不符 {trait} {qid}")
        c = r["chrom"]
        rows.append([trait,d.source,qid,c,d.chr[c]["VCF_Chrom"],r["start"],r["end"],r["length_bp"],
                     r["representative"],r["representative_p"],counts[qid],genes[qid]])
    return rows,sum(counts.values()),sum(genes.values())


def scan(item):
    d,trait,summary,stats = item
    first = [trait,d.source,d.step_source,summary["Status"]]
    ns = [d.plan[trait]["N"],d.n,d.m]
    if summary["Status"]!="OK":
        return [*first,"SOURCE_UNAVAILABLE",*ns,summary["Valid"],"NA",d.p1,"NA","NA","NA","NA"],[]
    folder = d.out/"traits"/trait
    folder.mkdir()
    with TemporaryDirectory(dir=folder) as temp:
        work = Path(temp)
        p = export_p(d,trait,stats,work/"gwas.tsv")
        valid = int(np.isfinite(p).sum())
        if valid!=int(summary["Valid"]) or not valid:
            raise ValueError(f"{trait} 来源有效检验数不符")
        # 每个性状单独进程。即便没有显著标记也要确认软件能正常输出空表。
        cmd = [*MODEL_CPU,"bpea","qtl","--bfile",d.bed.with_suffix(""),"--gwas",work/"gwas.tsv",
               "--gff",d.gff,"--p1",d.p1,"-p",work/"qtl","-t",1]
        run_tool("gwas",cmd,work,folder/"bpea.log")
        with (folder/"bpea.log").open("a") as log:
            print(f"\nBPEA qtl exit=0 trait={trait} valid={valid} p1={d.p1}",file=log)
        for kind in ("intervals","members","genes"):
            name = f"qtl.{kind}.tsv"
            (work/name).rename(folder/name)
    rows,nmembers,overlaps = validate(d,trait,folder,p)
    return [*first,"OK" if rows else "NO_INTERVALS",*ns,valid,d.m-valid,d.p1,
            int((p<=d.p1).sum()),len(rows),nmembers,overlaps],rows


def run(task):
    d = Design(task)
    d.source = task.cfg["source_model"]
    d.p1 = task.cfg["p1"]
    d.step_source,d.label = ("06K","RMVP_MLM") if d.source=="rmvp_mlm" else ("06B","GEMMA")
    for key in ("bed","bim","fam"):
        if task.read("03E",key,"panel."+key)!=task.read("06A",key):
            raise ValueError("03E 与 06A 选择的全密度面板不一致")
    summary = unique(records(task.read(d.step_source,"summary","summary.tsv")),"Trait_ID")
    if list(summary)!=d.traits:
        raise ValueError("来源性状与 06A 研究计划不一致")
    items = []
    for trait,r in summary.items():
        if r["N"]!=d.plan[trait]["N"] or (r["Status"]!="OK" and r["Valid"] not in ("NA","0")):
            raise ValueError("来源模型的样本数或有效状态不一致 "+trait)
        stats = None
        if r["Status"]=="OK":
            stats = task.read(d.step_source,"stats_"+trait,"traits/"+trait+"/statistics.tsv.gz")
        items.append((d,trait,r,stats))
    (d.out/"traits").mkdir()
    tools = d.out/"bpea.version"
    run_tool("gwas",["bpea","--version"],d.out,tools)
    if "bpea 0.1.0" not in tools.read_text().splitlines():
        raise ValueError("BPEA 版本与 01 验收版本不一致")
    with TemporaryDirectory(dir=d.out) as temp:
        d.gff = Path(temp)/"genes.gff3"
        genes = annotations(task,d,d.gff)
        results = per_trait(scan,items,task.jobs)
    save(d.out/"summary.tsv",SUMMARY,(s for s,_ in results))
    save(d.out/"intervals.tsv",INTERVALS,(r for _,rows in results for r in rows))
    files = {}
    for trait in d.traits:
        folder = d.out/"traits"/trait
        if folder.is_dir():
            for key in ("intervals","members","genes"):
                files[f"{key}_{trait}"] = folder/f"qtl.{key}.tsv"
            files["log_"+trait] = folder/"bpea.log"
    task.save(f"BPEA 0.1.0 qtl，来源 {d.step_source}，p1={d.p1}。全密度 PLINK 使用全部创始材料，"
              f"按实际染色体编号交接 {genes:,} 个 02E 基因。区间为 1 基闭区间，包含原始 VCF 序列名。"
              f"\n\n{len(d.traits)} 个性状共 {sum(len(rows) for _,rows in results)} 个区间。"
              "NO_INTERVALS 表示软件成功返回空区间，SOURCE_UNAVAILABLE 表示来源模型不可用。"
              "基因仅记录物理重叠，区间不参与模型票数。",
              summary=d.out/"summary.tsv", intervals=d.out/"intervals.tsv",version=tools,**files)


if __name__=="__main__":
    run(stage("06P"))
