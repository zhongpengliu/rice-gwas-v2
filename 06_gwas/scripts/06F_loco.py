"""06F 逐染色体 LOCO。只改变亲缘矩阵，固定 06A 协变量、表型以及 06B 筛选条件。"""
from copy import copy
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import per_trait,stage
from common.files import save
from genomic import contribution,scan,write_matrix
from study_data import check_response
from sensitivity import compare,deliver,gemma_files,inputs,omitted,table


def partition(d,tmp):
    # BIM 按染色体连续排列，直接按行切分 BED，不重编码等位基因。
    packed = d.packed()
    by_chr = {}
    total = np.zeros((d.n,d.n))
    start = 0
    with d.bim.open() as source:
        for c,info in d.chr.items():
            m = int(info["SNPs"])
            if not m:
                continue
            home = tmp/c
            home.mkdir()
            part = copy(d)
            part.bim,part.bed = home/"panel.bim",home/"panel.bed"
            part.m = m
            part.k = d.out/"kinship"/(c+".tsv")
            with part.bim.open("x") as target:
                for _ in range(m):
                    row = source.readline()
                    if not row or row.split()[0]!=c:
                        raise ValueError("染色体与 BIM 连续区段不符 "+c)
                    target.write(row)
            block = packed[start:start+m]
            with part.bed.open("xb") as f:
                f.write(b"\x6c\x1b\x01")
                block.tofile(f)
            shutil.copyfile(d.bed.with_suffix(".fam"),home/"panel.fam")
            score,used = contribution(block,d.n)
            if used!=m:
                raise ValueError("05C 全面板应无单态或全缺失位点 "+c)
            total+=score
            by_chr[c] = (part,score)
            start+=m
        if source.readline() or start!=d.m:
            raise ValueError("染色体切分没有覆盖完整 BIM")
    drift = float(np.max(np.abs(total/d.m-np.loadtxt(d.k,ndmin=2))))
    if not np.isfinite(drift) or drift>1e-6:
        raise ValueError(f"重建全标记 K 与 05C 不符 {drift}")
    for part,score in by_chr.values():
        if part.m<d.m:
            write_matrix(part.k,(total-score)/(d.m-part.m))
    return {c:part for c,(part,_) in by_chr.items()},drift


def run_one(job):
    part,trait,c = job
    folder = part.out/"traits"/trait/c
    metrics = scan(part,trait,folder)
    return trait,c,metrics


def run(task):
    d = inputs(task)
    (d.out/"kinship").mkdir()
    status = {t:check_response(d.y[t],d.cov,d.rules["min_observed"]) for t in d.traits}
    files = {}
    summary,hits,report = [],[],[]
    with TemporaryDirectory(dir=d.out) as tmp:
        parts,drift = partition(d,Path(tmp))
        available = len(parts)>=2
        if available:
            save(d.out/"kinship/ids.tsv","Sample_ID",([s] for s in d.ids))
            files["ids"] = d.out/"kinship/ids.tsv"
            for c,part in parts.items():
                files["K_"+c] = part.k
            for t in d.traits:
                (d.out/"traits"/t).mkdir(parents=True)
            jobs = [(p,t,c) for t in d.traits if status[t]=="OK" for c,p in parts.items()]
            results = {(t,c):s for t,c,s in per_trait(run_one,jobs,task.jobs)}
        for t in d.traits:
            for c,info in d.chr.items():
                m = int(info["SNPs"])
                values = [t,c,info["VCF_Chrom"],m,d.m-m]
                if not m or not available:
                    report.append([*values,"NO_SITES" if not m else "NO_OTHER_CHROMOSOME",0,0,0,0])
                    continue
                if status[t]!="OK":
                    report.append([*values,status[t],"NA","NA","NA","NA"])
                    continue
                s = results[t,c]
                folder = d.out/"traits"/t/c
                label = t+"_"+c
                files.update(gemma_files(folder,label,s["Tested"]))
                report.append([*values,"OK" if s["Valid"] else "NO_VALID_TEST",
                               *(s[k] for k in ("Tested","Valid","Invalid","Filtered"))])
            n,pc = int(d.plan[t]["N"]),d.rules["pcs"]
            if not available:
                summary.append(omitted(d,t,"LOCO",n,pc,"NO_OTHER_CHROMOSOME"))
                continue
            if status[t]!="OK":
                summary.append(omitted(d,t,"LOCO",n,pc,status[t]))
                continue
            stats = chain.from_iterable(table(d.out/"traits"/t/c/"statistics.tsv.gz") for c in parts)
            row,matched = compare(d,t,"LOCO",n,pc,stats)
            if row[6]!=sum(results[t,c]["Tested"] for c in parts):
                raise ValueError("LOCO 分染色体与合计不一致")
            summary.append(row)
            hits.extend(matched)
    save(d.out/"chromosomes.tsv","Trait_ID Chrom_ID VCF_Chrom Target_SNPs Kinship_SNPs Status Tested Valid Invalid Filtered",report)
    files["chromosomes"] = d.out/"chromosomes.tsv"
    deliver(task,summary,hits,f"共 {len(parts)} 条有标记的染色体。各染色体重组后的全基因组 K 与 05C 最大绝对差 {drift:.4g}。"
            "每条染色体只用其他染色体的标准化位点计算 K，按位点数加权。PC 与 06B 相同。",files)


if __name__=="__main__":
    run(stage("06F"))
