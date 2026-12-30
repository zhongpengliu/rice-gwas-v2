"""06G 按 02B 的亚群标签分别检验。组内重新计算亲缘矩阵与主成分，未分组材料只登记。"""
from copy import copy
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"05_population_structure/scripts")]
from common.association import per_trait,stage
from common.files import records,save,unique
from common.population import fam_ids
from common.settings import embedded
from genomic import contribution,plink,scan,write_matrix
from mixed_model import batches
from sensitivity import compare,deliver,gemma_files,inputs,omitted,table
from study_data import check_response,decode,marker_rows
read_pcs = import_module("05B_pca").read_pcs


def labels(path,ids):
    samples = unique(records(path),"Sample_ID")
    result = []
    for s in ids:
        if s not in samples or not samples[s]["VCF_Order"]:
            raise ValueError("02B 不含 03E 的材料编号 "+s)
        row = samples[s]
        label = row["Subspecies"].strip()
        if row["Metadata_Status"]!="PRESENT" or label.upper() in ("","NA",".","UNKNOWN","N/A"):
            label = ""
        result.append(label)
    return result


def extract(d,indices,tmp):
    group = copy(d)
    group.ids = [d.ids[i] for i in indices]
    group.n = len(indices)
    group.y = {t:d.y[t][indices] for t in d.traits}
    keep = tmp/"keep.txt"
    keep.write_text("".join(s+"\t"+s+"\n" for s in group.ids))
    prefix = plink(d,tmp,"panel",["--keep",keep,"--make-bed"])
    group.bed,group.bim = prefix.with_suffix(".bed"),prefix.with_suffix(".bim")
    if fam_ids(prefix.with_suffix(".fam"))!=group.ids:
        raise ValueError("组内 FAM 并非原始顺序")
    for start,end in zip(marker_rows(d.bim),marker_rows(group.bim),strict=True):
        if start!=end:
            raise ValueError("亚群截取改变了位点或等位基因 "+start[1])
    before,after = d.packed(),group.packed()
    for start in range(0,d.m,2048):
        x = decode(before[start:start+2048],d.n)[:,indices]
        if not np.array_equal(x,decode(after[start:start+2048],group.n)):
            raise ValueError("亚群分型与 03E 不同")
    return group


def local_pcs(g,prune,k,tmp,out):
    if not k:
        return np.ones((g.n,1)),0
    # 组内先按 06B 缺失率、频率及多态性选 PCA 候选，再复用 05A 的剪枝规则。
    candidates = tmp/"candidates.txt"
    count = 0
    with candidates.open("x") as f:
        for rows,_,(_,_,why) in batches(g,np.ones(g.n,dtype=bool)):
            for marker,reason in zip(rows,why,strict=True):
                if not reason:
                    print(marker[1],file=f)
                    count+=1
    if count<max(2,k) or k>=g.n:
        return None,0
    args = [prune[x] for x in ("window","step","r2")]
    plink(g,tmp,"prune",["--extract",candidates,"--indep-pairwise",*args])
    kept = tmp/"prune.prune.in"
    with kept.open() as f:
        left = sum(1 for _ in f)
    if left<k:
        return None,left
    p = plink(g,tmp,"pca",["--extract",kept,"--pca",k])
    _,pc = read_pcs(p,g.ids,k)
    if pc.shape[1]!=k:
        return None,left
    kept.rename(out/"pca_markers.txt")
    return np.column_stack((np.ones(g.n),pc)),left


def by_group(item):
    d,code,label,idx,cfg,prune,one = item
    n,k = len(idx),cfg["pcs"]
    required = max(cfg["min_samples"],d.rules["min_observed"])
    ns = {t:int(np.isfinite(d.y[t][idx]).sum()) for t in d.traits}
    def skip(reason,m="NA",p="NA"):
        rows = [omitted(d,t,code,ns[t],k,reason) for t in d.traits]
        return [code,label,n,m,p,k,reason],rows,[],{}
    if one:
        return skip("SINGLE_GROUP")
    if n<required or max(ns.values())<required:
        return skip("TOO_FEW_OBSERVATIONS")
    out = d.out/"groups"/code
    out.mkdir()
    with TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        g = extract(d,idx,tmp)
        total,m = contribution(g.packed(),n)
        if not m:
            return skip("NO_POLYMORPHIC_MARKER",0,0)
        g.cov,p = local_pcs(g,prune,k,tmp,out)
        if g.cov is None:
            return skip("PC_UNAVAILABLE",m,p)
        g.k = out/"kinship.tsv"
        write_matrix(g.k,total/m)
        save(out/"covariates.tsv",["Sample_ID","Intercept",*(f"PC{i+1}" for i in range(k))],
             ([s,*v] for s,v in zip(g.ids,g.cov,strict=True)))
        files = {"K_"+code:g.k,"covariates_"+code:out/"covariates.tsv"}
        if k:
            files["pca_"+code] = out/"pca_markers.txt"
        summary,hits = [],[]
        (out/"traits").mkdir()
        for t in d.traits:
            reason = check_response(g.y[t],g.cov,required)
            if reason!="OK":
                summary.append(omitted(d,t,code,ns[t],k,reason))
                continue
            work = out/"traits"/t
            stats = scan(g,t,work)
            files.update(gemma_files(work,code+"_"+t,stats["Tested"]))
            row,matched = compare(d,t,code,ns[t],k,table(work/"statistics.tsv.gz"))
            summary.append(row)
            hits.extend(matched)
    status = "OK" if all(r[4]=="OK" for r in summary) else "PARTIAL" if any(r[4]=="OK" for r in summary) else "NO_VALID_TEST"
    return [code,label,n,m,p,k,status],summary,hits,files


def run(task):
    d = inputs(task)
    cfg = task.cfg
    groups = labels(task.read("02B","samples","samples.tsv"),d.ids)
    prune = embedded(task.read("05A","report","report.md"))
    keys = {name:f"G{i:03d}" for i,name in enumerate(sorted(set(groups)-{""}),1)}
    (d.out/"groups").mkdir()
    save(d.out/"membership.tsv","Sample_ID Subspecies Group_ID Status",
         ([s,l,keys.get(l,"NA"),"ASSIGNED" if l else "UNLABELLED"] for s,l in zip(d.ids,groups,strict=True)))
    cases = [(d,key,label,np.flatnonzero(np.asarray(groups)==label),cfg,prune,len(keys)==1)
             for label,key in keys.items()]
    result = per_trait(by_group,cases,task.jobs)
    report = [r[0] for r in result]
    summary = [r for _,rows,_,_ in result for r in rows]
    if not keys:
        summary = [omitted(d,t,"NA","NA",cfg["pcs"],"NO_LABELS") for t in d.traits]
    if groups.count("")+sum(r[2] for r in report)!=d.n or len(summary)!=len(d.traits)*max(1,len(keys)):
        raise ValueError("亚群覆盖或性状结果数量不符")
    hits = [h for _,_,matched,_ in result for h in matched]
    files = {k:v for _,_,_,f in result for k,v in f.items()}
    save(d.out/"groups.tsv","Group_ID Subspecies Panel_N Kinship_SNPs PCA_SNPs PCs Status",report)
    files.update(groups=d.out/"groups.tsv",membership=d.out/"membership.tsv")
    deliver(task,summary,hits,f"共 {d.n} 份，已识别 {len(keys)} 个亚群，未分组 {groups.count('')} 份。"
            "组内按多态位点重建标准化 K，按组内频率、缺失率和 05A 剪枝参数独立计算 PC。"
            "缺标签不推断，只有一个亚群时不重复全群体检验。组内不显著不能直接证明组间效应不同。",files)


if __name__=="__main__":
    run(stage("06G"))
