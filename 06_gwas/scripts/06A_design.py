"""06A 固定研究、材料顺序、性状用途和校正分母。只核对已验收的面板和表型。"""
from pathlib import Path
import csv
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import stage
from common.files import records, save, unique, valid
from common.inputs import sample_id
from common.population import fam_ids
from study_data import bed_matrix, marker_rows, read_covariates, check_response


def panel(task):
    fam = task.read("03E","fam","panel.fam")
    bed = task.read("03E","bed","panel.bed")
    bim = task.read("03E","bim","panel.bim")
    ids = fam_ids(fam)
    if "fam" in task.tables["04D"] and task.read("04D","fam")!=fam:
        raise ValueError("04D 引用的 FAM 与 03E 不一致")
    checks = list(records(task.read("03E","checks","format_check.tsv")))
    chroms = unique((r for r in checks if r["Type"]=="CHROM"),"Chrom_ID")
    samples = [r for r in checks if r["Type"]=="SAMPLE"]
    sizes = unique((r for r in records(task.read("02B","chromosomes","chromosomes.tsv"))
                    if r["Chrom_ID"]),"Chrom_ID")
    m = sum(int(r["SNPs"]) for r in chroms.values())
    if (not m or set(sizes)!=set(chroms) or [r["Name"] for r in samples]!=ids
            or len(checks)!=len(samples)+len(sizes)
            or any(r["Format_Status"]!="PASS" or int(r["SNPs"])!=m for r in samples)):
        raise ValueError("03E 材料、染色体或分型核对不完整")
    bed_matrix(bed,len(ids),m)
    counts = dict.fromkeys(chroms,0)
    for c,key,pos,ref,alt in marker_rows(bim):
        if c not in sizes or pos>int(sizes[c]["Length"]):
            raise ValueError("BIM 染色体或坐标越界 "+key)
        counts[c]+=1
    for c,item in chroms.items():
        if (counts[c]!=int(item["SNPs"]) or sizes[c]["VCF_Chrom"]!=item["Name"]
                or int(item["Dose_Errors"]) or item["Format_Status"]!=("PASS" if counts[c] else "NO_SITES")):
            raise ValueError("BIM 与 02B、03E 的染色体统计不符 "+c)
    save(task.out/"chromosomes.tsv","Chrom_ID VCF_Chrom Length SNPs",
         ([c,chroms[c]["Name"],sizes[c]["Length"],counts[c]] for c in sorted(chroms,key=int)))
    return ids,m,dict(bed=bed,bim=bim,fam=fam,vcf=task.read("03E","vcf","panel.vcf.gz"),
                      csi=task.read("03E","index","panel.vcf.gz.csi"))


def structure(task,ids):
    order = task.read("05C","ids","kinship_ids.tsv")
    if list(unique(records(order),"Sample_ID"))!=ids:
        raise ValueError("亲缘矩阵行列编号与 03E FAM 顺序不符")
    kfile = task.read("05C","kinship","kinship.tsv")
    k = np.loadtxt(kfile,ndmin=2)
    if (k.shape!=(len(ids),len(ids)) or not np.isfinite(k).all() or np.any(np.diag(k)<=0)
            or np.max(np.abs(k-k.T))>1e-8 or np.max(np.abs(k.mean(axis=1)))>1e-6
            or np.linalg.eigvalsh(k)[0]<-1e-6):
        raise ValueError("05C 亲缘矩阵维度、数值、对称性、中心化或半正定性不符")
    pcfile = task.read("05B","pcs","pcs.tsv")
    pcs = unique(records(pcfile),"Sample_ID")
    n = task.cfg["pcs"]
    names = [f"PC{i+1}" for i in range(n)]
    if list(pcs)!=ids or list(pcs[ids[0]])[1:n+1]!=names:
        raise ValueError("05B 的材料顺序或主成分数量不满足当前设计")
    save(task.out/"covariates.tsv",["Sample_ID","Intercept",*names],
         ([s,1,*(pcs[s][k] for k in names)] for s in ids))
    cov = read_covariates(task.out/"covariates.tsv",ids)
    return cov,dict(kinship=kfile,kinship_ids=order,pcs=pcfile)


def phenotypes(task,ids):
    cfg = task.cfg
    select = set(cfg["traits"])
    role = cfg["role"]
    status = unique(records(task.read("04D","status","trait_status.tsv")),"Trait_ID")
    filename = "traits.tsv" if role=="PRIMARY" else "sensitivity.tsv"
    chosen = [t for t,r in status.items() if r["Role"]==role]
    if not chosen or not any(status[t]["Output"]==filename for t in chosen):
        raise ValueError(f"04D 没有已交付的 {role} 表型，请查看 trait_status.tsv")
    if select-set(chosen):
        raise ValueError(f"选择了未交付或角色不符的性状 {sorted(select-set(chosen))}")
    matrix = task.read("04D",filename.split(".")[0],filename)
    with matrix.open(encoding="utf-8-sig") as f:
        if next(csv.reader(f,delimiter="\t"))!=["Sample_ID",*chosen]:
            raise ValueError("04D 矩阵列与 trait_status.tsv 最终用途不一致")
    rows = unique(records(matrix),"Sample_ID")
    lookup = {sample_id(s):i for i,s in enumerate(rows,1)}
    order = {s:i for i,s in enumerate(ids,1)}
    if not lookup.keys() & order.keys():
        raise ValueError("04D 与 03E 的材料编号没有交集")
    save(task.out/"samples.tsv","Sample_ID Panel_Order Phenotype_Order Match",
         ([s,order.get(s,"NA"),lookup.get(s,"NA"),
           "PHENOTYPE_ONLY" if s not in order else "PANEL_ONLY" if s not in lookup else "BOTH"]
          for s in [*ids,*(s for s in rows if s not in order)]))
    return rows,status,chosen,len(lookup.keys() & order.keys())


def run(task):
    ids,m,links = panel(task)
    cov,structure_files = structure(task,ids)
    rows,status,chosen,overlap = phenotypes(task,ids)
    cfg,out = task.cfg,task.out
    threshold = cfg["alpha"]/m
    family = len(chosen)
    plan,used = [],[]
    for name,info in status.items():
        valid(name)
        role = info["Role"]
        if role not in ("PRIMARY","SENSITIVITY","REVIEW_ONLY"):
            raise ValueError("无法识别的最终角色 "+role)
        count,mode,reason = "NA","NOT_SELECTED","OTHER_ROLE" if role!=cfg["role"] else "TRAIT_SUBSET"
        if role=="REVIEW_ONLY":
            mode,reason = "REVIEW_ONLY",info["Reason"] or "REVIEW_ONLY"
        if name in chosen:
            if (info["Type"]!="continuous" or info["Fit"] not in ("OBSERVED","OK")
                    or info["Output"]!=("traits.tsv" if role=="PRIMARY" else "sensitivity.tsv")):
                raise ValueError("仅接受 04D 已通过的连续表型 "+name)
            values = {s:float(r[name]) for s,r in rows.items() if r[name]!="NA"}
            y = np.array([values.get(s,np.nan) for s in ids])
            count = int(np.isfinite(y).sum())
            if (not np.isfinite(list(values.values())).all() or len(values)!=int(info["Valid"])
                    or info["Panel_N"] not in ("NA",str(len(ids))) or info["Paired_N"] not in ("NA",str(count))):
                raise ValueError("04D 非缺失计数或交集发生变化 "+name)
            if not cfg["traits"] or name in cfg["traits"]:
                reason = check_response(y,cov[:,:1],cfg["min_observed"])
                mode = "RUN" if reason=="OK" else "HOLD"
                if mode=="RUN":
                    used.append(name)
        plan.append([name,role,info["Method"],info["Unit"],info["Direction"],mode,reason,
                     count,len(ids),m,family,threshold,threshold/family])
    save(out/"plan.tsv","Trait_ID Role Method Unit Direction Use Reason N Panel_N SNPs Family_N Trait_Threshold Study_Threshold",plan)
    if not used:
        raise ValueError("选定性状均无法建模，原因见 plan.tsv。未进行关联检验")
    save(out/"phenotypes.tsv",["Sample_ID",*used],
         ([s,*(rows[s][name] if s in rows else "NA" for name in used)] for s in ids))
    task.save(f"面板 {len(ids):,} 份，表型 {len(rows):,} 份，ID 交集 {overlap:,} 份。"
              f"本次运行 {len(used)}/{family} 个 {cfg['role']} 性状，截距和前 {cfg['pcs']} 个 PC。"
              f"\n\n每个性状单独排除缺测，保留完整面板行序。校正按 {m:,} 个标记和 {family} 个同角色性状。"
              "单选性状或部分暂缓不缩小分母。未入选及复核项见 plan.tsv。",
              plan=out/"plan.tsv",samples=out/"samples.tsv",phenotypes=out/"phenotypes.tsv",
              covariates=out/"covariates.tsv",chromosomes=out/"chromosomes.tsv",**links,**structure_files)


if __name__=="__main__":
    run(stage("06A"))
