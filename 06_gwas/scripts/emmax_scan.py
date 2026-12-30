"""06D 和 06L 的 EMMAX 20120210 全密度扫描。独立读取 06A 的筛选规则，按 ALT 报告效应。"""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import math
import re

import numpy as np

from common.association import MODEL_CPU, per_trait
from common.files import records, save, unique
from common.population import fam_ids, run_tool
from mixed_model import audit_wald, batches, centered_response
from study_data import Design, check_response, threshold

STAT = ("Trait_ID Model Variant_ID CHR POS REF ALT N Beta SE P Status Scope Pass_Full "
        "N_Missing ALT_Freq Raw_REF_Beta Raw_SE Raw_P Kinship Branch Pass_Legacy").split()
SUMMARY = ("Trait_ID Model Kinship Branch N PCs Status Full_SNPs Not_In_Model_Panel "
           "Filtered_In_Trait Tested Valid Invalid Trait_Hits Study_Hits Pass_Full").split()


def shared_panel(task, d):
    """05J 已逐格核对 TPED 和 BED。只使用同一 03E 的完整交付，复核实际文件与编号。"""
    if task.read("05J","export_table") != task.read("06A","export_table"):
        raise ValueError("05J 与 06A 的基因型批次不同")
    prefix = task.read("05J","tped","emmax.tped").with_suffix("")
    order = task.read("05J","ids","kinship_ids.tsv")
    if (fam_ids(task.read("05J","tfam","emmax.tfam")) != d.ids
            or list(unique(records(order),"Sample_ID")) != d.ids):
        raise ValueError("05J 的 TFAM 或亲缘矩阵与 06A 的材料顺序不同")
    path = task.read("05J","kinship","kinship_bn.tsv")
    k = np.loadtxt(path,ndmin=2)
    if k.shape != (d.n,d.n) or not np.isfinite(k).all() or np.max(np.abs(k-k.T))>1e-8:
        raise ValueError("05J BN 亲缘矩阵维度、数值或对称性异常")
    return prefix, path


def normalize(d, trait, model, branch, kinship, cov, results, out):
    obs = np.isfinite(d.y[trait])
    n = int(obs.sum())
    df = n-cov.shape[1]-1
    q = np.linalg.qr(cov[obs])[0]
    counts, pending, hits = Counter(), [], []
    plan = d.plan[trait]
    limit = float(plan["Trait_Threshold"])
    with results.open() as raw, gzip.open(out/"statistics.tsv.gz","xt",compresslevel=4) as f:
        print(*STAT,sep="\t",file=f)
        for rows,g,(miss,af,why) in batches(d,obs):
            for i,(chrom,key,pos,ref,alt) in enumerate(rows):
                fields = raw.readline().split()
                if len(fields)!=4 or fields[0]!=key:
                    raise ValueError(f"EMMAX 输出缺行或标记错序 {key}")
                # 05J 中 1 表示 ALT。EMMAX 原生效应对应 2 的计数，即 REF 剂量。
                b,se,p = [float(v) if v not in ("NA","-nan") else math.nan for v in fields[1:]]
                beta = -b
                state = why[i].upper()
                scope, passed = "NONE","NA"
                if state:
                    counts["filtered"] += 1
                else:
                    counts["tested"] += 1
                    # 只标记当前模型设计的线性相关，不能照抄 GEMMA 对投影比的筛选。
                    v = np.where(g[i]<0, 2*af[i], g[i])
                    residual = v - q @ (q.T @ v)
                    if residual @ residual <= np.finfo(float).eps * max(1.,v @ v):
                        state = "MODEL_COLLINEAR"
                    elif not (math.isfinite(beta) and math.isfinite(se) and se>0 and 0<p<=1):
                        state = "INVALID_STAT"
                    else:
                        state = "OK"
                        pending.append((beta,se,p))
                        if len(pending)>=4096:
                            audit_wald(pending,df)
                            pending.clear()
                        scope = threshold(plan,p)
                        passed = int(p<limit)
                        counts["strict"] += passed
                        counts["trait"] += scope!="NONE"
                        counts["study"] += scope=="STUDY"
                    counts["valid" if state=="OK" else "invalid"] += 1
                if state!="OK":
                    beta = se = p = "NA"
                freq = format(af[i],".12g") if miss[i]!=n else "NA"
                row = [trait,model,key,chrom,pos,ref,alt,n,beta,se,p,state,scope,passed,
                       miss[i],freq,*fields[1:],kinship,branch,passed]
                print(*row,sep="\t",file=f)
                if scope!="NONE":
                    hits.append(row)
        audit_wald(pending,df)
        if raw.readline() or counts["filtered"]+counts["tested"]!=d.m or counts["valid"]+counts["invalid"]!=counts["tested"]:
            raise ValueError("EMMAX 实际输出与全密度位点数不一致")
    return counts,hits


def fit(item):
    d,trait,prefix,model,branch,kinship,k,path,cov = item
    n = int(np.isfinite(d.y[trait]).sum())
    state = check_response(d.y[trait],cov,d.rules["min_observed"])
    base = [trait,model,kinship,branch,n,cov.shape[1]-1]
    if state!="OK":
        return [*base,state,d.m,0,*(["NA"]*7)],[],{}
    out = path/"traits"/trait
    out.mkdir()
    values = centered_response(d.y[trait],cov)
    with (out/"y.tsv").open("x") as y,(out/"cov.tsv").open("x") as x:
        for s,value,z in zip(d.ids,values,cov,strict=True):
            print(s,s,format(value,".17g") if np.isfinite(value) else "NA",sep="\t",file=y)
            print(s,s,*(format(v,".17g") for v in z),sep="\t",file=x)
    with TemporaryDirectory(dir=out) as folder:
        tmp = Path(folder)
        run_tool("gwas",[*MODEL_CPU,"emmax-intel64","-v","-d",12,"-t",prefix,"-p",out/"y.tsv",
                         "-c",out/"cov.tsv","-k",k,"-o","fit"],tmp,out/"emmax.log")
        text = (out/"emmax.log").read_text(errors="replace")
        if re.findall(r"nmiss\s*=\s*(\d+)",text)!=[str(d.n-n)]:
            raise ValueError("EMMAX 实际缺测数不符 "+trait)
        variance = np.loadtxt(tmp/"fit.reml",ndmin=1)
        if not np.isfinite(variance).all() or variance.size!=6 or variance[3]<0 or variance[4]<=0:
            raise ValueError("EMMAX 方差估计无效 "+trait)
        (tmp/"fit.reml").rename(out/"emmax.reml")
        counts,hits = normalize(d,trait,model,branch,kinship,cov,tmp/"fit.ps",out)
    names = {"stats":"statistics.tsv.gz","log":"emmax.log","variance":"emmax.reml",
             "phenotype":"y.tsv","covariates":"cov.tsv"}
    files = {name+"_"+trait:out/filename for name,filename in names.items()}
    state = "OK" if counts["valid"] else "NO_VALID_TEST"
    return [*base,state,d.m,0,*(counts[k] for k in ("filtered","tested","valid","invalid","trait","study","strict"))],hits,files


def run(task, with_pc):
    d = Design(task)
    prefix,bn = shared_panel(task,d)
    cov = d.cov if with_pc else d.cov[:,:1]
    model = "EMMAX_PC" if with_pc else "EMMAX_K"
    branches = [("discovery","BN",bn)]
    check = with_pc and task.cfg["sxx_check"]
    if check:
        branches.append(("sxx_check","sXX",d.k))
    files = {}
    for branch,kinship,k in branches:
        path = task.out/branch if with_pc else task.out
        (path/"traits").mkdir(parents=True)
        items = [(d,t,prefix,model,branch,kinship,k,path,cov) for t in d.traits]
        rows = per_trait(fit,items,task.jobs)
        save(path/"summary.tsv",SUMMARY,(r for r,_,_ in rows))
        save(path/"hits.tsv",STAT,(r for _,hits,_ in rows for r in hits))
        tag = branch+"_" if with_pc else ""
        files[tag+"summary"] = path/"summary.tsv"
        files[tag+"hits"] = path/"hits.tsv"
        for _,_,products in rows:
            files.update({tag+name:value for name,value in products.items()})
    if with_pc:
        save(task.out/"branches.tsv","Branch Purpose Status Kinship Source_Step Source_Path",[
             ["discovery","DISCOVERY","COMPLETED","BN","05J",bn.relative_to(task.root)],
             ["sxx_check","SOFTWARE_CHECK","COMPLETED" if check else "DISABLED","sXX","05C",
              d.k.relative_to(task.root) if check else "NA"]])
        files["branches"] = task.out/"branches.tsv"
    note = ("同批 sxx_check 为 05C sXX 软件对照，不计入支持模型。" if check else "sxx_check 为 DISABLED。")
    task.save(f"EMMAX 20120210，{len(d.traits)} 个性状，{d.m:,} 个位点。"
              f"05J 全密度 TPED 和 BN K，截距及 {cov.shape[1]-1} 个 PC，表型减有效样本均值，效应按 ALT。"
              "按 06A 的性状内缺失和 MAF 标准筛选，保留原始 REF 效应、SE 和 P。"
              "Pass_Legacy 和 Pass_Full 均要求 P 严格小于 α/M。仅 discovery 参与发现。"+note,**files)
