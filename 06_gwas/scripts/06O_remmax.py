"""06O。仅用 06A 和 05G 的有效样本、多态 SNP，分别报告严格互作和探索性信号。"""
from collections import Counter
import csv
import gzip
import math
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
from common.association import REMMAX_DEFAULTS, per_trait, stage
from common.files import save
from sparse_data import MODELS, execute, inputs, phenotype
from study_data import bed_matrix, decode
from models.remmax_calls import complete

P_CUT = 1e-5
PAIR_COLUMNS = ("Trait_ID Model N SNP1 CHR1 BP1 REF1 ALT1 Effect_Allele1 SNP2 CHR2 BP2 REF2 ALT2 Effect_Allele2 "
                "EFF VAR CHI P_app P Status Pass_Pcut BH_FDR_FullSet SIG_BONF SIG_BH_FDR Variance_Fit")


FIT_COLUMNS = ("Trait_ID N Attempt Start Max_Iterations Iterations Init_A Init_AA Init_E A AA E Gradient "
               "Relative_Update Kernel_Rank Diagnostic Boundary Projected_Gradient Status").split()
MISSING_COLUMNS = ("Trait_ID N Polymorphic Method Seed Cells Missing_Sites Missing_Before Filled_ALT0 "
                   "Filled_ALT1 Filled_ALT2 Missing_After Observed_Changed Status").split()
SUMMARY = ("Trait_ID N M_full Panel_SNPs Polymorphic M_pairs Bonf_Threshold Approx_Pairs "
           "Exact_Pass_Pcut Invalid Strict_Hits BH_Hits Variance_Fit Variance_Components Status").split()


def prepare(d, trait, observed, indices, folder, cfg):
    """在有效样本中只填一次。回读每一格，确认实测剂量未变，临时 BED 全部完整。"""
    names = np.flatnonzero(observed)
    ids = [d.ids[i] for i in names]
    with (folder/"pheno").open("x") as ph, (folder/"panel.fam").open("x") as fam:
        for i in names:
            print(d.ids[i],d.ids[i],1,d.y[trait][i],sep="\t",file=ph)
            print(d.ids[i],d.ids[i],0,0,0,-9,sep="\t",file=fam)
    sites = [d.sites[i] for i in indices]
    with (folder/"panel.bim").open("x") as mapping:
        for c,key,bp,ref,alt in sites:
            print(c,key,0,bp,alt,ref,sep="\t",file=mapping)
    packed = bed_matrix(d.sparse.with_suffix(".bed"), d.n, len(d.sites))
    target = folder/"panel.bed"
    missing_sites = missing = 0
    added = np.zeros(3, dtype=np.int64)
    with target.open("xb") as sink:
        sink.write(b"\x6c\x1b\x01")
        for start in range(0,len(indices),1000):
            sl = slice(start,start+1000)
            calls = decode(packed[indices[sl]],d.n)[:,observed]
            absent = calls < 0
            missing_sites += int(absent.any(axis=1).sum())
            missing += int(absent.sum())
            keys = [s[1] for s in sites[sl]]
            filled = complete(calls, ids, keys, cfg["imputation"], cfg["seed"])
            added += np.bincount(filled[absent],minlength=3)
            codes = np.array([3,2,0],dtype=np.uint8)[filled]  # ALT 0/1/2 对应 PLINK 11/10/00
            codes = np.pad(codes, ((0,0),(0,(-len(names))%4)))
            data = codes[:,::4] | (codes[:,1::4]<<2) | (codes[:,2::4]<<4) | (codes[:,3::4]<<6)
            sink.write(data.tobytes())
    check = bed_matrix(target,len(names),len(indices))
    read_counts = np.zeros(3,dtype=np.int64)
    for start in range(0,len(indices),1000):
        sl = slice(start,start+1000)
        raw = decode(packed[indices[sl]],d.n)[:,observed]
        actual = decode(check[sl],len(names))
        if (actual<0).any() or np.any((raw>=0) & (raw!=actual)):
            raise ValueError("GMAT 子面板有残余缺失或改变实测分型")
        read_counts += np.bincount(actual[raw<0], minlength=3)
    if int(added.sum()) != missing or not np.array_equal(added,read_counts):
        raise ValueError("GMAT 填补计数不符")
    audit = [trait,len(ids),len(sites),cfg["imputation"],cfg["seed"],len(ids)*len(sites),
             missing_sites,missing,*added,0,0,"VERIFIED"]
    return sites, audit


def convergence(log):
    labels = {"Variances converged.":"CONVERGED", "Variances not converged.":"NOT_CONVERGED"}
    verdicts = []
    for line in log.read_text(errors="replace").splitlines():
        message = line.strip().removeprefix("INFO:root:").strip()
        if message in labels:
            verdicts.append(labels[message])
    return verdicts[0] if len(verdicts)==1 else "UNVERIFIED"


def pairs(path, sites, annotated=False):
    """原始文件含近似入围并已精检的所有对。注释表仅含精检再过 p_cut 的对。"""
    result = {}
    with path.open() as stream:
        header = stream.readline().strip().lower().split()
        fields = "snp_0 snp_1 eff var chi p_app p".split()
        if not set(fields) <= set(header) or len(set(header)) != len(header):
            raise ValueError(f"缺失或重复 GMAT 表头 {path}")
        for line in stream:
            row = dict(zip(header,line.split(),strict=True))
            i,j = int(row["snp_0"]),int(row["snp_1"])
            if not 0 <= i < j < len(sites) or (i,j) in result:
                raise ValueError(f"未知、重复或非无序 GMAT 位点对 {i} {j}")
            if annotated:
                for k,idx in enumerate((i,j)):
                    c,name,pos,ref,alt = sites[idx]
                    values = [row[f"snp{k}_"+key] for key in ["chr","id","bp","allele1","allele2"]]
                    if values != [c,name,str(pos),alt,ref]:
                        raise ValueError("GMAT 注释与实际 BIM 不一致 "+name)
            result[i,j] = tuple(float(row[k]) for k in fields[2:])
    return result


def adjust(raw, total, alpha, fit):
    """对未报告位点对只在 BH 上界计算中使用保守值 1，不伪造其 P 值。"""
    if fit != "CONVERGED":
        return {}, set(), set(), ["NA"]*5
    valid = {key:vals[-1] for key,vals in raw.items()
             if all(map(math.isfinite,vals)) and vals[1]>0 and vals[2]>=0
             and 0<=vals[3]<=1 and 0<vals[4]<=1}
    ordered = sorted(valid,key=valid.get)
    adjusted, last = {}, 1.
    for rank in reversed(range(1,len(ordered)+1)):
        key = ordered[rank-1]
        last = min(last,valid[key]*total/rank)
        adjusted[key] = last
    strict = {key for key,p in valid.items() if p<alpha/total}
    bh = {key for key,q in adjusted.items() if q<alpha}
    counts = Counter(i for key in bh for i in key)
    top = min(counts,key=lambda x:(-counts[x],x)) if counts else None
    share = counts[top]/len(bh) if bh else 0.
    hub = [len(bh),top,counts[top],share,"Yes" if len(bh)>=20 and share>=.20 else "No"]
    return adjusted, strict, bh, hub


def scan(item):
    d, trait = item
    cfg = getattr(d, "remmax", REMMAX_DEFAULTS)
    observed, variable, status = phenotype(d,trait,1)
    n, m = int(observed.sum()), int(variable.sum())
    total = m*(m-1)//2
    if status=="OK" and total < 100000:
        status = "INSUFFICIENT_PAIRS"
    alpha = d.rules["alpha"]
    base = [trait,n,d.m,len(variable),m,total,alpha/total if total else "NA"]
    logs = {}
    missing = [trait,n,m,cfg["imputation"],cfg["seed"],n*m,*(["NA"]*7),"NOT_RUN"]
    fits = []

    def skip(reason, variance="NOT_RUN"):
        # 可评价范围仍然保留。无法估计的命中数、P 值和集中度均无统计意义。
        summary = [*base,*(["NA"]*5),variance,"NA",reason]
        return summary,[trait,*(["NA"]*5),reason],[],logs,fits,missing

    if status!="OK":
        fits.append([trait,n,0,*(["NA"]*(len(FIT_COLUMNS)-4)),status])
        return skip(status)
    out = d.out/"traits"/trait
    out.mkdir(parents=True)
    log = out/"remmax.log"
    logs["log_"+trait] = log
    with TemporaryDirectory(prefix="remmax-") as tmp:
        work = Path(tmp)
        sites, missing = prepare(d,trait,observed,np.flatnonzero(variable),work,cfg)
        execute("remmax",["python","-I","-B",MODELS/"remmax_fit.py",str(P_CUT),
                          str(cfg["seed"]),str(cfg["max_iter"])],work,log)
        attempts = json.loads((work/"fit.json").read_text())
        for attempt in attempts:
            fits.append([trait,n,*(attempt.get(k,"NA") for k in FIT_COLUMNS[2:])])
        last = attempts[-1]
        fit = last["Status"]
        if fit != "CONVERGED":
            if (fit not in ("NOT_CONVERGED","UNVERIFIED","NOT_IDENTIFIABLE")
                    or (work/"epiAA").exists() or (work/"epiAA.anno").exists()):
                raise ValueError("GMAT 未通过方差验收却存在扫描结果或未知状态")
            return skip(fit,fit)
        vc = np.loadtxt(work/"epiAA.var.txt")
        if (not np.array_equal(vc,[last["A"],last["AA"],last["E"]])
                or not np.isfinite(vc).all() or min(vc)<=0
                or not 0<=last["Gradient"]<1e-6 or not 0<=last["Relative_Update"]<1e-8):
            raise ValueError("方差交接未通过双阈值和分量复核")
        raw = pairs(work/"epiAA",sites)
        anno = pairs(work/"epiAA.anno",sites,True)
    if set(anno) != {key for key,values in raw.items() if values[-1]<P_CUT}:
        raise ValueError("GMAT 精检过线对与位点注释不一致")
    if any(not np.allclose(raw[k],anno[k],rtol=1e-10,atol=0,equal_nan=True) for k in anno):
        raise ValueError("GMAT 注释改变了统计量")
    q,strict,bh,hub = adjust(raw,total,alpha,fit)
    hub[1] = sites[hub[1]][1] if hub[1] is not None else "NA"
    rows = []
    for key in sorted(q,key=lambda k:(raw[k][-1],k)):
        alleles = []
        for i in key:
            chrom,name,pos,ref,alt = sites[i]
            alleles.extend([name,chrom,pos,ref,alt,ref])
        flags = ["Yes" if key in group else "No" for group in (strict,bh)]
        rows.append([trait,"REMMAX_AA",n,*alleles,*raw[key],"OK",
                     "Yes" if key in anno else "No",q[key],*flags,fit])
    # 无效数值只留在独立诊断表。全部精检均异常时，不把命中数报成零。
    invalid = [key for key in raw if key not in q]
    if invalid:
        logs["invalid_"+trait] = out/"invalid_pairs.tsv"
        save(logs["invalid_"+trait],"Trait_ID SNP1 SNP2 EFF VAR CHI P_app P Status",
             ([trait,sites[i][1],sites[j][1],*raw[i,j],"INVALID_STATISTIC"] for i,j in invalid))
    status = "NO_VALID_TEST" if raw and not q else "OK"
    if status != "OK":
        hub = ["NA"]*5
    summary = [*base,len(raw),sum(k in anno for k in q),len(invalid),
               len(strict) if status=="OK" else "NA", len(bh) if status=="OK" else "NA",
               fit,",".join(map(str,vc)),status]
    return summary,[trait,*hub,status],rows,logs,fits,missing


def run(task):
    d = inputs(task)
    d.remmax = task.cfg
    parts = per_trait(scan, [(d,t) for t in d.traits], task.jobs)
    files = dict(summary=d.out/"summary.tsv",hub=d.out/"hub_audit.tsv",pairs=d.out/"epistasis_pairs.tsv.gz",
                 fit_audit=d.out/"fit_audit.tsv",imputation=d.out/"imputation.tsv")
    save(files["summary"], SUMMARY, (p[0] for p in parts))
    save(files["hub"], "Trait_ID BH_Hits Top_SNP Top_Count Share Warning Status", (p[1] for p in parts))
    save(files["fit_audit"], FIT_COLUMNS, (r for p in parts for r in p[4]))
    save(files["imputation"], MISSING_COLUMNS, (p[5] for p in parts))
    with gzip.open(files["pairs"],"xt",encoding="utf8",newline="") as stream:
        output = csv.writer(stream,delimiter="\t",lineterminator="\n")
        output.writerow(PAIR_COLUMNS.split())
        for summary,_,rows,logs,_,_ in parts:
            if summary[-1]=="OK" and (len(rows)+summary[9]!=summary[7] or summary[10]>len(rows)):
                raise ValueError("REMMAX 位点对计数不符")
            output.writerows(rows)
            files.update(logs)
    task.save(f"GMAT 2020.4.9。05G 共 {len(d.sites):,} 个 SNP，{len(parts)} 个性状，"
              f"{sum(p[0][-1]=='OK' for p in parts)} 个可判定。"
              "\n\n按性状筛选实测多态位点。一次填补后的同一份 BED 用于 K、AA、初筛和精检。"
              "前 200 轮使用原生初值。未收敛时复核零边界，有边界证据不再重试。"
              "否则在剩余预算内用表型方差定标重试一次。仅认证原生梯度 < 1e-6、相对更新 < 1e-8 且结论一致的正方差。"
              "不通过不扫描，命中数为 NA。详见 fit_audit.tsv 和 imputation.tsv。"
              "\n\n抽样十万对。保留有效精检对，精确 P < 1e-5 单列。无效对仅供诊断。"
              "互作效应按 BIM A2 即 REF 剂量记账。"
              f"严格互作 P < {d.rules['alpha']} / 全部 m(m−1)/2 对。BH 仅作探索，未报告对按 1 计算上界。"
              "BH 命中至少 20 对且单一位点占至少 20% 时警告。", **files)


if __name__ == "__main__":
    run(stage("06O"))
