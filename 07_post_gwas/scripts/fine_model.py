"""07C 数值计算。用 06B 同一零模型形成匹配的 z 和 LD。未收敛窗口只返回诊断。"""
from bisect import bisect_left,bisect_right
from region_logic import tiles
from collections import defaultdict
import math

import numpy as np
import susieinf

from common.files import records,unique
from common.settings import embedded
from matched_ld import build_model,z_ld_ratio
from mixed_model import check_log
from study_data import decode
from variance_profile import (fit_profile,stable_sets,boundary_ties,MAX_SWEEPS,
                              SCORE_LIMIT,PROFILE_TOL,STABLE_SWEEPS)

BASE = "Trait_ID Region_ID Window_ID CHR VCF_Chrom Start End Cut_Left Cut_Right"
SUMMARY = (BASE+" N Input_SNPs Unusable_06B Low_MAF Constant Collinear Model_SNPs Null_Vg Null_Ve "
           "Z_LD_Ratio Iterations Stable_Sweeps Delta_PIP Delta_Variance Projected_Score Sigma2 Tau2 "
           "Tau_Lower_Bound CS_Count Status Score_Eligible LD_Plot_Status")
PIPS = (BASE+" Variant_ID POS REF ALT N MAF Z PIP CS")
CS = (BASE+" CS Size Variant_ID POS Coverage Purity_Min_Abs_R Cutoff_Ties_Inside Cutoff_Ties_Outside")


def load_windows(d,idx):
    task = d.task
    settings = embedded(task.read("07B","report","report.md"))
    if settings["grading"]!="legacy":
        raise ValueError("07C 需要已完成完整分级的 07B")
    regions = {t:{} for t in d.traits}
    for q in records(task.read("07B","regions","regions.tsv")):
        t,key,c = q["Trait_ID"],q["Region_ID"],q["CHR"]
        if (t not in regions or key in regions[t] or q["VCF_Chrom"]!=d.names.get(c)
                or not 1<=int(q["Start"])<=int(q["Rep_BP"])<=int(q["End"])<=d.limits[c]
                or q["Rep_SNP"].split(":")[:2]!=[c,q["Rep_BP"]]):
            raise ValueError("07B 区间或代表位点错误 "+key)
        regions[t][key]=q
    windows,seen,covered = defaultdict(list),set(),set()
    for row in records(task.read("07B","windows","windows.tsv")):
        t,k,w,c = [row[key] for key in ("Trait_ID","Region_ID","Window_ID","CHR")]
        q = regions[t][k]
        l,r,a,b = [int(row[field]) for field in ("Start","End","Region_Start","Region_End")]
        if ((t,w) in seen or row["Evidence_Tier"] not in ("Tier 1","Tier 2")
                or not a<=l<=r<=b or r-l+1>settings["max_window_bp"]
                or [int(q["Start"]),int(q["End"])]!=[a,b]
                or any(q[key]!=row[key] for key in ("CHR","VCF_Chrom","Evidence_Tier","Rep_SNP"))
                or [int(row["Cut_Left"]),int(row["Cut_Right"])]!=[int(l>a),int(r<b)]):
            raise ValueError("07B 窗口来源、切口或跨度不符 "+w)
        p = idx.positions[c]
        first,last = bisect_left(p,l),bisect_right(p,r)
        if not 1<=last-first==int(row["SNPs"])<=settings["max_snps"]:
            raise ValueError("07B 窗口计数与 03E 不符 "+w)
        row["lo"],row["hi"] = idx.offset[c]+first,idx.offset[c]+last
        seen.add((t,w))
        if l<=int(q["Rep_BP"])<=r:
            covered.add((t,k))
        windows[t].append(row)
    expected = {(t,k) for t,qs in regions.items() for k,q in qs.items() if q["Evidence_Tier"] in ("Tier 1","Tier 2")}
    if covered!=expected:
        raise ValueError("定位窗口未完整覆盖 Tier 1/2 的代表位点")
    # 防止合法坐标的非主峰窗口被漏交或重叠交付。
    actual = defaultdict(list)
    for t,items in windows.items():
        for r in items:
            actual[t,r["Region_ID"]].append(tuple(int(r[f]) for f in ("Start","End","SNPs")))
    for t,k in expected:
        q = regions[t][k]
        spans = tiles(idx.positions[q["CHR"]],int(q["Start"]),int(q["End"]),
                      settings["max_window_bp"],settings["max_snps"])
        if list(spans)!=actual[t,k]:
            raise ValueError("定位窗口存在缺口、错序或重复 "+k)
    return regions,windows


def kinship(d):
    task = d.task
    if (task.read("05C","kinship")!=d.k or task.read("05C","ids")!=task.read("06A","kinship_ids")
            or task.read("05B","pcs")!=task.read("06A","pcs")):
        raise ValueError("亲缘或协变量来源与 06A 不同")
    pcs = unique(records(task.read("05B","pcs")),"Sample_ID")
    matrix = np.array([[1]+[float(row[f"PC{i+1}"]) for i in range(d.rules["pcs"])] for row in pcs.values()])
    if list(pcs)!=d.ids or not np.array_equal(matrix,d.cov):
        raise ValueError("PC 或有效 ID 顺序与 06B 不同")
    k = np.loadtxt(d.k,ndmin=2)
    if (k.shape!=(d.n,d.n) or not np.isfinite(k).all() or not np.allclose(k,k.T,atol=1e-8,rtol=0)
            or np.linalg.eigvalsh(k)[0]<-1e-6):
        raise ValueError("05C K 矩阵不合格")
    return k


def null_model(d,t,k):
    s = d.main[t]
    mask = np.isfinite(d.y[t])
    n = int(mask.sum())
    if s["Status"]!="OK":
        return mask,None
    log = d.task.read("06B","log_"+t,"traits/"+t+"/gemma.log")
    tested,vg,ve = check_log(log,d.n,n,d.cov.shape[1],d.m)
    if tested!=int(s["Tested"]) or vg!=float(s["Null_Vg"]) or ve!=float(s["Null_Ve"]):
        raise ValueError("06B 的零模型或实测计数与日志不符 "+t)
    model = build_model(k[np.ix_(mask,mask)],d.cov[mask],d.y[t][mask],vg/ve,1.)
    return mask,model


def prepare_window(g,valid,maf,model):
    """先用有表型材料的实测分型计算 MAF，再做与 06B 一致的均值填补。"""
    called = (g>=0).sum(axis=1)
    alt = np.maximum(g,0).sum(axis=1)
    means = alt/np.maximum(called,1)
    freq = np.minimum(alt,2*called-alt)/np.maximum(2*called,1)
    low = valid & ((freq<maf)|(called==0))
    ix = np.flatnonzero(valid & ~low)
    x = g[ix].T.astype(float)
    x -= means[ix]
    x[g[ix].T<0] = 0.
    scale = np.sqrt(np.mean(x*x,axis=0))
    usable = scale>1e-8
    x,ix = x[:,usable]/scale[usable],ix[usable]
    zmat,z,keep = model.scores(x)
    ix = ix[keep]
    counts = [int((~valid).sum()),int(low.sum()),int((~usable).sum()),int((~keep).sum()),len(ix)]
    if sum(counts)!=len(g):
        raise ValueError("窗口位点去向不完整")
    return zmat,z,ix,freq[ix],counts


def converged(fit):
    m = fit["diagnostics"]
    return (isinstance(fit["converged"],(bool,np.bool_)) and bool(fit["converged"])
            and STABLE_SWEEPS<=m["stable_sweeps"]<=m["iterations"]<=MAX_SWEEPS
            and 0<=m["pip_delta"]<PROFILE_TOL and 0<=m["scaled_variance_delta"]<PROFILE_TOL
            and 0<=m["max_projected_score"]<=SCORE_LIMIT)


def solve(x,z,keys,cfg):
    n,p = x.shape
    ratio = z_ld_ratio(x,z,1.)
    if ratio>1+1e-8:
        raise ValueError("z 与 LD 的配套检验失败")
    ld = (x.T@x)/n
    if not np.isfinite(ld).all() or not np.allclose(ld,ld.T) or not np.allclose(ld.diagonal(),1,rtol=0,atol=1e-9):
        raise ValueError("配套 LD 非对称或对角线异常")
    # LD 由同一矩阵的 Gram 积构造。谱分解时仅截断浮点舍入造成的微小负值。
    fit = fit_profile(susieinf.susie,z,ld,n,cfg["effects"],1.)
    report = fit["diagnostics"]
    sigma,tau = fit["sigmasq"],fit["tausq"]
    stats = [ratio,report["iterations"],report["stable_sweeps"],report["pip_delta"],
             report["scaled_variance_delta"],report["max_projected_score"],sigma,tau,int(math.isclose(tau,1e-12,rel_tol=1e-6))]
    if not converged(fit):
        return stats,None,[],[]
    prob = np.asarray(fit["PIP"])
    if (prob.shape!=(p,cfg["effects"]) or not np.isfinite(prob).all() or (prob<0).any()
            or (prob>1).any() or not np.allclose(prob.sum(axis=0),1.,atol=1e-9,rtol=0)
            or not 0<sigma<math.inf or not 0<=tau<math.inf):
        raise ValueError("收敛窗口的方差或 PIP 矩阵无效")
    pip = 1.-np.prod(1.-prob,axis=1)
    raw = susieinf.cred(prob,coverage=cfg["coverage"],purity=cfg["purity"],LD=ld,dedup=True)
    sets = stable_sets(prob,raw,x,keys,cfg["coverage"])
    ties = boundary_ties(prob,sets,keys,cfg["coverage"])
    groups = []
    for i,indices in enumerate(sets,1):
        mass = float(prob[indices].sum(axis=0).max())
        purity = float(np.abs(ld[np.ix_(indices,indices)]).min())
        if (mass<cfg["coverage"]-1e-12 or purity<cfg["purity"]-1e-12 or not indices
                or len(indices)!=len(set(indices))):
            raise ValueError("SuSiE 可信集覆盖率或成员异常")
        label = "CS"+str(i)
        evidence = [t for t in ties if t["cs"]==label]
        sides = [",".join(sorted({s for t in evidence for s in t[k]})) or "NA" for k in ("inside","outside")]
        groups.append((label,indices,mass,purity,*sides))
    return stats,pip,groups,ties


def window(d,t,row,idx,metadata,mask,model,cfg):
    """返回本窗核算表和正式记录。未收敛时两个明细表都为空。"""
    prefix = [row[k] for k in BASE.split()]
    lo,hi = row["lo"],row["hi"]
    n = int(mask.sum())
    result = prefix+[n,hi-lo]
    if model is None:
        return result+["NA"]*16+["NA","NO_VALID_NULL",0],[],[]
    rows = [metadata[i] for i in range(lo,hi)]
    genotypes = decode(idx.bed[lo:hi],d.n)[:,mask]
    valid = np.array([r[1]=="OK" for r in rows])
    x,z,ix,freq,counts = prepare_window(genotypes,valid,cfg["min_maf"],model)
    result+=counts+[d.main[t]["Null_Vg"],d.main[t]["Null_Ve"]]
    if len(ix)<2:
        return result+["NA"]*9+["NA","TOO_FEW_SNPS",0],[],[]
    keys = [rows[i][0][1] for i in ix]
    stats,pip,groups,ties = solve(x,z,keys,cfg)
    if pip is None:
        return result+stats+["NA","NOT_CONVERGED",0],[],[]
    cs = []
    labels = defaultdict(list)
    for label,indices,coverage,purity,inside,outside in groups:
        for j in indices:
            labels[j].append(label)
            cs.append(prefix+[label,len(indices),keys[j],rows[ix[j]][0][2],coverage,purity,inside,outside])
    pips = []
    for j,i in enumerate(ix):
        _,key,pos,ref,alt = rows[i][0]
        pips.append(prefix+[key,pos,ref,alt,n,freq[j],z[j],pip[j],",".join(labels[j]) or "NA"])
    return result+stats+[len(groups),"CONVERGED",1],pips,cs
