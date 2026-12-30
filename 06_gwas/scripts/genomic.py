"""LOCO 和分群分析的基因型计算，沿用 05C 的全标记方差标准化定义。"""
from pathlib import Path
import gzip

import numpy as np

from mixed_model import identity,STAT,batches,collinear,fit
from study_data import decode


def contribution(packed,n):
    """按块计算 Z'Z 与多态位点数，缺失剂量填本面板观察均值后中心化。"""
    total = np.zeros((n,n))
    used = 0
    for start in range(0,len(packed),2048):
        x = decode(packed[start:start+2048],n).astype(float)
        missing = x<0
        x[missing] = 0
        x-=(x.sum(axis=1)/np.maximum(1,n-missing.sum(axis=1)))[:,None]
        x[missing] = 0
        var = np.mean(x*x,axis=1)
        good = var>0
        z = x[good]/np.sqrt(var[good,None])
        total+=z.T@z
        used+=len(z)
    return total,used


def write_matrix(path,k):
    n = len(k)
    if (k.shape!=(n,n) or not np.isfinite(k).all() or np.max(abs(k-k.T))>1e-8
            or np.max(abs(k.mean(axis=1)))>1e-6 or np.linalg.eigvalsh(k)[0]<-1e-6):
        raise ValueError("亲缘矩阵数值、维度、对称性、中心化或半正定性不符")
    with path.open("x") as f:
        np.savetxt(f,k,fmt="%.17g",delimiter="\t")


def excluded_rows(d,t):
    """子面板可能没有任何可检验位点。遇到第一个合格位点即可交给 GEMMA。"""
    observed = np.isfinite(d.y[t])
    q = np.linalg.qr(d.cov[observed])[0]
    for rows,g,(missing,af,reasons) in batches(d,observed):
        for i,(c,key,pos,ref,alt) in enumerate(rows):
            why = reasons[i]
            if not why and collinear(g[i],af[i],q):
                why = "Collinear"
            if not why:
                yield None
                return
            freq = "NA" if missing[i]==g.shape[1] else format(af[i],".12g")
            yield [c,key,pos,ref,alt,missing[i],freq,why.upper()]


def scan(d,t,folder):
    if any(row is None for row in excluded_rows(d,t)):
        return fit(d,t,folder,d.cov)
    # 此范围全部被明确过滤，不用空 GWAS 结果冒充软件运行成功。
    folder.mkdir()
    count = 0
    with gzip.open(folder/"statistics.tsv.gz","xt",compresslevel=4) as f:
        print(*STAT,sep="\t",file=f)
        for c,key,pos,ref,alt,miss,af,why in excluded_rows(d,t):
            print(c,pos,key,ref,alt,miss,af,"NA","NA","NA",why,"NONE","NA",*identity(d,t,c,key,pos,int(np.isfinite(d.y[t]).sum())),sep="\t",file=f)
            count+=1
    if count!=d.m:
        raise ValueError("未检验标记未能全部登记")
    return dict(Tested=0,Valid=0,Filtered=count,Invalid=0)


def plink(d,folder,name,options):
    """03E 数字染色体均为常染色体，固定 A1 和 FAM 顺序。"""
    from common.population import run_tool
    cmd = ["plink","--bfile",d.bed.with_suffix(""),"--keep-allele-order","--allow-no-sex",
           "--chr-set",max(map(int,d.chr)),"no-x","no-y","no-xy","no-mt",
           "--threads",1,"--memory",max(1024,512+d.m//2000),*options,"--out",name]
    run_tool("gwas",cmd,folder,folder/(name+".stdout"))
    return folder/name
