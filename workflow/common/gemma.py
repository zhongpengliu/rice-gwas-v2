"""将原始 GEMMA 结果与 FAM、BIM、BED、程序日志逐一核对。"""
import csv
import re
import numpy as np
from scipy.special import stdtr
from .bed import read,markers,decode
from .matched_ld import gemma_null
from .tools import tool

STAT="Chrom_ID Position Marker REF ALT N_Missing ALT_Freq Beta SE P Status Scope".split()
FILTER="Chrom_ID Position Marker Reason".split()
SUMMARY=("Trait_ID Chrom_ID N Scoped Tested Filtered Invalid Valid Study_Hits Trait_Hits VG VE").split()


def audit_p(values,df):
    if not values:
        return
    beta,se,p=np.asarray(values).T
    calc=2*stdtr(df,-np.abs(beta/se))
    with np.errstate(divide="ignore"):
        error=np.abs(np.log10(calc)-np.log10(p))
    if df<=0 or not np.isfinite(error).all() or error.max()>0.00025:
        raise ValueError("Wald P 与效应、标准误、自由度不一致")


def check_fields(row):
    b,s,p=[float(row[k]) for k in ("beta","se","p_wald")]
    if not np.isfinite([b,s,p]).all() or s<=0 or not 0<p<=1:
        return None
    return b,s,p


def log_count(text,field):
    found=re.findall(r"^## number of "+field+r"\s*=\s*(\d+)\s*$",text,re.M)
    if len(found)!=1:
        raise ValueError("程序日志缺少唯一计数 "+field)
    return int(found[0])


def check_log(path,design,ncov):
    log=path.read_text()
    expected={"total individuals":len(design.ids),"analyzed individuals":design.n,"covariates":ncov,
              "phenotypes":1,"total SNPs/var":design.m}
    if any(log_count(log,key)!=count for key,count in expected.items()):
        raise ValueError("模型实际材料、位点或协变量数量改变")
    return log_count(log,"analyzed SNPs/var"),gemma_null(path)


def restriction(d,values):
    miss=int(np.count_nonzero(values<0))
    called=d.n-miss
    af=(int(values.sum())+miss)/(2*called) if called else 0.
    rules=d.cfg["scan"]
    if not called or miss/d.n>rules["gemma_max_missing"]:
        return miss,af,"MISSING"
    if min(af,1-af)+1e-14<rules["gemma_min_maf"]:
        return miss,af,"MAF"
    if np.ptp(values[values>=0])==0:
        return miss,af,"MONOMORPHIC"
    return miss,af,""


def normalize(d,folder,scope,cov,chrom):
    """程序报告测试数必须和物理行数相符。无效数值保留状态，不能参与选峰。"""
    ntested,(vg,ve)=check_log(folder/"fit.log.txt",d,cov.shape[1])
    df=d.n-cov.shape[1]-1
    bed,n=read(d.prefix)
    total=tested=filtered=bad=study=individual=0
    pending=[]
    with (folder/"fit.assoc.txt").open() as f,(folder/"statistics.tsv").open("x") as dest, \
         (folder/"filtered.tsv").open("x") as removed:
        print(*STAT,sep="\t",file=dest)
        print(*FILTER,sep="\t",file=removed)
        reader=csv.DictReader(f,delimiter="\t")
        required={"chr","rs","ps","n_miss","allele1","allele0","af","beta","se","p_wald"}
        if not required<=set(reader.fieldnames or []):
            raise ValueError("GEMMA 输出字段缺失")
        row=next(reader,None)
        for i,(c,key,pos,ref,alt) in enumerate(markers(d.prefix)):
            if scope is not None and key not in scope:
                continue
            total+=1
            values=decode(bed[i],n)[d.use]
            miss,af,reason=restriction(d,values)
            if row is None or row["rs"]!=key:
                if not reason:
                    # GEMMA 还会移除几乎被已有协变量解释的标记。只对缺行进行额外核实。
                    v=values.astype(float)
                    v[v<0]=2*af
                    active=cov[d.use]
                    residual=v-active@np.linalg.lstsq(active,v,rcond=None)[0]
                    if residual@residual>0.000101*((v-v.mean())**2).sum():
                        raise ValueError("符合条件的位点在 GEMMA 结果中缺行或错序 "+key)
                    reason="COVARIATE_COLLINEAR"
                print(c,pos,key,reason,sep="\t",file=removed)
                filtered+=1
                continue
            if (reason or (row["chr"],int(row["ps"]),row["allele0"],row["allele1"])!=(c,pos,ref,alt)
                    or int(row["n_miss"])!=miss or not abs(float(row["af"])-af)<=.00051):
                raise ValueError("GEMMA 坐标、等位基因或有效分型不符 "+key)
            tested+=1
            stats=check_fields(row)
            if stats is None:
                status,label="INVALID_STAT","NONE"
                bad+=1
            else:
                p=stats[2]
                pending.append(stats)
                if len(pending)==8192:
                    audit_p(pending,df)
                    pending=[]
                status="OK"
                study+=int(p<=d.threshold)
                individual+=int(p<=d.individual)
                label="STUDY" if p<=d.threshold else "TRAIT" if p<=d.individual else "NONE"
            print(c,pos,key,ref,alt,miss,af,row["beta"],row["se"],row["p_wald"],status,label,sep="\t",file=dest)
            row=next(reader,None)
        audit_p(pending,df)
        if row is not None or tested!=ntested or tested+filtered!=total or (scope is not None and len(scope)!=total):
            raise ValueError("程序日志与结果物理行数、输入范围不符")
    if tested==bad:
        raise ValueError("无有效检验")
    return [d.trait,chrom,d.n,total,tested,filtered,bad,tested-bad,study,individual,vg,ve]


def fit(d,out,scope=None,cov=None,chrom="ALL"):
    if cov is None:
        cov=d.cov
    if np.linalg.matrix_rank(cov[d.use])!=cov.shape[1] or d.n<=cov.shape[1]+1:
        raise ValueError("协变量秩或剩余自由度不足")
    d.vector(out)
    np.savetxt(out/"cov.txt",cov,fmt="%.17g")
    rules=d.cfg["scan"]
    args=["gemma","-bfile",d.prefix,"-p","y.txt","-k",d.files["kinship"],"-c","cov.txt",
          "-lmm",1,"-miss",rules["gemma_max_missing"],"-maf",rules["gemma_min_maf"],"-hwe",0,
          "-outdir",out,"-o","fit"]
    if scope is not None:
        if not scope:
            raise ValueError("目标区域无标记")
        with (out/"keep.txt").open("x") as dest:
            for key in sorted(scope):
                print(key,file=dest)
        args.extend(["-snps","keep.txt"])
    tool("gwas",args,out,"gemma.stdout")
    return normalize(d,out,scope,cov,chrom)
