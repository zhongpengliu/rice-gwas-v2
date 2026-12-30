"""GEMMA 主检验和局部条件检验共用同一分型核对、Wald 检验和输出格式。"""
from collections import Counter
from tempfile import TemporaryDirectory
from pathlib import Path
from itertools import islice
import csv
import gzip
import math
import re

import numpy as np
from scipy.special import stdtr

from common.association import MODEL_CPU
from common.population import run_tool
from study_data import decode, marker_rows, threshold

CENTER_NOTE = ("GEMMA 模型保留截距，拟合前仅从非缺失表型中减去该批有效材料的均值，"
               "以减少浮点抵消。单次拟合固定一个 BLAS 线程。原始表型、效应单位和筛选阈值不变。")
STAT = "Chrom_ID Position Marker REF ALT N_Missing ALT_Freq Beta SE P Status Scope Lambda_REML Trait_ID Model Variant_ID CHR POS N Pass_Legacy".split()
COUNTS = "Scoped Tested Valid Invalid Filtered Missing MAF Monomorphic Collinear Trait_Hits Study_Hits".split()
SUMMARY = ["Trait_ID","N","PCs",*COUNTS,"Null_Vg","Null_Ve"]


def check_log(path,n,observed,columns,markers):
    text = path.read_text()
    def single(label):
        values = re.findall(r"^##\s+"+re.escape(label)+r"\s*=\s*(\S+)\s*$",text,re.M)
        if len(values)!=1:
            raise ValueError("GEMMA 缺少唯一的日志字段 "+label)
        return values[0]
    counts = {"total individuals":n,"analyzed individuals":observed,"covariates":columns,
              "phenotypes":1,"total SNPs/var":markers}
    for name,value in counts.items():
        if int(single("number of "+name))!=value:
            raise ValueError("GEMMA 实际输入或样本数改变 "+name)
    vg,ve = [float(single(key+" estimate in the null model")) for key in ("vg","ve")]
    if not (math.isfinite(vg) and math.isfinite(ve) and vg>=0 and ve>0):
        raise ValueError(f"GEMMA 零模型方差无效，未交付结果。请核对 {path}")
    return int(single("number of analyzed SNPs/var")),vg,ve


def numeric(row):
    values = [float(row[k]) if row[k] not in ("NA","-nan","NaN") else math.nan
              for k in ("beta","se","p_wald","l_remle")]
    beta,se,p,ratio = values
    if all(map(math.isfinite,values)) and se>0 and 0<p<=1 and ratio>0:
        return beta,se,p
    return None


def audit_wald(values,df):
    if not values:
        return
    beta,se,p = np.array(values).T
    calc = 2*stdtr(df,-np.abs(beta/se))
    with np.errstate(divide="ignore"):
        err = np.abs(np.log10(calc)-np.log10(p))
    if df<=0 or not np.isfinite(err).all() or err.max()>.00025:
        raise ValueError("Wald P 与效应、标准误、实际自由度不一致")


def screening(g,scan):
    """每个性状只用非缺失表型的材料计算缺失率、ALT 频率和单态。"""
    n = g.shape[1]
    missing = (g<0).sum(axis=1)
    called = n-missing
    af = (g.sum(axis=1)+missing)/(2*np.maximum(called,1))
    mono = ((g==0).any(axis=1).astype(int)+(g==1).any(axis=1)+(g==2).any(axis=1))<2
    limit = scan["min_maf"]
    status = np.where((called==0)|(missing/n>scan["max_missing"]),"Missing",
             np.where((af<limit)|(af>1-limit),"MAF",np.where(mono,"Monomorphic","")))
    return missing,af,status


def batches(d,observed,subset=None):
    packed = d.packed()
    if subset is not None:
        # 按面板行号读取局部标记，不为每个窗口重新解析完整 BIM。
        selected = sorted(subset.values())
        for start in range(0,len(selected),2048):
            indices,rows = zip(*selected[start:start+2048])
            g = decode(packed[list(indices)],d.n)[:,observed]
            yield rows,g,screening(g,d.scan)
        return
    markers = marker_rows(d.bim)
    for start in range(0,d.m,2048):
        block = packed[start:start+2048]
        rows = list(islice(markers,len(block)))
        if len(rows)!=len(block):
            raise ValueError("BIM 提前结束")
        g = decode(block,d.n)[:,observed]
        yield rows,g,screening(g,d.scan)
    if next(markers,None) is not None:
        raise ValueError("BIM 行数超过面板标记数")


def collinear(values,af,q):
    """按 GEMMA 0.98.5 的未中心化投影比判定，不能把任何缺行都解释为共线。"""
    if q.shape[1]==1:
        return False
    x = np.where(values<0,2*af,values)
    proj = x@q
    return float(proj@proj)>(.9999-1e-12)*float(x@x)


def identity(d,trait,chrom,key,pos,n,prob=None):
    model = {"06B":"GEMMA","06E":"GEMMA_CONDITIONAL","06F":"GEMMA_LOCO",
             "06G":"GEMMA_GROUP","06J":"GEMMA_PC"}[d.step]
    passed = "NA" if prob is None else str(int(prob<float(d.plan[trait]["Trait_Threshold"])))
    return [trait,model,key,str(chrom),str(pos),str(n),passed]


def normalize(d,trait,folder,raw,cov,subset):
    observed = np.isfinite(d.y[trait])
    n = int(observed.sum())
    ntest,vg,ve = check_log(folder/"gemma.log",d.n,n,cov.shape[1],d.m)
    df = n-cov.shape[1]-1
    q = np.linalg.qr(cov[observed])[0]
    counts = Counter()
    pending = []
    required = "chr rs ps n_miss allele1 allele0 af beta se p_wald l_remle".split()
    with raw.open() as src,gzip.open(folder/"statistics.tsv.gz","xt",compresslevel=4) as target:
        reader = csv.DictReader(src,delimiter="\t")
        header = reader.fieldnames or []
        if len(header)!=len(set(header)) or not set(required)<=set(header):
            raise ValueError("GEMMA 输出表头不符")
        print(*STAT,sep="\t",file=target)
        row = next(reader,None)
        for rows,g,(miss,af,reasons) in batches(d,observed,subset):
            for i,(chrom,key,pos,ref,alt) in enumerate(rows):
                counts["Scoped"]+=1
                freq = format(af[i],".12g") if miss[i]!=n else "NA"
                base = [chrom,str(pos),key,ref,alt,str(miss[i]),freq]
                reason = reasons[i]
                if row is None or row["rs"]!=key:
                    if not reason and collinear(g[i],af[i],q):
                        reason = "Collinear"
                    if not reason:
                        raise ValueError("符合条件的位点缺行或错序 "+key)
                    counts[reason]+=1
                    counts["Filtered"]+=1
                    target.write("\t".join([*base,"NA","NA","NA",reason.upper(),"NONE","NA",*identity(d,trait,chrom,key,pos,n)])+"\n")
                    continue
                if (reason or None in row or None in row.values()
                    or (row["chr"],int(row["ps"]),row["allele0"],row["allele1"])!=(chrom,pos,ref,alt)
                    or int(row["n_miss"])!=miss[i] or not abs(float(row["af"])-af[i])<=.000501):
                    raise ValueError("GEMMA 位点、方向、频率或缺失数异常 "+key)
                counts["Tested"]+=1
                vals = numeric(row)
                if vals is None:
                    counts["Invalid"]+=1
                    status,scope = "INVALID_STAT","NONE"
                else:
                    pending.append(vals)
                    counts["Valid"]+=1
                    status,scope = "OK",threshold(d.plan[trait],vals[2])
                    counts["Trait_Hits"]+=scope!="NONE"
                    counts["Study_Hits"]+=scope=="STUDY"
                    if len(pending)>=4096:
                        audit_wald(pending,df)
                        pending.clear()
                target.write("\t".join([*base,row["beta"],row["se"],row["p_wald"],status,scope,row["l_remle"],*identity(d,trait,chrom,key,pos,n,vals[2] if vals else None)])+"\n")
                row = next(reader,None)
        audit_wald(pending,df)
    total = len(subset) if subset is not None else d.m
    if row is not None or ntest!=counts["Tested"] or ntest+counts["Filtered"]!=total or counts["Scoped"]!=total:
        raise ValueError("GEMMA 每行、日志、过滤和输入位点数不一致")
    return dict(zip(SUMMARY,[trait,n,d.cov.shape[1]-1,*(counts[k] for k in COUNTS),vg,ve],strict=True))


def centered_response(y,cov):
    """固定效应含截距，减常数只移动截距。保留 NA 和原单位，不改 06A 交接表。"""
    if cov.shape[0]!=len(y) or not np.all(cov[:,0]==1):
        raise ValueError("混合模型设计缺少截距或行数不符")
    observed = np.isfinite(y)
    if not observed.any() or np.isinf(y).any():
        raise ValueError("没有可用的有限表型或含无穷值")
    z = y-y[observed].mean()
    if not np.isfinite(z[observed]).all():
        raise ValueError("表型中心化超出数值范围")
    return z


def fit(d,trait,folder,cov,subset=None):
    """保持 FAM 顺序，用 NA 排除缺失表型。K 由当前分析方案明确指定。"""
    folder.mkdir()
    with TemporaryDirectory(dir=folder) as work:
        tmp = Path(work)
        y = centered_response(d.y[trait],cov)
        with (tmp/"y.txt").open("x") as f:
            for value in y:
                print(format(value,".17g") if np.isfinite(value) else "NA",file=f)
        np.savetxt(tmp/"cov.txt",cov,fmt="%.17g")
        command = [*MODEL_CPU,"gemma","-bfile",d.bed.with_suffix(""),"-p","y.txt","-c","cov.txt","-k",d.k,
                   "-lmm",1,"-miss",d.scan["max_missing"],"-maf",d.scan["min_maf"],"-hwe",0,"-r2",.9999,
                   "-outdir",tmp,"-o","fit"]
        if subset is not None:
            if not subset:
                raise ValueError("未指定可检验的局部标记")
            (tmp/"scope.txt").write_text("\n".join(sorted(subset))+"\n")
            command+=["-snps","scope.txt"]
        run_tool("gwas",command,tmp,folder/"gemma.stdout")
        (tmp/"fit.log.txt").rename(folder/"gemma.log")
        return normalize(d,trait,folder,tmp/"fit.assoc.txt",cov,subset)
