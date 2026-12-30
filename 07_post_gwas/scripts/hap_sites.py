"""07F。在 03C 所有 KEEP 上按原计数筛 03A 位点。02B 原始资料只用于 DP 复核。"""
from dataclasses import dataclass
from fractions import Fraction
from contextlib import ExitStack

import numpy as np
import pysam

from common.files import records,unique

AUDIT=("Trait_ID Region_ID Gene_ID Region Chrom Start End Variant_ID POS REF ALT N Called Missing_N "
       "Het_N Missing_Rate Het_Rate In_03E Status")
DEPTH=("Trait_ID Region_ID Gene_ID Sample_ID Phenotyped Genotype_Group Call_Rate Body_N Body_DP Left_N "
       "Left_DP Right_N Right_DP High_Depth Depth_Audit_Status")


def vet(gt,cfg):
    if len(gt)==0 or not np.isin(gt,[-1,0,1,2]).all():
        raise ValueError("非法或空 GT")
    n=len(gt)
    called=gt[gt>=0]
    c=len(called)
    h=int(np.sum(called==1))
    if c==0:
        status="ALL_MISSING"
    elif called.sum() in (0,2*c):
        status="MONOMORPHIC"
    elif Fraction(n-c,n)>Fraction(str(cfg["site_max_missing"])):
        status="HIGH_MISSING"
    elif Fraction(h,c)>Fraction(str(cfg["site_max_het"])):
        status="HIGH_HET"
    else:
        status="PASS"
    return [n,c,n-c,h,(n-c)/n,h/c if c else "NA"],status


def classify(matrix):
    """按基因组顺序编码 0=REF 纯合、2=ALT 纯合。先区分全缺失与部分缺失。"""
    missing=(matrix<0).sum(axis=1)
    het=(matrix==1).any(axis=1)
    whole=(missing==0)&~het
    labels=np.full(len(matrix),"Partial_Missing",dtype=object)
    labels[missing==matrix.shape[1]]="Untyped"
    labels[(missing==0)&het]="Heterozygous"
    sequences,codes=np.unique(matrix[whole],axis=0,return_inverse=True)
    names=[f"Hap_{i+1:03d}" for i in range(len(sequences))]
    labels[whole]=[names[i] for i in codes.flatten()]
    return labels,{name:"".join(map(str,s)) for name,s in zip(names,sequences)}


def variant(r,c):
    if len(r.alleles)!=2 or r.ref==r.alts[0] or any(a not in ("A","C","G","T") for a in r.alleles):
        raise ValueError(f"03A/03E 含非双等位 SNP {c}:{r.pos}")
    return f"{c}:{r.pos}:{r.ref}:{r.alts[0]}"


def dosage(r,ids):
    def value(gt):
        if gt==(None,None):
            return -1
        if len(gt)!=2 or any(a not in (0,1) for a in gt):
            raise ValueError(f"03A 掩蔽后仍有非二倍体或半缺失 GT {r.contig}:{r.pos}")
        return sum(gt)
    return np.fromiter((value(r.samples[s]["GT"]) for s in ids),dtype=np.int8,count=len(ids))


def raw_depth(raw,c,chrom,lo,hi,ids,targets,pad,length):
    """区域及两侧平均非缺失 FORMAT/DP。核对变异键，即使无 DP 也不能放行缺记录。"""
    count=np.zeros((3,len(ids)),int)
    total=np.zeros_like(count,dtype=float)
    has_dp="DP" in raw.header.formats
    expected=set(targets)
    seen=set()
    for r in raw.fetch(chrom,max(0,lo-1-pad),min(length,hi+pad)):
        if not max(1,lo-pad)<=r.pos<=min(length,hi+pad):
            continue
        part=1 if r.pos<lo else 2 if r.pos>hi else 0
        if not part and len(r.alleles)==2:
            k=f"{c}:{r.pos}:{r.ref}:{r.alts[0]}"
            if k in expected:
                if k in seen:
                    raise ValueError("02B 重复变异 "+k)
                seen.add(k)
        if not has_dp or "DP" not in r.format:
            continue
        values=[r.samples[s]["DP"] for s in ids]
        if any(v is not None and (type(v) is not int or v<0) for v in values):
            raise ValueError(f"02B 无效 DP {chrom}:{r.pos}")
        dp=np.array(values,dtype=float)
        ok=np.isfinite(dp)
        count[part]+=ok
        total[part,ok]+=dp[ok]
    if seen!=expected:
        raise ValueError("原始变异与 03A 身份不一致 "+str(sorted(expected-seen)[:3]))
    mean=np.divide(total,count,out=np.full_like(total,np.nan),where=count>0)
    return count,mean,has_dp


def region(row,length,up):
    lo,hi=int(row["Start"]),int(row["End"])
    if not 1<=lo<=hi<=length or row["Strand"] not in ("+","-"):
        raise ValueError("无法确定候选基因链向或坐标")
    promoter=(max(1,lo-up),lo-1) if row["Strand"]=="+" else (hi+1,min(length,hi+up))
    return {"GeneBody":(lo,hi),"PromoterFallback":promoter}


@dataclass
class Calls:
    scope:str
    status:str
    labels:np.ndarray
    sequences:dict
    audit:list
    depth:tuple


class Reader(ExitStack):
    """同一面板同一基因只提取一次，所有性状复用。"""
    def __init__(self,task,design):
        super().__init__()
        self.task,self.d=task,design
        self.ids=design.ids
        self.names={c:r["VCF_Chrom"] for c,r in design.chr.items()}
        self.length={c:int(r["Length"]) for c,r in design.chr.items()}
        self.bcf={}
        self.original=list(unique(records(task.read("02B","samples")),"Sample_ID"))
        self.paths=unique((r for r in records(task.read("03A","calls")) if r["Chrom_ID"]),"Chrom_ID")
        keep_ids=set(self.ids)
        keep=task.read("03C","keep")
        if (keep.read_text().splitlines()!=self.ids or task.read("03E","keep")!=keep
                or [x for x in self.original if x in keep_ids]!=self.ids):
            raise ValueError("03C KEEP、02B、03E 样本或顺序不一致")
        if (task.read("02D","genotype_table")!=task.sources["panel_table"]
                or task.read("02E","reference_table")!=task.read("02B","reference_table")
                or task.read("06A","phenotype_table")!=task.sources["trait_export_table"]):
            raise ValueError("02D/02E/04D 的面板、参考或性状来源冲突")
        sample=[r for r in records(task.read("03E","checks")) if r["Type"]=="SAMPLE"]
        if [r["Name"] for r in sample]!=self.ids or any(int(r["SNPs"])!=design.m for r in sample):
            raise ValueError("03E 样本核对表与面板不一致")
        self.rates=np.array([(design.m-int(r["Missing_N"]))/design.m for r in sample])
        if not np.all((self.rates>=0)&(self.rates<=1)):
            raise ValueError("全局分型率无效")

    def __enter__(self):
        try:
            self.raw=self.open("02B","variants","index",self.original)
            self.panel=self.open("03E","vcf","index",self.ids)
        except Exception:
            self.close()
            raise
        return self

    def open(self,step,alias,idx,expected):
        path=self.task.read(step,alias)
        index_file=self.task.read(step,idx)
        f=self.enter_context(pysam.VariantFile(str(path),index_filename=str(index_file)))
        if list(f.header.samples)!=expected or f.index is None:
            raise ValueError(f"索引或样本顺序不符 {path}")
        return f

    def masked(self,c):
        if c not in self.bcf:
            r=self.paths[c]
            if r["VCF_Chrom"]!=self.names[c] or not r["File"]:
                raise ValueError("03A 染色体不符 "+c)
            self.bcf[c]=self.open("03A","bcf_"+c,"csi_"+c,self.original)
        return self.bcf[c]

    def peak(self,q):
        c,p=q["CHR"],int(q["Rep_BP"])
        hits=[dosage(r,self.ids) for r in self.panel.fetch(self.names[c],p-1,p)
              if variant(r,c)==q["Rep_SNP"]]
        if len(hits)!=1:
            raise ValueError("03E 代表位点缺失或重复")
        return np.where(hits[0]<0,np.nan,hits[0])

    def gene(self,row,up):
        c=row["CHR"]
        chrom=self.names[c]
        cfg=self.task.cfg
        source=self.masked(c)
        intervals=region(row,self.length[c],up)
        for scope,(lo,hi) in intervals.items():
            sites={}
            if hi>=lo:
                for r in source.fetch(chrom,lo-1,hi):
                    k=variant(r,c)
                    if k in sites:
                        raise ValueError("03A 重复变异 "+k)
                    sites[k]=(r.pos,r.ref,r.alts[0],dosage(r,self.ids))
            # 即使 03A 基因体没有记录，也先确认 03E 没有矛盾的位点，再决定能否回退。
            retained=set()
            if hi>=lo:
                for r in self.panel.fetch(chrom,lo-1,hi):
                    k=variant(r,c)
                    if k not in sites or k in retained or not np.array_equal(sites[k][3],dosage(r,self.ids)):
                        raise ValueError(f"03E 与 03A 分型不一致 {k}")
                    retained.add(k)
            if sites:
                break
        # 染色体端点的启动子可以为空，不产生越界查询。
        if hi<lo:
            lo,hi=intervals["GeneBody"]
        eligible,audit=[],[]
        for k in sorted(sites,key=lambda v:(sites[v][0],v)):
            pos,ref,alt,gt=sites[k]
            numbers,status=vet(gt,cfg)
            audit.append([scope,chrom,lo,hi,k,pos,ref,alt,*numbers,int(k in retained),status])
            if status=="PASS":
                eligible.append(gt)
        depth=raw_depth(self.raw,c,chrom,lo,hi,self.ids,sites,cfg["flank_bp"],self.length[c])
        if not eligible:
            label="NO_ELIGIBLE_SITE" if sites else "NO_VARIANTS"
            return Calls(scope,label,np.full(len(self.ids),label,dtype=object),{},audit,depth)
        labels,seqs=classify(np.column_stack(eligible))
        return Calls(scope,"OK" if seqs else "NO_COMPLETE_HAPLOTYPE",labels,seqs,audit,depth)
