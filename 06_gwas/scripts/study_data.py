"""06 的共同数据定义。BIM A1 是 ALT。BED 解码为 0/1/2 个 ALT，-1 表示缺失。"""
from pathlib import Path

import numpy as np

from common.files import records, unique, valid
from common.population import fam_ids
from common.settings import embedded

CODE = np.array([2,-1,1,0],dtype=np.int8)
LUT = CODE[(np.arange(256)[:,None]>>np.arange(0,8,2))&3]


def marker_rows(bim):
    previous = (0,0)
    with bim.open() as f:
        for line in f:
            c,key,_,pos,alt,ref = line.split()
            current = int(c),int(pos)
            if (current<=previous or current[1]<1 or key!=f"{c}:{pos}:{ref}:{alt}"
                    or alt==ref or any(a not in ("A","C","G","T") for a in (alt,ref))):
                raise ValueError(f"BIM 标记、顺序或等位基因错误 {key}")
            previous = current
            yield c,key,current[1],ref,alt


def bed_matrix(path,n,m):
    width = (n+3)//4
    with path.open("rb") as f:
        if f.read(3)!=b"\x6c\x1b\x01" or path.stat().st_size!=3+m*width:
            raise ValueError("BED 方向、长度或材料数错误")
    return np.memmap(path,dtype=np.uint8,mode="r",offset=3,shape=(m,width))


def decode(packed,n):
    return LUT[packed].reshape(*packed.shape[:-1],-1)[...,:n]


def read_covariates(path,ids):
    table = unique(records(path),"Sample_ID")
    if list(table)!=ids:
        raise ValueError("协变量与 FAM 顺序不符")
    names = list(table[ids[0]])[1:]
    if names!=["Intercept",*(f"PC{i+1}" for i in range(len(names)-1))]:
        raise ValueError("协变量列不连续")
    x = np.array([[float(r[k]) for k in names] for r in table.values()])
    if (not np.isfinite(x).all() or not (x[:,0]==1).all() or np.linalg.matrix_rank(x)!=len(names)):
        raise ValueError("截距、协变量数值或秩错误")
    return x


def check_response(y,cov,minimum):
    observed = np.isfinite(y)
    u,v = cov[observed],y[observed]
    if len(v)<max(minimum,u.shape[1]+2):
        return "TOO_FEW_OBSERVATIONS"
    if np.linalg.matrix_rank(u)!=u.shape[1]:
        return "DEPENDENT_COVARIATES"
    # 只对判秩的临时列做尺度统一。表型单位不应让截距在数值判秩时消失。
    if np.all(v == v[0]):
        return "CONSTANT_OR_CONFOUNDED"
    centered = v / np.abs(v).max()
    centered -= centered.mean()
    centered /= np.linalg.norm(centered)
    if np.linalg.matrix_rank(np.column_stack([u,centered]))<=u.shape[1]:
        return "CONSTANT_OR_CONFOUNDED"
    return "OK"


class Design:
    """从已交付的 06A 按编号恢复设计，不按表型删改 BED 和完整亲缘矩阵。"""
    def __init__(self,task,need_genotypes=True):
        self.out = task.out
        self.plan = unique(records(task.read("06A","plan","plan.tsv")),"Trait_ID")
        self.traits = [valid(t) for t,r in self.plan.items() if r["Use"]=="RUN"]
        self.chr = unique(records(task.read("06A","chromosomes","chromosomes.tsv")),"Chrom_ID")
        self.m = sum(int(r["SNPs"]) for r in self.chr.values())
        self.rules = embedded(task.read("06A","report","report.md"))
        if not self.traits or not self.m:
            raise ValueError("06A 没有可运行性状或标记")
        self.scan = self.rules["scan"]
        self.step = task.out.name[:3]
        if self.step=="06B" and task.cfg!=self.scan:
            raise ValueError("筛选条件与 06A 不同，请重新指定设计批次")
        if not need_genotypes:
            return
        self.ids = fam_ids(task.read("06A","fam"))
        self.n = len(self.ids)
        self.bed = task.read("06A","bed")
        self.bim = task.read("06A","bim")
        if self.bed.with_suffix(".bim")!=self.bim or self.bed.with_suffix(".fam")!=task.read("06A","fam"):
            raise ValueError("PLINK 三件套来源不同")
        self.k = task.read("06A","kinship")
        if list(unique(records(task.read("06A","kinship_ids")),"Sample_ID"))!=self.ids:
            raise ValueError("K 与 FAM 的编号不一致")
        self.cov = read_covariates(task.read("06A","covariates","covariates.tsv"),self.ids)
        values = unique(records(task.read("06A","phenotypes","phenotypes.tsv")),"Sample_ID")
        if list(values)!=self.ids or list(values[self.ids[0]])!=["Sample_ID",*self.traits]:
            raise ValueError("06A 表型与 FAM 行序或计划不匹配")
        self.y = {}
        for name in self.traits:
            y = np.array([np.nan if r[name]=="NA" else float(r[name]) for r in values.values()])
            row = self.plan[name]
            if (np.isinf(y).any() or np.isfinite(y).sum()!=int(row["N"]) or self.n!=int(row["Panel_N"])
                    or self.m!=int(row["SNPs"]) or self.cov.shape[1]!=self.rules["pcs"]+1
                    or check_response(y,self.cov[:,:1],self.rules["min_observed"])!="OK"):
                raise ValueError("06A 与实际拟合范围不符 "+name)
            self.y[name] = y

    def packed(self):
        return bed_matrix(self.bed,self.n,self.m)


def threshold(row,p):
    if p<=float(row["Study_Threshold"]):
        return "STUDY"
    return "TRAIT" if p<=float(row["Trait_Threshold"]) else "NONE"
