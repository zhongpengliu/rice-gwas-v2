"""按 FAM 的原始顺序读取 PLINK 1 SNP-major 格式。剂量为 ALT 个数，-1 表示缺失。"""
from pathlib import Path
import numpy as np


def samples(prefix):
    lines=Path(str(prefix)+".fam").read_text().splitlines()
    names=[]
    for line in lines:
        row=line.split()
        if len(row)!=6 or row[0]!=row[1]:
            raise ValueError("FID 与 IID 应与本面板文本编号一致")
        names.append(row[1])
    if not names or len(set(names))!=len(names):
        raise ValueError("样本为空或重复")
    return names


def markers(prefix):
    with Path(str(prefix)+".bim").open() as f:
        prev=(0,0)
        for line in f:
            chrom,snp,_,pos,alt,ref=line.split()
            key=int(chrom),int(pos)
            if key<=prev or key[1]<1 or snp!=f"{chrom}:{pos}:{ref}:{alt}":
                raise ValueError(f"位点顺序、坐标或等位基因错误 {snp}")
            prev=key
            yield chrom,snp,int(pos),ref,alt


def encode(dosage):
    code=np.array([3,2,0,1],dtype=np.uint8)[dosage]
    packed=np.zeros((len(code)+3)//4,dtype=np.uint8)
    for i in range(4):
        part=code[i::4]
        packed[:len(part)] |= part << (2*i)
    return packed.tobytes()


def read(prefix):
    n=len(samples(prefix))
    width=(n+3)//4
    path=Path(str(prefix)+".bed")
    chunks=path.stat().st_size-3
    with path.open("rb") as f:
        if f.read(3)!=b"\x6c\x1b\x01" or chunks<=0 or chunks%width:
            raise ValueError("BED 文件头、长度或 SNP 顺序格式错误")
    packed=np.memmap(path,dtype=np.uint8,mode="r",offset=3,shape=(chunks//width,width))
    return packed,n


CODES=np.array([2,-1,1,0],dtype=np.int8)
LOOKUP=CODES[(np.arange(256)[:,None] >> (np.arange(4)*2)) & 3]


def decode(packed,n):
    a=np.asarray(packed)
    return LOOKUP[a].reshape(*a.shape[:-1],-1)[...,:n]


def panel_files(folder,name="main"):
    return {suffix:folder/f"{name}.{suffix}" for suffix in ("bed","bim","fam")}
