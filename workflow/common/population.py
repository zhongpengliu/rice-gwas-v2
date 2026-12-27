"""把每个矩阵的行与主面板材料一一对应。"""
import numpy as np
from .bed import samples,markers,read,decode
from .files import records


def lengths(path):
    data={r["Chrom_ID"]:int(r["Length"]) for r in records(path) if r["Chrom_ID"]}
    if set(data)!={str(i+1) for i in range(len(data))} or not data or min(data.values())<1:
        raise ValueError("缺少目标序列长度")
    return data


def kinship(file,n):
    k=np.loadtxt(file,ndmin=2)
    if (k.shape!=(n,n) or not np.isfinite(k).all() or np.min(k.diagonal())<=0
            or not np.allclose(k,k.T,atol=1e-8,rtol=0)
            or np.max(np.abs(k.mean(axis=1)))>1e-6 or np.linalg.eigvalsh(k)[0]<-1e-6):
        raise ValueError("亲缘矩阵维度、取值、中心化、对称性或半正定性不符")
    return k


def covariates(file,ids,npc):
    rows=list(records(file))
    if ([r["Sample_ID"] for r in rows]!=ids
            or list(rows[0])!=["Sample_ID",*[f"PC{i+1}" for i in range(npc)]]):
        raise ValueError("PC 编号或顺序不符")
    matrix=np.array([[float(x) for x in list(row.values())[1:]] for row in rows])
    if not np.isfinite(matrix).all() or not np.allclose(matrix.T@matrix,np.eye(npc),atol=1e-4):
        raise ValueError("PC 非正交或非有限")
    return np.column_stack([np.ones(len(ids)),matrix])


def check_subset(prefix,subset,ids,wanted):
    """按位置比对标记和全部剂量，忽略 BED 最后一字节中的填充位。"""
    if samples(subset)!=ids:
        raise ValueError("剪枝后样本不符")
    source,n=read(prefix)
    dest,_=read(subset)
    selected=markers(subset)
    j=0
    for i,m in enumerate(markers(prefix)):
        if m[1] not in wanted:
            continue
        if next(selected,None)!=m or j>=len(dest) or not np.array_equal(decode(source[i],n),decode(dest[j],n)):
            raise ValueError("剪枝改变标记、等位基因或分型 "+m[1])
        j+=1
    if next(selected,None) or j!=len(wanted) or j!=len(dest):
        raise ValueError("剪枝结果与保留名单不符")
