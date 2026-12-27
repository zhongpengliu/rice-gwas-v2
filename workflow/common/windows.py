"""按实际物理跨度和 SNP 数共同分窗。重叠位点的主窗口只由切口位置决定。"""
from bisect import bisect_right
import numpy as np
from .bed import markers,read,decode
from .regions import mean_fill


def windows(lst,start,end,span,cap):
    """lst 按坐标递增，含 BED 序号、标记、位置、REF、ALT。"""
    if span<2 or cap<2 or start<1 or end<start:
        raise ValueError("非法窗口上限")
    coordinates=[v[2] for v in lst]
    if not lst:
        return
    if (coordinates[0]<start or coordinates[-1]>end or
            any(b<=a for a,b in zip(coordinates,coordinates[1:]))):
        raise ValueError("窗口位点越界或未排序")
    lo=0
    while lo<len(lst):
        hi=min(lo+cap,bisect_right(coordinates,coordinates[lo]+span-1))
        left=max(start if lo==0 else coordinates[lo],coordinates[hi-1]-span+1)
        right=min(end if hi==len(lst) else coordinates[hi-1],left+span-1)
        yield left,right,lst[lo:hi]
        if hi==len(lst):
            break
        lo+=max(1,(hi-lo)//2)


def clearance(left,right,position,start,end):
    if not start<=left<=position<=right<=end:
        raise ValueError("窗口净距坐标错误")
    # 仅人为截断端参与净距。自然边界没有切口。
    return min([position-left if left>start else np.inf,right-position if right<end else np.inf])


def selected(d,locus):
    chrom=locus["Chrom_ID"]
    a,b=int(locus["Start"]),int(locus["End"])
    minimum=d.cfg["finemapping"]["min_maf"]
    bed,n=read(d.prefix)
    lst=[]
    for i,(c,key,pos,ref,alt) in enumerate(markers(d.prefix)):
        if c!=chrom or not a<=pos<=b:
            continue
        x=decode(bed[i],n)[d.use]
        called=x[x>=0]
        if len(called)>1 and np.ptp(called):
            f=called.mean()/2
            if min(f,1-f)+1e-14>=minimum:
                lst.append((i,key,pos,ref,alt))
    rules=d.cfg["regions"]
    for left,right,chunk in windows(lst,a,b,rules["max_window_bp"],rules["max_snps"]):
        raw=decode(bed[[v[0] for v in chunk]],n)[:,d.use].T
        filled=np.column_stack([mean_fill(v,np.ones(d.n,bool)) for v in raw.T])
        yield left,right,chunk,raw,filled
