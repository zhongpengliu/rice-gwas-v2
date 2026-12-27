"""坐标统一为映射后的染色体号与 1 起始闭区间。各窗口单独保留。"""
from itertools import combinations
import numpy as np
from .files import receive,records
from .bed import markers,read,decode
from .association import from_fit


def bounds(pos,pad,length):
    if not 1<=pos<=length or pad<0:
        raise ValueError("无效的种子坐标或侧翼")
    return max(1,pos-pad),min(length,pos+pad)


def merge(hits,lengths,rules):
    windows=[]
    for h in sorted(hits,key=lambda r:(int(r["Chrom_ID"]),int(r["Position"]),r["Marker"])):
        c=h["Chrom_ID"]
        left,right=bounds(int(h["Position"]),rules["seed_pad_bp"],lengths[c])
        if not windows or windows[-1][0]!=c or left>windows[-1][2]+rules["merge_gap_bp"]+1:
            windows.append([c,left,right,[h]])
        else:
            windows[-1][2]=max(windows[-1][2],right)
            windows[-1][3].append(h)
    return windows


def r2(x,y):
    valid=(x>=0)&(y>=0)
    n=int(valid.sum())
    if n<3 or np.ptp(x[valid])==0 or np.ptp(y[valid])==0:
        return n,None
    return n,min(1.,float(np.corrcoef(x[valid],y[valid])[0,1])**2)


def clusters(leads,x,cutoff):
    components=list(range(len(leads)))
    edges=[]
    def find(i):
        while components[i]!=i:
            components[i]=components[components[i]]
            i=components[i]
        return i
    for i,j in combinations(range(len(leads)),2):
        if leads[i]["Chrom_ID"]!=leads[j]["Chrom_ID"]:
            continue
        n,value=r2(x[i],x[j])
        linked=value is not None and value>=cutoff
        if linked:
            a,b=find(i),find(j)
            components[max(a,b)]=min(a,b)
        edges.append([leads[i]["Marker"],leads[j]["Marker"],n,"NA" if value is None else value,int(linked)])
    labels={}
    names=[labels.setdefault(find(i),"LD"+str(len(labels)+1)) for i in range(len(leads))]
    return names,edges


def local(root,owner,folder):
    files=receive(root,folder,owner)
    b=files["association_table"].parent
    if b.parent!=folder.parent or not b.name.startswith("06B_"):
        raise ValueError("区间的关联来源不符")
    design,fit,summary=from_fit(root,b,owner)
    return design,fit,summary,list(records(files["regions"]))


def dosages(d,keys):
    packed,n=read(d.prefix)
    values={}
    for i,(_,key,*_) in enumerate(markers(d.prefix)):
        if key in keys:
            values[key]=decode(packed[i],n)
    if set(values)!=set(keys):
        raise ValueError("局部标记未在原始面板中全部找到")
    return values


def mean_fill(x,mask):
    values=x.astype(float)
    good=(values>=0)&mask
    if not good.any():
        raise ValueError("局部标记在可用表型中缺少分型")
    values[values<0]=values[good].mean()
    return values
