"""静态出版图与网页共用相同的有效 P 值。全体用于统计，图形仅对超密的散点抽稀。"""
import base64
from io import BytesIO
import numpy as np
from scipy.stats import beta,chi2
from common.files import records


def points(filename,plan,summary,sizes):
    n=int(summary["Valid"])
    if n<1:
        raise ValueError("没有可绘制的检验")
    keys=list(sizes)
    lengths=np.array([int(sizes[k]["Length"]) for k in keys])
    offsets=np.r_[0,np.cumsum(lengths[:-1])]
    p=np.empty(n)
    bp=np.empty(n,dtype=np.int64)
    group=np.empty(n,dtype=np.int32)
    peaks=[]
    prev=0
    i=bad=0
    for row in records(filename):
        c=int(row["Chrom_ID"])-1
        pos=int(row["Position"])
        if not (0<=c<len(keys) and 0<pos<=lengths[c] and offsets[c]+pos>prev):
            raise ValueError("绘图坐标越界或重复")
        prev=offsets[c]+pos
        if row["Status"]=="INVALID_STAT":
            bad+=1
            continue
        v=float(row["P"])
        if row["Status"]!="OK" or i>=n or not 0<v<=1:
            raise ValueError("图表中出现非法统计量")
        p[i],bp[i],group[i]=v,prev,c
        if not peaks or v<peaks[0][1]:
            peaks=[(row["Marker"],v,i)]
        i+=1
    q=float(plan["Study_Threshold"])
    t=float(plan["Trait_Threshold"])
    if (i!=n or bad!=int(summary["Invalid"]) or i+bad!=int(summary["Tested"])
            or np.count_nonzero(p<=t)!=int(summary["Trait_Hits"])
            or np.count_nonzero(p<=q)!=int(summary["Study_Hits"])):
        raise ValueError("绘图数量与汇总不一致")
    inflation=float(chi2.isf(np.median(p),1)/chi2.ppf(.5,1))
    return p,bp,group,offsets,lengths,peaks[0],inflation


def thin(bp,p):
    if len(p)<=60000:
        return np.arange(len(p))
    # 每个物理位置箱保留最高点，并均匀取样展示背景。不会影响全量统计或阈值。
    bins=np.minimum(4999,(bp/bp.max()*5000).astype(int))
    low=np.full(5000,np.inf)
    np.minimum.at(low,bins,p)
    best=np.full(5000,len(p),dtype=int)
    at=np.flatnonzero(p==low[bins])
    np.minimum.at(best,bins[at],at)
    return np.unique(np.r_[best[best<len(p)],np.linspace(0,len(p)-1,55000,dtype=int)])


def plot(outpath,filename,plan,summary,sizes):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator
    p,bp,group,offset,lengths,peak,inflation=points(filename,plan,summary,sizes)
    colors=["#125753","#63a6a2"]
    fig,(man,qq)=plt.subplots(1,2,figsize=(12.8,3.55),gridspec_kw={"width_ratios":[3,1],"wspace":.20})
    fig.subplots_adjust(left=.054,bottom=.17,right=.983,top=.86)
    for ax in (man,qq):
        ax.set_axisbelow(True)
        ax.grid(axis="y",lw=.6,color="#dce4e3")
        ax.tick_params(axis="both",labelsize=8,colors="#45585a",length=0,pad=5)
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#b6c8c5")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    display=thin(bp,p)
    y=-np.log10(p)
    study=float(plan["Study_Threshold"])
    trait=float(plan["Trait_Threshold"])
    for parity in (0,1):
        sel=display[(group[display]%2==parity)&(p[display]>trait)]
        man.scatter(bp[sel],y[sel],s=8 if len(p)<2000 else 3,color=colors[parity],alpha=.77,linewidths=0)
    for thresh,color in ((trait,"#a16921"),(study,"#c54927")):
        if thresh!=study or color=="#c54927":
            man.axhline(-np.log10(thresh),lw=1,ls=(0,(4,3)),color=color)
        sel=display[(p[display]<=thresh)&((p[display]>study) if thresh!=study else True)]
        man.scatter(bp[sel],y[sel],s=16,c=color,edgecolors="white",linewidths=.3,zorder=3)
    top=max(1.,float(y.max()),-np.log10(study))
    if peak[1]<=trait:
        man.annotate(peak[0],(bp[peak[2]],y[peak[2]]),xytext=(0,8),textcoords="offset points",fontsize=8,
                     color="#913a22",ha="left" if bp[peak[2]]<lengths.sum()*.5 else "right")
    man.set_xlim(0,lengths.sum())
    man.set_ylim(0,top*1.14)
    step=max(1,int(np.ceil(len(sizes)/24)))
    man.set_xticks((offset+lengths*.5)[::step],list(sizes)[::step])
    man.set_xlabel("Chromosome",fontsize=9,color="#405759")
    man.set_ylabel(r"$-\log_{10}(P)$",fontsize=9,color="#405759")
    man.set_title("Manhattan",loc="left",fontsize=11,weight="bold",color="#173e3c",pad=9)
    n=len(p)
    ordered=np.sort(p)
    ranks=np.unique(np.r_[np.geomspace(1,n,min(n,1500)).astype(int),n])
    expected=-np.log10((ranks-.5)/n)
    lower=-np.log10(beta.ppf(.975,ranks,n+1-ranks))
    upper=-np.log10(beta.ppf(.025,ranks,n+1-ranks))
    observed=-np.log10(ordered[ranks-1])
    qq.fill_between(expected,lower,upper,color="#daeae6")
    edge=max(1.,float(expected.max())*1.08)
    qq.plot([0,edge],[0,edge],lw=1,color="#75a8a1")
    qq.scatter(expected,observed,s=9,linewidths=0,c=np.where(ordered[ranks-1]<=study,"#c54927","#154c4b"))
    qq.set_xlim(0,edge)
    qq.set_ylim(0,max(edge,float(observed.max()),float(upper.max()))*1.06)
    qq.xaxis.set_major_locator(MaxNLocator(nbins=4))
    qq.set_title("Q–Q",loc="left",fontsize=11,weight="bold",color="#173e3c",pad=9)
    qq.set_title(r"$\lambda_{GC}$ = "+f"{inflation:.3f}",loc="right",fontsize=9,color="#496360",pad=9)
    qq.set_xlabel(r"Expected $-\log_{10}(P)$",fontsize=9,color="#405759")
    qq.set_ylabel(r"Observed $-\log_{10}(P)$",fontsize=9,color="#405759")
    fig.savefig(outpath,dpi=175,facecolor="white")
    # 手机端分开排版，避免整张宽图横向截断。使用相同的坐标和数值。
    compact=[]
    fig.set_size_inches(5.1,3.1)
    for shown,hidden in ((man,qq),(qq,man)):
        shown.set_visible(True)
        hidden.set_visible(False)
        shown.set_position([.13,.17,.825,.67])
        buf=BytesIO()
        fig.savefig(buf,dpi=155,facecolor="white")
        compact.append(base64.b64encode(buf.getvalue()).decode("ascii"))
    plt.close(fig)
    return dict(peak=peak[0],minimum=peak[1],inflation=inflation,displayed=len(display),mobile=compact)
