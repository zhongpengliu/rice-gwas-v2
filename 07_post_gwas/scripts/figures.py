"""07I 的六类图。图注、表格和网页使用同一批数据。只向本批 figures 目录写入。"""
from collections import defaultdict
from itertools import combinations
from math import log10
from pathlib import Path
import gzip
import warnings

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, colors
from matplotlib.ticker import MaxNLocator
import numpy as np

from common.study_workers import ordered
from common.candidate_tables import key,REGION,read_gz
from model_evidence import MODELS
from post_data import probability
from delivery_audit import check_scan_hit

INK="#163247"
MUTED="#516979"
TEAL="#007D70"
ORANGE="#BB5528"
BLUE="#3474A4"
LIGHT="#E3EDF0"
PALETTE=[TEAL,BLUE,ORANGE,"#875C9F","#C6902F","#468EAF"]
TIERS={"Tier 1":TEAL,"Tier 2":ORANGE,"Tier 3":"#8CA4AD","NOT_GRADED":"#A8A8A8"}
CATEGORIES=["01_phenotype","02_gwas","03_loci","04_candidates","05_robustness","06_breeding"]


def short(value,n=32):
    value=str(value)
    return value if len(value)<=n else value[:n//2-1]+".."+value[-(n//2-1):]


def pages(rows,limit):
    for i in range(0,len(rows),limit):
        yield i//limit+1,rows[i:i+limit]


def canvas(d,title,subtitle,h=5.6):
    fig=plt.figure(figsize=(10,h),facecolor="white")
    fig.text(.067,1-.33/h,title,fontsize=15,color=INK,weight="bold")
    fig.text(.067,1-.58/h,subtitle,color=MUTED,fontsize=9)
    m=d.info
    fig.text(.067,.15/h,f"{m['Data_Use']}   /   {m['Delivery_Scope']}   {m['Delivery_Coverage']}   /   Batch {short(m['Batch_ID'])}   /   "
             f"07G {m['Correction_Coverage']}   /   {m['Mode']}   /   {m['Fusion_Rule']}",fontsize=8,color=MUTED)
    fig.text(.95,.15/h,"RICE GWAS    5.0",fontsize=8,color=TEAL,ha="right",weight="bold")
    return fig


def empty(ax,text):
    ax.text(.5,.5,text,color=MUTED,ha="center",va="center",transform=ax.transAxes)
    ax.set_axis_off()


def save(d,plots,fig,category,slug,title,traits=()):
    options=d.task.cfg["figures"]
    folder=d.out/"figures"/CATEGORIES[category-1]
    output={}
    for ext in options["formats"]:
        path=folder/(slug+"."+ext)
        if path.exists():
            raise FileExistsError(str(path))
        meta={"CreationDate":None,"Creator":"rice_gwas v5.0.0","Title":title} if ext=="pdf" else {"Title":title}
        with warnings.catch_warnings():
            warnings.filterwarnings("error",message="Glyph .* missing.*")
            fig.savefig(path,dpi=options["dpi"],format=ext,metadata=meta,bbox_inches="tight",pad_inches=.15)
        output[ext]=path
    plt.close(fig)
    plots.append(dict(category=category,title=title,traits=tuple(traits),files=output))


def heat(ax,matrix,cols,rows,limit=1):
    img=ax.imshow(matrix,vmin=-limit,vmax=limit,cmap="BrBG",aspect="auto",interpolation="nearest")
    ax.set_xticks(range(len(cols)),[short(c,17) for c in cols],rotation=30,ha="right")
    ax.set_yticks(range(len(rows)),[short(r,24) for r in rows])
    ax.set_facecolor("#E7ECEF")
    return img


def background(d,plots):
    fig=canvas(d,"Population structure",f"Panel   /   {d.n:,} accessions     /     Grouping   {d.group_source}")
    ax=fig.add_axes([.10,.18,.64,.63])
    if d.pc.shape[1]>=2:
        for i,name in enumerate(d.group_codes):
            chosen=np.array([g==name for g in d.labels])
            label=d.group_codes[name]
            ax.scatter(*d.pc[chosen,:2].T,s=18,edgecolors="white",linewidths=.25,
                       color=PALETTE[i%len(PALETTE)] if name else MUTED,label=f"{label}   n={chosen.sum()}")
        if len(d.group_codes)<=15:
            ax.legend(loc="upper left",bbox_to_anchor=(1.03,1),frameon=False)
        ax.set(xlabel="PC 1",ylabel="PC 2")
        ax.grid(color=LIGHT,lw=.65)
    else:
        empty(ax,"PC 2 unavailable")
    save(d,plots,fig,1,"structure","群体结构与分组")
    for p,traits in pages(d.traits,12):
        for q,other in pages(d.traits,12):
            if q>p or len(d.traits)==1:
                continue
            corr=np.full((len(traits),len(other)),np.nan)
            for i,t in enumerate(traits):
                for j,u in enumerate(other):
                    x,y=d.y[t],d.y[u]
                    ok=np.isfinite(x)&np.isfinite(y)
                    if ok.sum()>=3 and np.ptp(x[ok]) and np.ptp(y[ok]):
                        corr[i,j]=np.corrcoef(x[ok],y[ok])[0,1]
            fig=canvas(d,"Trait correlations","Pairwise observations   /   Pearson r     /     Grey cells are not estimable",7.5)
            ax=fig.add_axes([.23,.23,.61,.62])
            img=heat(ax,corr,other,traits)
            fig.colorbar(img,cax=fig.add_axes([.88,.23,.015,.62]))
            save(d,plots,fig,1,f"correlation_{p}_{q}","本批性状相关性",dict.fromkeys(traits+other))
    for i,t in enumerate(d.traits,1):
        y=d.y[t]
        fig=canvas(d,short(t,54)+"   /   Phenotype",f"Observed   {np.isfinite(y).sum()} of {d.n}     /     Source   04D     /     {d.group_source}")
        ax=fig.add_axes([.10,.18,.35,.60])
        ax.hist(y[np.isfinite(y)],bins="auto",color=TEAL,edgecolor="white",linewidth=.65)
        ax.set(xlabel="Observed value",ylabel="Accessions",title="Distribution")
        ax=fig.add_axes([.56,.18,.39,.60])
        groups=[(v,y[np.array([x==g for x in d.labels])&np.isfinite(y)]) for g,v in d.group_codes.items()]
        groups=[(g,v) for g,v in groups if len(v)]
        if groups and len(groups)<=20:
            boxes=ax.boxplot([a for _,a in groups],patch_artist=True,showfliers=False,widths=.48,
                             medianprops=dict(color=INK,lw=1.5),tick_labels=[g for g,_ in groups])
            for j,((label,a),box) in enumerate(zip(groups,boxes["boxes"]),1):
                box.set(facecolor=LIGHT,edgecolor=MUTED)
                jitter=np.sin(np.arange(len(a))*2.41)*.16
                ax.scatter(j+jitter,a,s=4,alpha=.48,color=PALETTE[(j-1)%len(PALETTE)])
            ax.tick_params(axis="x",rotation=45 if len(groups)>7 else 0)
            ax.set_title("All observed values by group")
        else:
            empty(ax,"See group counts in workbook")
        save(d,plots,fig,1,f"trait_{i:04}",t+" · 表型分布与分组",[t])


def scan(d,t,anchors):
    """只保留本性状的定长数值数组，避免把所有性状的百万行统计表合并到内存。"""
    good=d.main[t]["Status"]
    effects={}
    remaining=d.primary_source[t].copy()
    if good not in ("OK","NO_VALID_TEST"):
        if remaining:
            raise ValueError(f"主检验不可用但有 06C 命中 {t}")
        return None,effects
    values=np.full(d.m,np.nan)
    for i,(marker,r) in enumerate(d.gemma(t)):
        if r["Status"]=="OK":
            p=probability(r["P"])
            check_scan_hit(d,t,marker[1],r,p,remaining)
            values[i]=-log10(float(p)) if float(p)>0 else -float(p.log10())
        if marker[1] in anchors:
            effects[marker[1]]=(r["Status"],r["Beta"],r["P"])
    if remaining:
        raise ValueError(f"06C 发现与 06B 原始扫描不一致 {t} {min(remaining)}")
    return values,effects


def association(d,plots,t,i,values,idx):
    info=d.plan[t]
    valid=values[np.isfinite(values)] if values is not None else []
    fig=canvas(d,short(t,48)+"   /   GEMMA",
               f"N = {info['N']}     /     {len(valid):,} valid tests     /     ALT dosage     /     {d.main[t]['Status']}")
    ax=fig.add_axes([.085,.18,.57,.60])
    qq=fig.add_axes([.76,.18,.19,.60])
    if len(valid):
        shift=0
        ticks=[]
        for j,c in enumerate(d.chr):
            x=np.asarray(idx.positions[c])
            start=idx.offset[c]
            y=values[start:start+len(x)]
            ax.scatter((x+shift)/1e6,y,s=5 if d.m<25000 else .6,color=(BLUE,TEAL)[j%2],
                       rasterized=True,linewidths=0)
            ticks.append((shift+d.limits[c]*.5)/1e6)
            shift+=d.limits[c]
        for label,field,color in [("Trait","Trait_Threshold",ORANGE),("Study","Study_Threshold",INK)]:
            ax.axhline(-log10(float(info[field])),color=color,lw=1,ls="--",label=label)
        ax.set_xticks(ticks,list(d.chr),rotation=60 if len(ticks)>18 else 0)
        ax.set(xlim=(0,shift/1e6),xlabel="Chromosome ID",ylabel="-log10(P)")
        ax.legend(ncol=2,loc="lower left",bbox_to_anchor=(0,1.015),frameon=False)
        valid.sort()
        pick=np.unique(np.geomspace(1,len(valid),min(3000,len(valid))).astype(int))-1
        xp=-np.log10((pick+.5)/len(valid))
        qq.plot([0,max(xp)],[0,max(xp)],color=MUTED,ls="--",lw=.9)
        qq.scatter(xp,valid[::-1][pick],s=6,color=ORANGE,lw=0)
        qq.set(xlabel="Expected",ylabel="Observed",title="QQ   /   -log10(P)")
    else:
        empty(ax,"No valid test")
        qq.axis("off")
    save(d,plots,fig,2,f"scan_{i:04}",t+" · 曼哈顿图与 QQ 图",[t])


def model_grid(d,plots):
    lookup={(r["Trait_ID"],r["Step"]):r for r in d.models+d.exploration}
    steps=[*d.settings["07H"]["models"],"06N"]
    for p,traits in pages(d.traits,14):
        fig=canvas(d,"Model coverage","Valid tests per trait   /   Shading = valid tests divided by M   /   Last column is exploratory",6.8)
        ax=fig.add_axes([.20,.24,.74,.60])
        ratios=np.full((len(traits),len(steps)),np.nan)
        for i,t in enumerate(traits):
            for j,s in enumerate(steps):
                row=lookup[t,s]
                v=row["Valid"]
                available=row["Status"]=="OK" and v!="NA"
                if available:
                    ratios[i,j]=int(v)/d.m
                ax.text(j,i,f"{int(v):,}" if available else "-",va="center",ha="center",
                        fontsize=8,color="white" if ratios[i,j]>.6 else INK)
        ax.imshow(ratios,aspect="auto",vmin=0,vmax=1,cmap="BuGn")
        ax.axvline(len(steps)-1.5,color="white",linewidth=4)
        ax.set_xticks(range(len(steps)),[MODELS[s] for s in steps],rotation=32,ha="right")
        ax.get_xticklabels()[-1].set_color(ORANGE)
        ax.set_yticks(range(len(traits)),[short(t,19) for t in traits])
        save(d,plots,fig,2,f"model_coverage_{p}","正式设置与 06N 探索层的有效检验数",traits)


def ld_matrix(task,w):
    """07C 的 LDBlockShow 三角矩阵。大窗口等间距选取最多 400 个标记用于显示。"""
    t,wid=w["Trait_ID"],w["Window_ID"]
    def source(suffix):
        return task.read("07C",f"ld_{t}_{wid}_{suffix}",f"ldblocks/{t}/{wid}.{suffix}")
    with gzip.open(source("site.gz"),"rt") as f:
        points=[row.split()[:2] for row in f if row.strip()]
    n=len(points)
    if n<2 or any(c!=w["VCF_Chrom"] or not int(w["Start"])<=int(x)<=int(w["End"]) for c,x in points):
        raise ValueError("07C 的 LD 位点与窗口不符")
    keep=np.linspace(0,n-1,min(400,n),dtype=int)
    lookup={int(idx):j for j,idx in enumerate(keep)}
    view=np.eye(len(keep))
    with gzip.open(source("TriangleV.gz"),"rt") as f:
        if "R^2" not in next(f,""):
            raise ValueError("缺少 r² 标识")
        for i,line in zip(range(n-1),f,strict=True):
            cols=line.split()
            if len(cols)!=n-i-1:
                raise ValueError("07C 的 LD 矩阵少列")
            if i in lookup:
                j=lookup[i]
                vals=np.array([float(cols[v-i-1]) for v in keep[j+1:]])
                if np.isinf(vals).any() or ((vals<0)|(vals>1)).any():
                    raise ValueError("07C 的 LD 值越界")
                view[j,j+1:]=view[j+1:,j]=vals
    return n,view


def locus(d,plots,w,seq,values,idx,variants):
    t,q=key(w,REGION)
    chrom=w["CHR"]
    lo,hi=int(w["Start"]),int(w["End"])
    r=d.by_region[t,q]
    bp=int(r["Rep_BP"])
    subtitle=f"Chr {chrom}    /    {lo:,} - {hi:,} bp    /    {r['Evidence_Tier']}    /    {w['Status']}    /    {d.info['Mode']}"
    fig=canvas(d,f"{short(t)}    /    {q}    /    {w['Window_ID']}",subtitle,7.0)
    top=fig.add_axes([.10,.62,.49,.21])
    pip=fig.add_axes([.10,.35,.49,.18],sharex=top)
    track=fig.add_axes([.10,.16,.49,.11],sharex=top)
    ld=fig.add_axes([.68,.36,.26,.38])
    pos=np.asarray(idx.positions[chrom])
    a,b=np.searchsorted(pos,[lo,hi+1])
    if values is not None:
        j=idx.offset[chrom]
        top.scatter(pos[a:b]/1000,values[j+a:j+b],s=11,c=BLUE,lw=0)
    top.axhline(-log10(float(d.plan[t]["Trait_Threshold"])),ls="--",color=ORANGE,lw=.9)
    top.set(ylabel="-log10(P)",title="GEMMA    /    trait threshold")
    top.tick_params(labelbottom=False)
    pip.tick_params(labelbottom=False)
    subset=[v for v in d.pips[t,q] if v["Window_ID"]==w["Window_ID"]]
    if subset:
        pip.scatter([int(v["POS"])/1000 for v in subset],[float(v["PIP"]) for v in subset],s=14,lw=0,
                    c=[TEAL if v["CS"]!="NA" else "#8DA0B0" for v in subset])
    else:
        pip.text(.5,.5,"No eligible PIP",ha="center",transform=pip.transAxes,color=MUTED)
    pip.set(ylabel="PIP",ylim=(-.04,1.06),title="Fine mapping    /    teal marks credible sets")
    for axis in (top,pip):
        if lo<=bp<=hi:
            axis.axvline(bp/1000,color=ORANGE,ls=":",lw=1)
    for i,(gid,g) in enumerate(d.interval_genes[t,q]):
        start,end=int(g["Start"]),int(g["End"])
        if start<=hi and end>=lo:
            y=i%3
            color=TEAL if (t,q,gid) in d.selected else "#94AEBC"
            track.plot([max(lo,start)/1000,min(hi,end)/1000],[y,y],lw=2.5,c=color)
            track.scatter((min(hi,end) if g["Strand"]=="+" else max(lo,start))/1000,y,
                          marker=">" if g["Strand"]=="+" else "<",s=16,c=color)
    marks=[p/1000 for p in variants[chrom] if lo<=p<=hi]
    if marks:
        track.scatter(marks,[-1]*len(marks),s=14,marker="|",color=ORANGE)
    track.set(ylim=(-1.6,2.6),yticks=[],xlabel="Physical position (kb)",title="Gene spans    /    orange marks high or moderate impact")
    track.set_xlim((lo-.5)/1000,(hi+.5)/1000)
    if w["LD_Plot_Status"] in ("OK","PARTIAL_SITE_FILTER"):
        n,view=ld_matrix(d.task,w)
        im=ld.imshow(view,aspect="auto",cmap="YlOrRd",vmin=0,vmax=1,interpolation="nearest")
        ld.set(xticks=[],yticks=[],title=f"Observed LD    /    {len(view)} of {n} SNPs")
        fig.colorbar(im,cax=fig.add_axes([.68,.31,.26,.016]),orientation="horizontal",label="Pairwise r²   /   marker order")
    else:
        empty(ld,"LD   /   "+w["LD_Plot_Status"])
    save(d,plots,fig,3,f"window_{seq:05}",f"{t} · {q} · {w['Window_ID']} 局部关联、基因与 LD",[t])


def candidates(d,plots):
    cap=int(d.info["Mode"][0])
    for page,rows in pages(d.candidates,12):
        fig=canvas(d,"Candidate evidence",f"Ranked within region     /     {d.info['Mode']}     /     Grey tiles denote unavailable dimensions",6.8)
        ax=fig.add_axes([.34,.17,.24,.63])
        tiles=np.array([[float(r[f"Dim{j}"]) if r[f"Dim{j}"]!="NA" else np.nan for j in range(1,cap+1)] for r in rows])
        ax.imshow(tiles,aspect="auto",cmap=colors.ListedColormap(["#DFECE9",TEAL]),vmin=0,vmax=1)
        ax.set_facecolor("#C1C9D1")
        for (i,j),v in np.ndenumerate(tiles):
            ax.text(j,i,"NA" if np.isnan(v) else str(int(v)),ha="center",va="center",color="white" if v==1 else INK,fontsize=8)
        ax.set_xticks(range(cap),["PIP","MAGMA","Impact","Pilaf"][:cap],rotation=28,ha="right",fontsize=8)
        ax.set_yticks(range(len(rows)),[short(r["Trait_ID"],10)+" / "+r["Region_ID"]+" / "+short(r["Gene_ID"],20) for r in rows],fontsize=8)
        ax.set_title("Evidence dimensions")
        bars=fig.add_axes([.65,.17,.29,.63])
        bars.barh(range(len(rows)),[int(r["Score"]) for r in rows],color=TEAL,height=.48)
        bars.set(ylim=(len(rows)-.5,-.5),xlim=(0,cap),xticks=range(cap+1),yticks=[],title=f"Score   /   0-{cap}")
        bars.grid(axis="x",color=LIGHT)
        save(d,plots,fig,4,f"evidence_{page:03}","候选基因证据与评分 · "+d.info["Mode"],dict.fromkeys(r["Trait_ID"] for r in rows))
    included=defaultdict(list)
    for r in d.strata:
        if r["Scope"]=="Overall" and r["Common"]=="1" and r["Mean"]!="NA":
            included[key(r)].append(r)
    for page,rows in pages(d.candidates,6):
        fig=canvas(d,"Haplotype means","Observed means and standard errors    /    Common haplotypes    /    q refers to the planned family",7.6)
        for i,r in enumerate(rows):
            ax=fig.add_axes([.09+.47*(i%2),.69-.29*(i//2),.37,.14])
            items=included[key(r)]
            if items:
                for j,v in enumerate(items):
                    se=float(v["SD"])/int(v["N_Pheno"])**.5 if v["SD"]!="NA" else None
                    ax.errorbar(j,float(v["Mean"]),yerr=se,fmt="o",capsize=3,color=TEAL)
                ticks=range(0,len(items),max(1,(len(items)+4)//5))
                ax.set_xticks(list(ticks),[short(items[j]["Group"],10) for j in ticks],fontsize=7)
                ax.yaxis.set_major_locator(MaxNLocator(3))
            else:
                empty(ax,"No common haplotype")
            q=r["BH_Planned"]
            ax.set_title(short(r["Trait_ID"],13)+" / "+short(r["Gene_ID"],20)+"     q "+(f"{float(q):.2g}" if q!="NA" else "NA"),fontsize=8)
        save(d,plots,fig,4,f"haplotypes_{page:03}","常见单倍型的表型均值与标准误",dict.fromkeys(r["Trait_ID"] for r in rows))


def robustness(d,plots):
    steps=d.settings["07H"]["models"]
    detail={(r["Trait_ID"],r["Region_ID"],r["Model"]):r for r in d.leave}
    for p,rows in pages(d.robust,18):
        fig=canvas(d,"Fixed-region sensitivity","Tier 1, 2 or 3    /    Dot = no regional hit    /    Dash = unavailable or ungraded    /    Formal settings only",7.0)
        ax=fig.add_axes([.24,.24,.70,.59])
        for i,r in enumerate(rows):
            vals=[r["Original_Tier"],r["Strict_Tier"],r["Observed_Tier"]]
            vals.extend(detail[(*key(r,REGION),s)]["Without_Tier"] for s in steps)
            for j,v in enumerate(vals):
                ax.add_patch(plt.Rectangle((j-.46,i-.43),.92,.86,color=TIERS.get(v,"#D7DDDF")))
                label=v[-1] if v in ("Tier 1","Tier 2","Tier 3") else "-"
                if j>=3 and detail[(*key(r,REGION),steps[j-3])]["Status"]=="NO_REGIONAL_HIT":
                    label+="•"
                ax.text(j,i,label,ha="center",va="center",color=INK if v not in ("Tier 1","Tier 2") else "white",weight="bold",fontsize=9)
        ax.set_xlim(-.5,len(steps)+2.5)
        ax.set_ylim(len(rows)-.5,-.5)
        ax.set_yticks(range(len(rows)),[short(r["Trait_ID"],15)+" / "+r["Region_ID"] for r in rows])
        ax.set_xticks(range(len(steps)+3),["Original",f"r² >= {rows[0]['Strict_r2']}","Observed"]+
                      ["- "+MODELS[s] for s in steps],rotation=38,ha="right",fontsize=8)
        save(d,plots,fig,5,f"robustness_{p:03}","固定区间稳健性与逐模型移除",dict.fromkeys(r["Trait_ID"] for r in rows))


def shared_directions(pairs):
    """只从 S4 的实际重叠组合取方向。其他性状即使在该位点有 P 值也不着色。"""
    direction={}
    for row in pairs:
        for side in ("A","B"):
            if row["Status_"+side]=="OK":
                k=row["Trait_"+side],row["Variant_ID"]
                sign=np.sign(float(row["Beta_"+side]))
                if direction.setdefault(k,sign)!=sign:
                    raise ValueError("同一性状同一位点的方向不符 "+str(k))
    return direction


def shared(d,effects,plots):
    """只认两区间实际相交。方向比较统一取相同 SNP 的 06B ALT 效应。"""
    d.shared=[]
    overlap=set()
    for a,b in combinations(d.kept,2):
        t,u=a["Trait_ID"],b["Trait_ID"]
        lo=max(int(a["Start"]),int(b["Start"]))
        hi=min(int(a["End"]),int(b["End"]))
        if t==u or a["CHR"]!=b["CHR"] or lo>hi:
            continue
        for marker in sorted({a["Rep_SNP"],b["Rep_SNP"]}):
            overlap.add(marker)
            sa,x,pa=effects[t].get(marker,("NOT_ESTIMABLE","NA","NA"))
            sb,y,pb=effects[u].get(marker,("NOT_ESTIMABLE","NA","NA"))
            direction="NA"
            if sa==sb=="OK":
                v=float(x)*float(y)
                direction="SAME" if v>0 else "OPPOSITE" if v<0 else "ZERO"
            d.shared.append(dict(Trait_A=t,Region_A=a["Region_ID"],Trait_B=u,Region_B=b["Region_ID"],
                CHR=a["CHR"],Overlap_Start=lo,Overlap_End=hi,Variant_ID=marker,ALT=marker.split(":")[3],
                In_Overlap=int(lo<=int(marker.split(":")[1])<=hi),Beta_A=x,Beta_B=y,
                P_A=pa,P_B=pb,Status_A=sa,Status_B=sb,Direction=direction))
    direction=shared_directions(d.shared)
    for p,traits in pages(d.traits,12):
        for j,markers in pages(sorted(overlap),14):
            data=np.full((len(markers),len(traits)),np.nan)
            for i,snp in enumerate(markers):
                for k,t in enumerate(traits):
                    data[i,k]=direction.get((t,snp),np.nan)
            if not any((t,snp) in direction for t in traits for snp in markers):
                continue
            fig=canvas(d,"Overlapping physical regions","GEMMA ALT effect sign    /    Grey indicates no overlapping interval or an unavailable effect",7.2)
            ax=fig.add_axes([.24,.21,.60,.63])
            im=heat(ax,data,traits,markers)
            fig.colorbar(im,cax=fig.add_axes([.88,.21,.015,.63]),ticks=[-1,0,1])
            active=[t for t in traits if any((t,snp) in direction for snp in markers)]
            save(d,plots,fig,5,f"shared_{p}_{j}","共享区间的 ALT 效应方向 · 灰色为未参与重叠或效应不可用",active)


def selection(d,plots):
    for p,rows in pages(d.frequency,15):
        fig=canvas(d,"Subgroup differentiation",f"{d.group_source}   /   ALT frequency by eligible pair    /    x  Group A     y  Group B")
        ax=fig.add_axes([.08,.18,.32,.60])
        ax.plot([0,1],[0,1],ls="--",color=MUTED,lw=1)
        ax.scatter([r["Freq_A"] for r in rows],[r["Freq_B"] for r in rows],s=24,color=BLUE)
        ax.set(xlim=(-.05,1.05),ylim=(-.05,1.05),xlabel="Frequency A",ylabel="Frequency B")
        ax=fig.add_axes([.68,.18,.27,.60])
        delta=[r["Delta_A_minus_B"] for r in rows]
        ax.barh(range(len(delta)),delta,color=[TEAL if v>=0 else ORANGE for v in delta],height=.55)
        labels=[short(r["Trait_ID"],9)+"/"+r["Region_ID"]+"  "+d.group_codes[r["Group_A"]]+"-"+d.group_codes[r["Group_B"]] for r in rows]
        ax.set_yticks(range(len(rows)),labels,fontsize=8)
        ax.axvline(0,lw=.8,c=INK)
        ax.set(xlim=(-1,1),xlabel="Frequency A minus B")
        save(d,plots,fig,6,f"frequency_{p}","亚群 ALT 频率及组间差异",dict.fromkeys(r["Trait_ID"] for r in rows))
    for i,row in enumerate(d.checks,1):
        t=row["Trait_ID"]
        if t not in d.scaled:
            continue
        x,y=d.scaled[t]
        label="Descriptive increase only" if row["Direction"]=="unknown" else "Target   "+row["Direction"]
        cv=row["CV5_Signed_R2"]
        fig=canvas(d,short(t)+"    /    Allele score",f"{label}     /     {row['Loci']} loci     /     Within-cohort five-fold R²    "+("NA" if cv=="NA" else f"{cv:.3f}"))
        ax=fig.add_axes([.105,.185,.83,.61])
        ax.scatter(x,y,alpha=.46,c=TEAL,s=16,lw=0)
        xp=np.array([min(x),max(x)])
        ax.plot(xp,np.mean(y)+row["Slope"]*(xp-np.mean(x)),color=ORANGE)
        ax.set(xlabel="Continuous score",ylabel="Observed phenotype")
        save(d,plots,fig,6,f"accumulation_{i:03}",t+" · 描述性等位基因累加",[t])


def render(d,idx):
    plt.rcParams.update({"font.family":"DejaVu Sans","text.parse_math":False,"pdf.fonttype":42,
        "font.size":9,"axes.spines.right":False,"axes.spines.top":False,"axes.titlecolor":INK,
        "axes.titlelocation":"left","axes.titlepad":9,"axes.titlesize":10,"axes.axisbelow":True,
        "axes.edgecolor":"#91A6AD","axes.labelcolor":MUTED,"xtick.color":MUTED,"ytick.color":MUTED})
    plots=[]
    for name in CATEGORIES:
        (d.out/"figures"/name).mkdir(parents=True)
    d.group_codes={g:f"G{i:02}" for i,g in enumerate(sorted(set(d.labels)-{None}),1)}
    if None in d.labels:
        d.group_codes[None]="Unassigned"
    d.by_region={key(r,REGION):r for r in d.kept}
    d.selected={key(r) for r in d.candidates}
    d.interval_genes=defaultdict(list)
    for r in read_gz(d.task.read("07E","all_genes")):
        d.interval_genes[key(r,REGION)].append((r["Gene_ID"],d.genes[r["Gene_ID"]]))
    variants=defaultdict(set)
    for r in read_gz(d.task.read("07D","functional")):
        if r["Impact"] in ("HIGH","MODERATE"):
            variants[r["CHR"]].add(int(r["POS"]))
    background(d,plots)
    anchors={r["Rep_SNP"] for r in d.kept}
    effects={}
    # 每个性状只在自己的进程保留全量 P 数组。主进程按原始顺序汇总图件和小型效应表。
    def trait_plots(item):
        i,t=item
        local=[]
        values,signs=scan(d,t,anchors)
        association(d,local,t,i,values,idx)
        for seq,w in enumerate(d.fine,1):
            if w["Trait_ID"]==t:
                locus(d,local,w,seq,values,idx,variants)
        return t,signs,local
    for t,signs,local in ordered(d.task,trait_plots,enumerate(d.traits,1)):
        effects[t]=signs
        plots.extend(local)
    model_grid(d,plots)
    candidates(d,plots)
    robustness(d,plots)
    shared(d,effects,plots)
    selection(d,plots)
    return plots
