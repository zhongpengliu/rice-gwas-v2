"""06D 从达到单性状阈值的位点形成闭区间，计算主位点 LD 和全部可用群体的等位频率对照。"""
from itertools import combinations
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,finish,records,save
from common.association import from_fit
from common.regions import merge,clusters,dosages


def frequency(values,mask):
    x=values[(values>=0)&mask]
    n=len(x)
    return n,int(x.sum()),float(x.sum()/(2*n)) if n else "NA"


def comparisons(d,leads,x):
    labels=np.asarray([r["Comparison_Group"] for r in d.labels.values()])
    groups=sorted(set(labels)-{""})
    frequencies=[]
    contrasts=[]
    for lead,v in zip(leads,x,strict=True):
        key=lead["Marker"]
        by={}
        for g in ["",*groups]:
            mask=(labels==g)&d.use if g else d.use
            n,alt,f=frequency(v,mask)
            frequencies.append([key,"GROUP" if g else "ALL",g,int(mask.sum()),n,alt,f])
            if g:
                by[g]=f
        for g,h in combinations(groups,2):
            a,b=by[g],by[h]
            contrasts.append([key,g,h,a,b,a-b if "NA" not in (a,b) else "NA"])
    return frequencies,contrasts,len(groups)


def run(root,study_id,run,association_run):
    out=fresh(location(root,"studies",study_id,"06D",run))
    b=location(root,"studies",study_id,"06B",association_run)
    d,files,summary=from_fit(root,b,study_id)
    rules=d.cfg["regions"]
    hits=[r for r in records(files["statistics"])
          if r["Status"]=="OK" and float(r["P"])<=d.individual]
    if len(hits)!=int(summary["Trait_Hits"]):
        raise ValueError("主模型位点计数不符")
    windows=merge(hits,d.lengths,rules)
    leads=[min(group,key=lambda r:(float(r["P"]),int(r["Position"]))) for _,_,_,group in windows]
    data=dosages(d,{r["Marker"] for r in leads}) if leads else {}
    x=[data[r["Marker"]] for r in leads]
    labels,edges=clusters(leads,[v[d.use] for v in x],rules["samechr_high_ld_r2"])
    regions=[]
    for i,((c,left,right,group),lead,cluster) in enumerate(zip(windows,leads,labels,strict=True),1):
        mis=int(lead["N_Missing"])/d.n
        regions.append([d.trait,"L"+str(i),c,left,right,lead["Marker"],lead["Position"],lead["P"],
                        lead["Beta"],lead["ALT"],lead["Scope"],len(group),cluster,mis,int(mis>rules["high_missing_note"])])
    save(out/"regions.tsv","Trait_ID Region Chrom_ID Start End Lead Position P Beta ALT Scope Hits LD_Cluster "
         "Missing High_Missing",regions)
    with (out/"regions.bed").open("x") as bed:
        for r in regions:
            print(r[2],r[3]-1,r[4],r[1],sep="\t",file=bed)
    frequencies,contrasts,groups=comparisons(d,leads,x)
    save(out/"lead_ld.tsv","Lead_1 Lead_2 Common R2 Linked",edges)
    save(out/"frequencies.tsv","Lead Population Group N_Observed N_Called ALT_Count ALT_Frequency",frequencies)
    save(out/"contrasts.tsv","Lead Group_A Group_B Freq_A Freq_B A_minus_B",contrasts)
    ng=len(set(labels))
    note=(f"{d.trait}，{len(hits)} 个单性状显著标记，合并为 {len(regions)} 个区间，"
          f"{ng} 个同染色体 LD 连通分量。{groups} 个可用群体，{len(contrasts)} 条频率对照。"
          "Scope=STUDY 同时通过研究内校正。区间与连通分量不能直接解释为独立因果信号。"
          "TSV 为 1 起始闭区间，BED 为 0 起始半开区间。")
    products={k:out/(k+".tsv") for k in ("regions","lead_ld","frequencies","contrasts")}
    # 无显著结果时 BED 合法为空，仍交付所有带表头的结果表。
    if regions:
        products["bed_intervals"]=out/"regions.bed"
    finish(root,out,study_id,note,dict(products,association_table=b/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--association-run",required=True)
    run(**vars(p.parse_args()))
