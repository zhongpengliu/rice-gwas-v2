"""06F 用同一零模型变换表型和剂量。窗口未收敛时不交付对应的正式 PIP 或可信集。"""
import gzip
from xml.etree import ElementTree
import numpy as np
import pysam
import susieinf
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,finish,save
from common.regions import local
from common.genotype import variant_header
from common.matched_ld import build_model
from common.variance_profile import fit_profile,stable_sets,boundary_ties
from common.windows import selected,clearance
from common.tools import tool


def ld_plot(folder,d,c,left,right,chunk,raw):
    folder.mkdir()
    samples=[s for s,ok in zip(d.ids,d.use,strict=True) if ok]
    header=variant_header([dict(Chrom_ID=c,Length=d.lengths[c])],samples,False)
    with pysam.VariantFile(str(folder/"local.vcf.gz"),"wz",header=header) as vcf:
        for (_,key,pos,ref,alt),x in zip(chunk,raw.T,strict=True):
            rec=vcf.new_record(contig=c,start=pos-1,id=key,alleles=(ref,alt))
            for call,g in zip(rec.samples.values(),x,strict=True):
                call["GT"]=((0,0),(0,1),(1,1),(None,None))[g]
            vcf.write(rec)
    tool("genotype",["LDBlockShow","-InVCF","local.vcf.gz","-Region",f"{c}:{left}-{right}",
                     "-BlockType",2,"-OutPut","local"],folder,"plot.log")
    if not ElementTree.parse(folder/"local.svg").getroot().tag.endswith("svg"):
        raise ValueError("LD 图不完整")
    for name in ("local.site.gz","local.TriangleV.gz"):
        with gzip.open(folder/name,"rt") as f:
            if not any(line.strip() for line in f):
                raise ValueError("LD 原始数据为空 "+name)


def estimate(model,x,cfg):
    g,z,keep=model.scores(x)
    if g.shape[1]<2:
        return keep,"TOO_FEW_MARKERS",None,{},[],[]
    ld=g.T@g/len(g)
    np.fill_diagonal(ld,1.)
    result=fit_profile(susieinf.susie,z,ld,len(g),cfg["effects"],cfg["meansq"])
    p=result["PIP"]
    if (p.shape!=(g.shape[1],cfg["effects"]) or not np.isfinite(p).all()
            or np.any((p<0)|(p>1)) or not np.allclose(p.sum(axis=0),1,atol=1e-9,rtol=0)):
        raise ValueError("PIP 维度或归一性错误")
    sets=susieinf.cred(p,coverage=cfg["coverage"],purity=cfg["purity"],LD=ld,dedup=True)
    for group in sets:
        if not len(group) or min(group)<0 or max(group)>=p.shape[0]:
            raise ValueError("可信集序号越界")
    ties=boundary_ties(p,sets,list(range(len(p))),cfg["coverage"])
    sets=stable_sets(p,sets,g,list(range(len(p))),cfg["coverage"])
    return keep,"OK" if result["converged"] else "NONCONVERGED",1-np.prod(1-p,axis=1),result["diagnostics"],sets,ties


def run(root,study_id,run,region_run,ld_plots):
    if ld_plots<0:
        raise ValueError("绘图上限不能小于零")
    out=fresh(location(root,"studies",study_id,"06F",run))
    r=location(root,"studies",study_id,"06D",region_run)
    d,_,summary,loci=local(root,study_id,r)
    cfg=d.cfg["finemapping"]
    ratio=float(summary["VG"])/float(summary["VE"])
    model=build_model(d.kin[np.ix_(d.use,d.use)],d.cov[d.use],d.y[d.use],ratio,cfg["meansq"])
    reports,estimates,credible,ties=[],[],[],[]
    priority={}
    plots={}
    for region in loci:
        c,label=region["Chrom_ID"],region["Region"]
        start,end=int(region["Start"]),int(region["End"])
        count=0
        for left,right,chunk,raw,x in selected(d,region):
            count+=1
            window=f"{label}_W{count}"
            keep,state,pip,diag,sets,boundary=estimate(model,x,cfg)
            rows=[item for item,ok in zip(chunk,keep,strict=True) if ok]
            reports.append([label,window,c,left,right,len(chunk),len(rows),state,
                            *[diag.get(k,"NA") for k in ("iterations","stable_sweeps","pip_delta",
                              "scaled_variance_delta","max_projected_score")],len(sets) if state=="OK" else 0])
            # 在看 PIP 前按切口净距选窗。主窗失败也不能事后挑替代窗口。
            for _,key,pos,_,_ in chunk:
                dist=clearance(left,right,pos,start,end)
                if key not in priority or dist>priority[key][0]:
                    priority[key]=(dist,window)
            if pip is not None:
                for row,prob in zip(rows,pip,strict=True):
                    _,key,pos,ref,alt=row
                    estimates.append([label,window,c,pos,key,ref,alt,float(prob),state])
            if state=="OK":
                for j,members in enumerate(sets,1):
                    for i in members:
                        credible.append([label,window,"CS"+str(j),rows[i][1],float(pip[i])])
                for entry in boundary:
                    for side in ("inside","outside"):
                        for i in entry[side]:
                            ties.append([window,entry["cs"],entry["effect"],side,rows[i][1],entry["probability"]])
            if len(plots)<ld_plots and len(chunk)>=3:
                ld_plot(out/window,d,c,left,right,chunk,raw)
                plots["plot_"+window]=out/window/"local.svg"
        if not count:
            reports.append([label,label+"_W0",c,start,end,0,0,"TOO_FEW_MARKERS",*(["NA"]*5),0])
    save(out/"windows.tsv","Region Window Chrom_ID Start End Input Used Status Iterations Stable PIP_Delta "
         "Variance_Delta Score CS",reports)
    columns="Region Window Chrom_ID Position Marker REF ALT PIP Status"
    save(out/"window_pip.tsv",columns,estimates)
    primary=[r for r in estimates if r[8]=="OK" and priority[r[4]][1]==r[1]]
    save(out/"pip.tsv",columns,primary)
    save(out/"credible.tsv","Region Window Set Marker Marginal_PIP",credible)
    save(out/"ties.tsv","Window Set Effect Side Marker Probability",ties)
    n=sum(r[7]=="OK" for r in reports)
    note=(f"{d.trait}，{n}/{len(reports)} 个窗口可用。主窗口 PIP 共 {len(primary)} 个。"
          "window_pip.tsv 包含诊断数据。pip.tsv 只选距人为切口最远的主窗口，净距相同取较早窗口。"
          "不按最大 PIP 选窗，未收敛窗口不交付正式结果。可信集按窗口解释。局部 LD 图为原分型描述。")
    paths={k:out/(k+".tsv") for k in ("windows","window_pip","pip","credible","ties")}
    finish(root,out,study_id,note,dict(paths,**plots,region_table=r/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--region-run",required=True)
    p.add_argument("--ld-plots",type=int,default=0,help="仅在明确指定时绘制前若干个局部原始 LD 图")
    run(**vars(p.parse_args()))
