"""05B 只用核心标记估计祖源。亚种、推断分组和混合标签分列保存。"""
import re
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save
from common.bed import samples,read
from common.genotype import parameters
from common.tools import tool


def estimate(out,bed,k,n,m,seed):
    log=f"K{k}.log"
    tool("genotype",["admixture","--cv","-s",seed,"-j2",bed,k],out,log)
    text=(out/log).read_text()
    found=re.findall(r"CV error \(K="+str(k)+r"\):\s*(\S+)",text)
    if len(found)!=1 or not 0<=float(found[0])<float("inf"):
        raise ValueError("缺少有效交叉验证误差 "+log)
    if not re.search(r"^Converged in [0-9]+ iterations",text,re.M):
        raise ValueError("祖源估计未收敛 "+log)
    q=np.loadtxt(out/f"{bed.stem}.{k}.Q",ndmin=2)
    p=np.loadtxt(out/f"{bed.stem}.{k}.P",ndmin=2)
    if (q.shape!=(n,k) or p.shape!=(m,k) or any(not np.isfinite(a).all() or a.min()<0 or a.max()>1
            for a in (q,p)) or not np.allclose(q.sum(axis=1),1,atol=k*1e-6,rtol=0)):
        raise ValueError("祖源输出维度、比例或总和不符 "+log)
    return float(found[0]),q


def run(root,panel_id,run,structure_run,skip_ancestry):
    out=fresh(location(root,"panels",panel_id,"05B",run))
    a=location(root,"panels",panel_id,"05A",structure_run)
    files=receive(root,a,panel_id,"config","core_bed","core_bim","core_fam","metrics","covariates")
    bed=files["core_bed"]
    prefix=bed.with_suffix("")
    nmarkers=len(read(prefix)[0])
    ids=samples(prefix)
    info=list(records(files["metrics"]))
    pc=list(records(files["covariates"]))
    if any([r["Sample_ID"] for r in rows]!=ids for rows in (info,pc)):
        raise ValueError("群体信息与核心面板顺序不匹配")
    cfg=parameters(files["config"])["population"]
    scores={}
    selected=None
    if not skip_ancestry:
        for k in cfg["k_values"]:
            if k>=min(nmarkers,len(ids)):
                raise ValueError("K 超过可用标记或样本支持范围")
            cv,q=estimate(out,bed,k,len(ids),nmarkers,cfg["seed"])
            scores[k]=cv
            if selected is None or cv<scores[selected]:
                selected=k
                best=q
    save(out/"cv.tsv","K CV_Error Selected",([k,v,int(k==selected)] for k,v in scores.items()))
    groups=[row["Group"] for row in info]
    has_groups=len(set(groups)-{""})>=2
    rows=[]
    for i,s in enumerate(ids):
        if selected:
            coeff=best[i]
            top=float(coeff.max())
            group="Q"+str(int(coeff.argmax())+1) if top>=cfg["min_ancestry"] and sum(coeff==top)==1 else "MIXED"
        else:
            coeff=[]
            top=group=""
        source="Subspecies" if has_groups else ("Ancestry" if selected else "UNAVAILABLE")
        label=groups[i] if has_groups else (group if group!="MIXED" else "")
        rows.append([s,groups[i],group,top,label,source,info[i]["Main_Missing"],info[i]["Main_Het"],
                     *list(pc[i].values())[1:],*coeff])
    save(out/"panel.tsv",["Sample_ID","Subspecies","Ancestry","Max_Q","Comparison_Group","Group_Source",
         "Main_Missing","Main_Het",*list(pc[0])[1:],*[f"Q{j+1}" for j in range(selected or 0)]],rows)
    note=f"预设 K 中最低交叉验证误差的 K 为 {selected}。相同误差取较小 K。" if selected else "按命令明确跳过祖源估计。"
    if selected and selected in (min(scores),max(scores)):
        note+=" 最低值在测试边界，不能据此确定自然群体数。"
    note+=f" 分组来源 {source}，有 {sum(bool(r[4]) for r in rows)}/{len(ids)} 份可用于群体对照。"
    finish(root,out,panel_id,note,dict(cv=out/"cv.tsv",panel=out/"panel.tsv",structure_table=a/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--structure-run",required=True)
    p.add_argument("--skip-ancestry",action="store_true",help="显式跳过推断，仍交付已知分组")
    run(**vars(p.parse_args()))
