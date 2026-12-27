"""06A 先固定样本、性状角色、校正分母与协变量。查看 plan.tsv 后再单独提交每个性状。"""
import shutil
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,unique,save
from common.settings import load_yaml
from common.bed import samples,markers,read
from common.population import kinship,covariates,lengths
from common.genotype import parameters as panel_parameters
from common.association import parameters,response


def run(root,study_id,run,trait_run,panel_run,role,trait,config):
    out=fresh(location(root,"studies",study_id,"06A",run))
    b=location(root,"studies",study_id,"04B",trait_run)
    checked={}
    obs=receive(root,b,study_id,verified=checked)
    project=load_yaml(obs["study"])
    pid=project["panel_id"]
    c=location(root,"panels",pid,"05C",panel_run)
    panel=receive(root,c,pid,verified=checked)
    for key in ("reference_table","panel_table"):
        if checked[obs[key]]!=checked[panel[key]]:
            raise ValueError("04 与 05 的面板或参考来源不一致 "+key)
    settings=out/"gwas.yaml"
    shutil.copyfile(config,settings)
    cfg=parameters(settings)["scan"]
    prefix=panel["bed"].with_suffix("")
    ids=samples(prefix)
    packed,n=read(prefix)
    m=len(packed)
    bounds=lengths(panel["chromosomes"])
    counts=dict.fromkeys(bounds,0)
    for chrom,key,pos,ref,alt in markers(prefix):
        if not 1<=pos<=bounds[chrom]:
            raise ValueError("位点在参考范围外 "+key)
        counts[chrom]+=1
    if sum(counts.values())!=m:
        raise ValueError("BED 与 BIM 行数不符")
    save(out/"sizes.tsv","Chrom_ID Length Markers",([k,bounds[k],counts[k]] for k in bounds))
    pc=panel_parameters(panel["config"])["population"]["pca_use"]
    cov=covariates(panel["covariates"],ids,pc)
    kinship(panel["kinship"],n)
    if any(list(unique(records(panel[k]),"Sample_ID"))!=ids for k in ("kinship_ids","panel","metrics")):
        raise ValueError("亲缘、面板或质量数据顺序不符")
    data=unique(records(obs["traits"]),"Sample_ID")
    if not set(ids)<=data.keys():
        raise ValueError("04 未覆盖 05 材料")
    status=unique(records(obs["status"]),"Trait_ID")
    eligible=[tid for tid,t in status.items() if t["Report_Role"]==role]
    if not eligible or (trait and (not set(trait)<=set(eligible) or len(set(trait))!=len(trait))):
        raise ValueError("无合格性状、角色不符或重复选择")
    if set(next(iter(data.values())))-{"Sample_ID"}!={k for k,v in status.items() if v["Report_Role"] in ("PRIMARY","SENSITIVITY")}:
        raise ValueError("性状矩阵和最终角色不符")
    plan=[]
    used=[]
    for tid in eligible:
        row=status[tid]
        y=np.array([float(data[s][tid]) if data[s][tid]!="NA" else np.nan for s in ids])
        reason=response(y,cov,cfg["min_observed"])
        mode="NOT_SELECTED" if trait and tid not in trait else "RUN" if reason=="OK" else "HOLD"
        if mode=="RUN":
            used.append(tid)
        plan.append([tid,role,row["Method"],row["Unit"],row["Direction"],row["Name_CN"],row["Name_EN"],
                     mode,reason,int(np.isfinite(y).sum()),n,m,len(eligible),cfg["alpha"]/m,cfg["alpha"]/m/len(eligible)])
    save(out/"plan.tsv","Trait_ID Report_Role Method Unit Direction Name_CN Name_EN Use Reason N N_Panel Markers "
         "Family_Size Trait_Threshold Study_Threshold",plan)
    if not used:
        raise ValueError("没有可运行性状，见 plan.tsv")
    save(out/"phenotypes.tsv",["Sample_ID",*used],([s,*[data[s][tid] for tid in used]] for s in ids))
    note=(f"{role}。本次可提交 {len(used)}/{len(eligible)} 项，{n} 份主面板材料，{m} 个 SNP，"
          f"{pc} 个 PC。按同角色全部合格性状和全部主标记确定研究内 Bonferroni 阈值。"
          "未选取或不足以拟合的性状仍留在校正分母中。")
    panel["panel_config"]=panel.pop("config")
    finish(root,out,study_id,note,dict(panel,config=settings,plan=out/"plan.tsv",phenotypes=out/"phenotypes.tsv",
           sizes=out/"sizes.tsv",status=obs["status"],dictionary=obs["dictionary"],study=obs["study"],
           trait_table=b/"inputs.tsv",population_table=c/"inputs.tsv"),verified=checked)


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--trait-run",required=True,help="04B 版本")
    p.add_argument("--panel-run",required=True,help="05C 版本")
    p.add_argument("--role",choices=("PRIMARY","SENSITIVITY"),default="PRIMARY")
    p.add_argument("--trait",action="append",help="可重复指定同角色子集，默认取全部")
    p.add_argument("--config",type=Path,default=Path(__file__).resolve().parents[2]/"config/gwas.yaml")
    run(**vars(p.parse_args()))
