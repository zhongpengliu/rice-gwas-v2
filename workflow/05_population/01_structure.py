"""05A 用 03C 的同一个主面板建立 LD 子集、PC 与标准化亲缘。检查样本顺序和标记数。"""
import re
import shutil
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save
from common.bed import samples,markers,read,panel_files
from common.tools import plink,tool
from common.genotype import parameters
from common.population import kinship,covariates,lengths,check_subset


def subsets(out,prefix,ids,nchrom,cfg):
    m=len(read(prefix)[0])
    files={}
    counts=[]
    for mode,rules in cfg["pruning"].items():
        path=out/mode
        plink(prefix,nchrom,["--indep-pairwise",rules["window"],rules["step"],rules["r2"]],path)
        selected=(out/(mode+".prune.in")).read_text().split()
        rejected=(out/(mode+".prune.out")).read_text().split()
        keep=set(selected)
        if (not keep or len(keep)!=len(selected) or len(selected)+len(rejected)!=m
                or len(keep.union(rejected))!=m or sum(key in keep for _,key,*_ in markers(prefix))!=len(keep)):
            raise ValueError(mode+" 剪枝集合错误")
        if mode=="sparse" and len(keep)>cfg["population"]["sparse_max_snps"]:
            rng=np.random.default_rng(cfg["population"]["seed"])
            idx=rng.choice(len(selected),cfg["population"]["sparse_max_snps"],replace=False)
            keep={selected[i] for i in idx}
        keepfile=out/(mode+".ids")
        keepfile.write_text("".join(s+"\n" for s in selected if s in keep))
        files[mode+"_ids"]=keepfile
        counts.append([mode,m,len(selected),len(keep)])
        if mode!="meff":
            plink(prefix,nchrom,["--extract",keepfile,"--make-bed"],out/(mode+"_panel"))
            check_subset(prefix,out/(mode+"_panel"),ids,keep)
            files.update({mode+"_"+ext:p for ext,p in panel_files(out,mode+"_panel").items()})
    save(out/"pruning.tsv","Mode Main Pruned Selected",counts)
    return files


def pcs(out,nchrom,ids,pop):
    core=out/"core_panel"
    num=min(pop["pca_compute"],len(ids)-1,len(read(core)[0]))
    use=pop["pca_use"]
    if num<use or len(ids)<=use+2:
        raise ValueError("独立材料或核心标记不足以提供预设 PC")
    plink(core,nchrom,["--pca",num],out/"pca","gwas")
    lines=[line.split() for line in (out/"pca.eigenvec").read_text().splitlines()]
    eig=np.loadtxt(out/"pca.eigenval",ndmin=1)
    if ([r[:2] for r in lines]!=[[s,s] for s in ids] or any(len(r)!=num+2 for r in lines)
            or len(eig)!=num or not np.isfinite(eig).all() or eig[use-1]<=0 or np.any(np.diff(eig)>0)):
        raise ValueError("PCA 样本顺序或特征值错误")
    save(out/"covariates.tsv",["Sample_ID",*[f"PC{i+1}" for i in range(use)]],
         ([r[1],*r[2:use+2]] for r in lines))
    covariates(out/"covariates.tsv",ids,use)


def related(out,prefix,n,m):
    # 仅给 -gk 指示所有材料可用，绝不写回 FAM。主位点已经 03C 筛选，不再按性状改变。
    dummy=out/"include.txt"
    dummy.write_text("1\n"*n)
    tool("gwas",["gemma","-bfile",prefix,"-p",dummy,"-gk",2,"-miss",1,"-maf",0,"-hwe",0,
                 "-outdir",out,"-o","K"],out,"gemma.stdout")
    log=(out/"K.log.txt").read_text()
    for term,expected in [("individuals",n),("SNPs/var",m)]:
        found=re.findall(r"number of analyzed "+term+r"\s*=\s*(\d+)",log)
        if found!=[str(expected)]:
            raise ValueError("亲缘矩阵实际输入数不符 "+term)
    kinship(out/"K.sXX.txt",n)


def run(root,panel_id,run,panel_run,config):
    out=fresh(location(root,"panels",panel_id,"05A",run))
    folder=location(root,"panels",panel_id,"03C",panel_run)
    seen={}
    files=receive(root,folder,panel_id,"bed","bim","fam","config","metrics","chromosomes","panel_table",
                  "reference_table","decisions","site_counts",verified=seen)
    source=files.pop("config")
    original=parameters(source)
    settings=out/"genotype.yaml"
    shutil.copyfile(config or source,settings)
    cfg=parameters(settings)
    if any(original[k]!=cfg[k] for k in cfg if k not in ("pruning","population")):
        raise ValueError("不允许在 05 修改已执行的质控条件")
    prefix=files["bed"].with_suffix("")
    ids=samples(prefix)
    size=len(read(prefix)[0])
    if ids!=[r["Sample_ID"] for r in records(files["metrics"])]:
        raise ValueError("主面板顺序不符")
    chroms=lengths(files["chromosomes"])
    extra=subsets(out,prefix,ids,len(chroms),cfg)
    pcs(out,len(chroms),ids,cfg["population"])
    related(out,prefix,len(ids),size)
    save(out/"kinship_ids.tsv","Sample_ID",([s] for s in ids))
    note=(f"{len(ids)} 份材料，主面板 {size} 个 SNP。GEMMA -gk 2 使用全部主位点。"
          f"PLINK 主成分保留 {cfg['population']['pca_use']} 列。meff 为剪枝位点数近似。")
    finish(root,out,panel_id,note,dict(files,**extra,config=settings,pruning=out/"pruning.tsv",
           covariates=out/"covariates.tsv",eigenvalues=out/"pca.eigenval",kinship=out/"K.sXX.txt",
           kinship_ids=out/"kinship_ids.tsv",qc_table=folder/"inputs.tsv"),verified=seen)


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--panel-run",required=True,help="03C 版本")
    p.add_argument("--config",type=Path,help="仅可调整 population 和 pruning")
    run(**vars(p.parse_args()))
