"""06 的分析设计与样本顺序检查。始终保留带 ID 的原表供回查。"""
import numpy as np
from .settings import load_yaml,check_fields,integer,positive,number,maf,probability,fraction
from .files import records,unique,receive
from .population import covariates,kinship,lengths
from .genotype import parameters as panel_parameters
from .bed import samples,read


def parameters(path):
    cfg=load_yaml(path)
    check_fields(cfg,dict(
        scan=dict(primary_model=lambda v:v=="gemma_lmm",seed=positive,alpha=probability,
                  gemma_max_missing=fraction,gemma_min_maf=maf,min_observed=positive),
        regions=dict(seed_pad_bp=integer,merge_gap_bp=integer,max_window_bp=positive,max_snps=positive,
                     samechr_high_ld_r2=fraction,high_missing_note=fraction,conditional_pad_bp=positive),
        finemapping=dict(input_mode=lambda v:v=="matched",solver=lambda v:v=="profile",method=lambda v:v=="MLE",
                         effects=positive,coverage=probability,purity=fraction,
                         meansq=lambda v:number(v) and v>0,min_maf=maf),
        secondary=dict(blupmrllm_lod=lambda v:number(v) and v>0,blupmrllm_radius_kb=positive,
                       interaction_screen_p=probability,interaction_fdr=probability,interaction_pad_bp=integer)),
        "gwas")
    return cfg


def response(y,cov,minimum):
    observed=np.isfinite(y)
    u=cov[observed]
    v=y[observed]
    if len(v)<max(minimum,u.shape[1]+2):
        return "TOO_FEW_OBSERVATIONS"
    if np.linalg.matrix_rank(u)<u.shape[1]:
        return "DEPENDENT_COVARIATES"
    if np.linalg.matrix_rank(np.column_stack([u,v-v.mean()]))<=u.shape[1]:
        return "CONSTANT_OR_CONFOUNDED"
    return "OK"


class Design:
    def __init__(self,root,folder,owner,trait):
        self.folder=folder
        self.trait=trait
        self.files=f=receive(root,folder,owner,"config","panel_config","plan","phenotypes","bed","bim","fam",
                             "kinship","kinship_ids","covariates","chromosomes","panel","population_table")
        self.cfg=parameters(f["config"])
        self.prefix=f["bed"].with_suffix("")
        self.ids=samples(self.prefix)
        self.lengths=lengths(f["chromosomes"])
        self.plan=unique(records(f["plan"]),"Trait_ID")
        if trait not in self.plan or self.plan[trait]["Use"]!="RUN":
            raise ValueError("未预先列入本次运行的性状 "+trait)
        self.info=self.plan[trait]
        n_pc=panel_parameters(f["panel_config"])["population"]["pca_use"]
        self.cov=covariates(f["covariates"],self.ids,n_pc)
        self.kin=kinship(f["kinship"],len(self.ids))
        self.labels=unique(records(f["panel"]),"Sample_ID")
        values=unique(records(f["phenotypes"]),"Sample_ID")
        if any(list(v)!=self.ids for v in (self.labels,values,unique(records(f["kinship_ids"]),"Sample_ID"))):
            raise ValueError("表型、亲缘或群体标签的编号不符")
        self.y=np.array([float(r[trait]) if r[trait]!="NA" else np.nan for r in values.values()])
        self.use=np.isfinite(self.y)
        self.n=int(self.use.sum())
        self.m=len(read(self.prefix)[0])
        if (self.n!=int(self.info["N"]) or self.m!=int(self.info["Markers"]) or
                response(self.y,self.cov,self.cfg["scan"]["min_observed"])!="OK"):
            raise ValueError("性状有效样本或位点数变化")
        self.threshold=float(self.info["Study_Threshold"])
        self.individual=float(self.info["Trait_Threshold"])

    def vector(self,folder):
        with (folder/"y.txt").open("x") as f:
            for value in self.y:
                print(format(value,".17g") if np.isfinite(value) else "NA",file=f)


def from_fit(root,folder,study_id):
    files=receive(root,folder,study_id)
    row,=records(files["summary"])
    if row["Chrom_ID"]!="ALL":
        raise ValueError("需要完整的全基因组结果")
    batch=files["batch_table"].parent
    if batch.parent!=folder.parent or not batch.name.startswith("06A_"):
        raise ValueError("关联设计来源错误")
    return Design(root,batch,study_id,row["Trait_ID"]),files,row
