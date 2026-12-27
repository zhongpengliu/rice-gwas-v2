"""06C 每次只运行一个补充模型。主检验的阈值、效应、性状和样本去留不随结果改变。"""
import csv
from itertools import zip_longest
import json
from tempfile import TemporaryDirectory
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save
from common.association import from_fit
from common.bed import markers,read,samples,decode
from common.gemma import audit_p
from common.tools import plink,tool

MODELS=Path(__file__).resolve().parent/"models"
PANELS={"emmax":"main","emmax_cov":"main","rmvp_mlm":"main","rmvp_farmcpu":"main",
        "blink":"dense","mlmm":"dense","blupmrllm":"sparse","remmax":"sparse"}


def inputs(folder,original,d):
    # 仅在临时输入中用不可误读为数值、NA 或列名的编号。映射逐行保留。
    ids=[f"g{i+1:08}" for i in range(len(d.ids))]
    if samples(original)!=d.ids:
        raise ValueError("补充面板材料顺序不符")
    save(folder/"sample_ids.tsv","Sample_ID Model_ID",zip(d.ids,ids,strict=True))
    save(folder/"pc.tsv",["Taxa",*[f"PC{i}" for i in range(1,d.cov.shape[1])]],
         ([s,*v[1:]] for s,v in zip(ids,d.cov,strict=True)))
    save(folder/"phenotype.tsv","Taxa Signal",([s,y if np.isfinite(y) else "NA"] for s,y in zip(ids,d.y,strict=True)))
    return ids


def alias(work,original,ids):
    for suffix in (".bed",".bim"):
        (work/("panel"+suffix)).symlink_to(original.with_suffix(suffix))
    with (work/"panel.fam").open("x") as f:
        for s in ids:
            print(s,s,0,0,0,-9,file=f)
    return work/"panel"


def emmax(out,d,prefix,ids,adjust):
    base=prefix.parent/"recode"
    plink(prefix,len(d.lengths),["--recode","12","transpose"],base,"gwas")
    if [r.split()[:2] for r in base.with_suffix(".tfam").read_text().splitlines()]!=[[s,s] for s in ids]:
        raise ValueError("EMMAX 重编码顺序变化")
    packed,n=read(prefix)
    with base.with_suffix(".tped").open() as f:
        for line,mark,b in zip_longest(f,markers(prefix),packed):
            if line is None or mark is None or b is None:
                raise ValueError("TPED 标记数不符")
            chrom,key,_,pos,rest=line.split(maxsplit=4)
            pairs=np.fromstring(rest,sep=" ",dtype=int).reshape(n,2)
            counts=np.count_nonzero(pairs==1,axis=1)
            counts[(pairs==0).any(axis=1)]=-1
            if ((chrom,key,int(pos))!=mark[:3] or np.any((pairs<0)|(pairs>2))
                    or not np.array_equal(counts,decode(b,n))):
                raise ValueError("TPED 编码或方向不符 "+key)
    with (out/"emmax.phe").open("x") as f,(out/"emmax.cov").open("x") as c:
        for i,s in enumerate(ids):
            print(s,s,d.y[i] if d.use[i] else "NA",file=f,sep="\t")
            print(s,s,*d.cov[i],file=c,sep="\t")
    tool("gwas",["emmax-kin-intel64","-v","-d",10,"-o","emmax.kin",base],out,"kin.log")
    k=np.loadtxt(out/"emmax.kin")
    if k.shape!=(n,n) or not np.isfinite(k).all() or not np.allclose(k,k.T):
        raise ValueError("EMMAX 亲缘矩阵不合格")
    command=["emmax-intel64","-v","-d",10,"-t",base,"-p","emmax.phe","-k","emmax.kin","-o","emmax_result"]
    if adjust:
        command.extend(["-c","emmax.cov"])
    tool("gwas",command,out,"model.log")
    pending=[]
    with (out/"emmax_result.ps").open() as f,(out/"secondary.tsv").open("x") as dest:
        print("Marker\tP\tBeta_ALT\tSE\tStatus",file=dest)
        valid=invalid=0
        for line,mark in zip_longest(f,markers(prefix)):
            if line is None or mark is None or line.split()[0]!=mark[1]:
                raise ValueError("EMMAX 位点列表不完整")
            key,effect,se,p=line.split()
            beta,se,p=-float(effect),float(se),float(p)
            ok=np.isfinite([beta,se,p]).all() and se>0 and 0<p<=1
            if ok:
                pending.append((beta,se,p))
                valid+=1
            else:
                invalid+=1
            if len(pending)==8192:
                audit_p(pending,d.n-1-(d.cov.shape[1] if adjust else 1))
                pending=[]
            print(key,p,beta,se,"OK" if ok else "INVALID_STAT",sep="\t",file=dest)
        audit_p(pending,d.n-1-(d.cov.shape[1] if adjust else 1))
    if not valid:
        raise ValueError("EMMAX 没有有效检验")
    return "OK",valid,invalid,{"secondary":out/"secondary.tsv"}


def r_model(out,d,prefix,ids,model):
    seed=d.cfg["scan"]["seed"]
    base=["Rscript","--vanilla"]
    phe,pc=out/"phenotype.tsv",out/"pc.tsv"
    if model.startswith("rmvp_"):
        name="MLM" if model=="rmvp_mlm" else "FarmCPU"
        tool("rmvp",base+[MODELS/"rmvp.R",prefix,name,seed],out,"model.log")
        path,key="rmvp.tsv","P"
    elif model in ("blink","mlmm"):
        reader=MODELS/"gapit_input.R"
        with (out/"chrom.tsv").open("x") as f:
            for c in d.lengths:
                print(c,c,file=f,sep="\t")
        with (out/"kin_ids.tsv").open("x") as f:
            for s in ids:
                print(s,s,file=f,sep="\t")
        if model=="blink":
            args=[prefix,phe,out/"chrom.tsv",pc,"Signal",out,seed,reader]
            path,key="BLINK.Kansas.Signal.csv","P.value"
        else:
            args=[prefix,phe,pc,d.files["kinship"],out/"kin_ids.tsv","Signal",out,seed,reader]
            path,key="mlmm.tsv","pval"
        tool("gapit",base+[MODELS/("run_"+model+".R"),*args],out,"model.log")
    else:
        cfg=d.cfg["secondary"]
        tool("mrmlm",base+[MODELS/"run_blupmrmlm.R",MODELS/"blup_model.R",prefix,phe,"Signal",out,
             len(read(prefix)[0]),cfg["blupmrllm_lod"],cfg["blupmrllm_radius_kb"],seed,1],out,"model.log")
        path,key="intermediate.csv","P"
    expected={r[1] for r in markers(prefix)}
    omitted=set()
    if model in ("blink","mlmm"):
        omitted={r["SNP"] for r in records(out/"invariant.tsv")}
        if not omitted<=expected:
            raise ValueError("未检验标记的编号不符")
    expected-=omitted
    valid=invalid=0
    states=set()
    with (out/path).open() as f,(out/"secondary.tsv").open("x") as dest:
        print("Marker\tP\tStatus",file=dest)
        for r in csv.DictReader(f,delimiter="," if path.endswith("csv") else "\t"):
            snp=r["SNP"]
            if snp not in expected:
                raise ValueError("补充结果出现重复或陌生标记 "+snp)
            expected.remove(snp)
            p=float(r[key]) if r[key] not in ("NA","","NaN") else np.nan
            state=r.get("Variance_Fit","OK")
            states.add(state)
            reason=r.get("Status","OK")
            if state not in ("CONVERGED","OK"):
                reason=state
            if reason=="OK" and not 0<p<=1:
                reason="INVALID_STAT"
            if reason=="OK":
                valid+=1
            else:
                invalid+=1
            print(snp,p,reason,file=dest,sep="\t")
    if expected or len(states)!=1:
        raise ValueError("补充模型缺行或诊断不一致")
    state=states.pop()
    if state in ("OK","CONVERGED") and not valid:
        raise ValueError("无有效统计量")
    extra=dict(secondary=out/"secondary.tsv")
    if model=="blupmrllm":
        extra["lod"]=out/"final_results.csv"
    if model=="mlmm":
        extra["selected"]=out/"selected.tsv"
    return state,valid,invalid,extra


def remmax(out,d,prefix,ids):
    cfg=d.cfg["secondary"]
    scan=d.cfg["scan"]
    count=len(read(prefix)[0])
    if count*(count-1)//2<100000:
        raise ValueError("REMMAX 固定近似抽样需要至少 100000 个不同位点对")
    with (out/"pheno").open("x") as ph,(out/"keep").open("x") as keep:
        for i,s in enumerate(ids):
            if d.use[i]:
                print(s,s,1,d.y[i],sep="\t",file=ph)
                print(s,s,sep="\t",file=keep)
    plink_path=Path(sys.prefix).parent/"gwas/bin/plink"
    tool("remmax",["python","-B","-E","-s",MODELS/"run_remmax_epiAA.py",prefix,"pheno","epiAA",
         cfg["interaction_screen_p"],scan["seed"],"--keep","keep","--plink",plink_path,"--threads",2,
         "--chromosomes",len(d.lengths)],out,"model.log")
    tool("analysis",[sys.executable,"-I","-B",MODELS/"standardize_remmax.py","--annotated","epiAA.anno",
         "--bim-30k",prefix.with_suffix(".bim"),"--pheno","pheno","--raw-approx","epiAA",
         "--fit-log","model.log","--fdr-alpha",cfg["interaction_fdr"],"--alpha",scan["alpha"],
         "--out-tsv","interaction.tsv","--out-audit","interaction.json"],out,"normalize.log")
    audit=json.loads((out/"interaction.json").read_text())
    if audit["n_observed"]!=d.n or audit["M_pairs"]!=count*(count-1)//2:
        raise ValueError("互作分母不一致")
    state=audit["variance_fit"]
    pairs=audit["n_exact_lt_pcut_pairs"]
    ok=state=="CONVERGED"
    return state,pairs if ok else 0,0 if ok else pairs,dict(interaction=out/"interaction.tsv",
                                                         diagnostics=out/"interaction.json")


def run(root,study_id,run,association_run,model):
    out=fresh(location(root,"studies",study_id,"06C",run))
    b=location(root,"studies",study_id,"06B",association_run)
    d,_,_=from_fit(root,b,study_id)
    kind=PANELS[model]
    if kind=="main":
        prefix=d.prefix
    else:
        paths=receive(root,d.folder,study_id,*[kind+"_"+s for s in ("bed","bim","fam")])
        prefix=paths[kind+"_bed"].with_suffix("")
    ids=inputs(out,prefix,d)
    with TemporaryDirectory(dir=out) as tmp:
        p=alias(Path(tmp),prefix,ids)
        if model in ("emmax","emmax_cov"):
            result=emmax(out,d,p,ids,model=="emmax_cov")
        elif model=="remmax":
            result=remmax(out,d,p,ids)
        else:
            result=r_model(out,d,p,ids,model)
    state,valid,invalid,extra=result
    m=len(read(prefix)[0])
    save(out/"summary.tsv","Trait_ID Model Panel N M Fit Valid Invalid",[[d.trait,model,kind,d.n,m,state,valid,invalid]])
    note=(f"{d.trait}，{model}，{kind} 集合 {m} 个标记。诊断 {state}，有效 {valid}，不可用 {invalid}。"
          "互作按报告的位点对数，其他按返回的标记数。只作补充，不改变主模型结论。")
    finish(root,out,study_id,note,dict(extra,summary=out/"summary.tsv",association_table=b/"inputs.tsv",
           sample_ids=out/"sample_ids.tsv",model_log=out/"model.log"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--association-run",required=True)
    p.add_argument("--model",required=True,choices=list(PANELS))
    run(**vars(p.parse_args()))
