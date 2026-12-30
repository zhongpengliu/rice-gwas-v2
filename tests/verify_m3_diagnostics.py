"""只读接收已验收模拟文件。复核完整病例、未收敛隔离、05H 与 REMMAX 状态。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import MethodType,SimpleNamespace
from unittest.mock import patch
from importlib import import_module
import sys
import numpy as np
import pysam

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from common.association import Study
from common.files import receive,records,unique
from common.population import run_tool
from common.post import post_parents,DEFAULTS
from common.settings import embedded
from post_data import Panel
from model_evidence import interaction
from region_logic import Positions
from regional_checks import diagnostics,raw_input
import fine_model as fine
finemap = import_module("07C_finemap")


def meff(root):
    panel = root/"panels/Bench"
    source = receive(root,panel/"05H_r1","Bench")
    inputs = receive(root,source["export_table"].parent,"Bench")
    row, = records(source["meff"])
    keys = {r.split()[1] for r in inputs["bim"].read_text().splitlines()}
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        run_tool("genotype",["plink","--bfile",inputs["bed"].with_suffix(""),"--indep-pairwise",
                 row["Window_SNPs"],row["Step_SNPs"],row["R2"],"--threads","1","--out","check"],
                 work,work/"run.log")
        keep,drop = [(work/("check.prune."+suffix)).read_text().split() for suffix in ("in","out")]
        assert len(keep)==int(row["M_eff"]) and len(keep)+len(drop)==len(keys)==int(row["M_full"])
        assert set(keep).isdisjoint(drop) and set(keep+drop)==keys
        print("PASS PLINK partition",len(keep),len(drop),len(keys),flush=True)


def complete(root,run):
    owner="Study"
    study=root/"studies"/owner
    files=receive(root,study/("07C_"+run),owner)
    cfg=embedded(files["report"])
    # 在新临时目录里调用生产读取器和 GEMMA。不写已验收文件。
    with TemporaryDirectory(prefix="07C_test",dir=study) as tmp:
        out = Path(tmp)
        sources={alias:files[alias] for alias in post_parents("07C",cfg).values()}
        args=SimpleNamespace(root=root,study=owner,run=out.name[4:],jobs=1,settings=cfg,
                             reserved=out,sources=sources)
        task=Study("07C",args)
        d=Panel(task)
        idx=Positions(d)
        regions,windows=fine.load_windows(d,idx)
        k=fine.kinship(d)
        truth=np.load(root/"truth.npy")
        for t in windows:
            obs,model=fine.null_model(d,t,k)
            row=windows[t][0]
            meta=finemap.region_markers(d,t,idx,regions[t],windows[t])
            # 只在测试中缩小迭代上限。用真实求解器核验未收敛窗口明细为空。
            original=fine.fit_profile
            with patch.object(fine,"fit_profile",side_effect=lambda *args:original(*args,limit=1)):
                summary,pip,cs=fine.window(d,t,row,idx,meta,obs,model,cfg)
                assert summary[-2:]==["NOT_CONVERGED",0] and pip==cs==[]
            # 选取真实含缺失的模拟位点，用比正式设置低的复核线触发完整病例分支。
            candidates=[i for i in sorted(meta) if meta[i][1]=="OK" and
                        (truth[i,obs]<0).any() and (truth[i,obs]>=0).sum()>=d.rules["min_observed"]]
            assert candidates
            i=candidates[0]
            c,key,pos,ref,alt=meta[i][0]
            expected=int(np.sum((truth[i]>=0)&obs))
            q=dict(CHR=c,Rep_BP=pos,Rep_SNP=key,Region_ID="Q",Evidence_Tier="Tier 1",
                   Missing=float((truth[i]<0).mean()),Missing_Pheno=float((truth[i,obs]<0).mean()),Signal_Count=1)
            path,index=raw_input(d)
            with pysam.VariantFile(str(path),index_filename=str(index)) as raw:
                dp,table,_=diagnostics(d,t,{"Q":q},idx,meta,obs,raw,{**cfg,"review_missing":0})
            assert table[0][4]==expected and table[0][-1]=="OK" and 0<float(table[0][-2])<=1
            assert dp[0][8]==int(obs.sum()) and dp[0][9]==expected and dp[0][-1]=="PARTIAL_DP"
            print("PASS real solver forced one sweep, no PIP or CS, complete GEMMA",t,key,int(obs.sum()),
                  expected,table[0][-2],flush=True)


def two_statuses(root):
    """ThreeGroups 是 simulate_05.py 产生的另一套小型面板。只读 06O 已有交付。"""
    src=receive(root,root/"studies/Study/06O_r1","Study")
    plan=receive(root,src["design_table"].parent,"Study")
    truth=np.load(root/"truth.npy",mmap_mode="r")
    assert truth.shape==(720,946) and (root/"references/Plant/map.tsv").read_text().startswith("LG_01")
    def read(code,key,name=None):
        assert code=="06O"
        return src[key]
    task=SimpleNamespace(root=root,tables={"06O":src},read=read,track=lambda f:None,
                         sources={"export_table":plan["export_table"]})
    d=SimpleNamespace(task=task,bim=plan["bim"],m=len(plan["bim"].read_text().splitlines()),
        rules=embedded(plan["report"]),limits={r["Chrom_ID"]:int(r["Length"]) for r in records(plan["chromosomes"])},
        summary=lambda code:unique(records(src["summary"]),"Trait_ID"))
    d.sparse_keys=MethodType(Panel.sparse_keys,d)
    audit=[]
    result=interaction(d,audit)
    assert any(row["status"]=="OK" and row["pairs"]==[] and row["n"]>0 for row in result.values())
    assert any(row["status"]=="NOT_CONVERGED" and row["warning"]=="NA" for row in result.values())
    print("PASS independent REMMAX",[(r[0],r[5],r[-3],r[-2]) for r in audit],flush=True)


if __name__=="__main__":
    b,second=[Path(s).resolve(strict=True) for s in sys.argv[1:3]]
    if not all((r/"truth.npy").is_file() for r in (b,second)):
        raise ValueError("只使用现有模拟交付")
    meff(b)
    complete(b,sys.argv[3])
    two_statuses(second)
