"""仅预览。逐一检查单步、整模块、拆批与错配来源，所有项目均为模拟项目。"""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import sys
import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from native import launch
from common.settings import load_yaml
from common.plan import TARGETS
from common.post import POST, post_sections


def verify(root):
    base=load_yaml(root/"main.yaml")
    assert (root/"truth.npy").is_file() and root==Path(base["data_root"])
    study=root/"studies"/base["study"]
    before=set(study.iterdir())
    new={s:"unusedDry" for s in ["07D","07E","07F","07G"]}
    with TemporaryDirectory() as work:
        count=0
        def trial(label,target,expected,runs=None,settings=base):
            nonlocal count
            count+=1
            cfg=deepcopy(settings)
            cfg["runs"].update(runs or {})
            path=Path(work)/f"preview{count}.yaml"
            with path.open("x") as f:
                yaml.safe_dump(cfg,f,sort_keys=False)
            job=launch(path,target,"-n")
            log=job.stdout+job.stderr
            if isinstance(expected,str):
                assert job.returncode and expected in log,(label,log[-1100:])
            else:
                jobs=re.findall(r"Job \d+:\s+(\d\d[A-Z]?)\s",log)
                assert not job.returncode and sorted(jobs)==sorted(expected),(label,jobs,log[-1100:])
            print("PASS",count,label,flush=True)

        for step in new:
            trial("only "+step,TARGETS[step],[step],{step:"unusedDry"})
            trial("existing "+step,TARGETS[step],"输出已经存在")
        trial("module D-G","post_gwas",["07",*new],new)
        trial("no rerun of finished steps","post_gwas",[])
        for parent,step in [("02E","07D"),("07B","07D"),("07D","07E"),("07C","07E"),
                            ("07E","07F"),("03A","07F"),("07F","07G")]:
            trial(step+" needs "+parent,TARGETS[step],parent,{parent:"absent",step:"unusedDry"})
        c=deepcopy(base)
        c["post_gwas"]["functional"]["enabled"]=False
        trial("disabled 07D may not be built","post_gwas","post_functional",new,c)
        c=deepcopy(base)
        c["post_gwas"]["functional"]["ricepilaf"]=False
        trial("07D rules changed","post_prioritize","07D 参数已变化",{"07E":"unusedDry"},c)
        trial("wrong 02E declaration","post_functional","02E",{"07D":"unusedDry","02E":"empty"})
        c=deepcopy(base)
        c["annotations"]["manifest"]="annotations.yaml"
        trial("gene-only 02E lacks SnpEff","post_functional","SnpEff",{"07D":"unusedDry","02E":"r1"},c)
        trial("different 06A","post_haplotype","06A",{"07F":"unusedDry","06A":"partA"})
        c=deepcopy(base)
        c["post_gwas"]["haplotype"]["site_max_missing"]=.25
        trial("changed haplotype filter","post_correction","07F 参数已变化",{"07G":"unusedDry"},c)
        merged=load_yaml(root/"merged.yaml")
        def explicit(specs,label,expected,target="post_correction"):
            c=deepcopy(merged)
            c["post_gwas"]["correction"]["source_runs"]=specs
            c["runs"].update({s:"notSelected" for s in ("06A","07E","07F")})
            trial(label,target,expected,{"07G":"unusedDry"},c)
        a,b=merged["post_gwas"]["correction"]["source_runs"]
        explicit([a,b],"explicit only",["07G"])
        explicit([b,a],"explicit module does not rebuild",["07","07G"],"post_gwas")
        explicit([a],"partial coverage",["07G"])
        explicit([a,dict(b,batch_id=a["batch_id"])],"duplicate label","重复引用")
        explicit([dict(a,**{"07F":"absent"})],"missing 07F","未交付")
        explicit([dict(a,**{"07F":b["07F"]})],"wrong F source","不一致")
        explicit([dict(a,**{"07E":b["07E"]})],"wrong E source","不一致")
        explicit([a,{"batch_id":"whole","06A":"complete","07E":"complete07E","07F":"complete07F"}],
                 "overlap including trait with zero candidates","重复性状")
        other={"batch_id":"other","06A":"validated","07E":"triple","07F":"triple"}
        explicit([a,other],"different scoring or model definitions","规则不一致")
        explicit([{"batch_id":"x","06A":"validated","07E":"main","07F":"triple"}],
                 "same 06A but inconsistent E and F","不一致")
        # M4 配置不应因为新版本注册了交付步骤而多提交任务。
        enabled,_=post_sections(base["post_gwas"],base["gwas"],list(POST))
        assert not set(enabled)&{"07H","07I"}
    assert before==set(study.iterdir())
    print("PASS",count,"dry-run scenarios, no new step directory")


if __name__=="__main__":
    verify(Path(sys.argv[1]).resolve())
