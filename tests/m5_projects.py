"""仅生成 M5 隔离模拟项目的参数文件。不会调用 Snakemake。"""
from pathlib import Path
from copy import deepcopy
import sys
import csv
import yaml
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.settings import load_yaml
from common.post import POST
from common.association import STEPS


def read(root,name):
    cfg=load_yaml(root/(name+".yaml"))
    if Path(cfg["data_root"])!=root or not (root/"truth.npy").is_file():
        raise ValueError("模拟目录或配置不符")
    return cfg


def project(root,name,h,i,*,correction="",tag="",options=None):
    cfg=read(root,name) if options is None else deepcopy(options)
    runs=cfg.setdefault("runs",{})
    post=cfg["post_gwas"]
    if correction:
        other=read(root,correction)
        post["correction"]=other["post_gwas"]["correction"]
        runs["07G"]=other["runs"]["07G"]
    for group in post.values():
        group["enabled"]=False
    post.update(robustness=dict(enabled=True),delivery=dict(enabled=True,simulation=True))
    runs.update({"07H":h,"07I":i})
    with (root/("m5_"+(tag or i)+".yaml")).open("x") as f:
        yaml.safe_dump(cfg,f,allow_unicode=True,sort_keys=False)


def directions(root):
    # 仅测试不同性状编号和已声明方向，复用同一份模拟 02C、03E 和 05。
    c=read(root,"full")
    folder=root/"studies"/c["study"]
    with (folder/"trait_plan.tsv").open() as f:
        old=list(csv.DictReader(f,delimiter="\t"))
    names={"Dual":("Length_A","high"),"Reverse":("Loss_B","low"),"Noise":("Null_C","unknown")}
    with (folder/"sim_directions.tsv").open("x") as f:
        fields=[*old[0],"Direction"]
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        w.writeheader()
        for row in old:
            row["Trait_ID"],row["Direction"]=names.get(row["Trait_ID"],(row["Trait_ID"],"unknown"))
            w.writerow(row)
    c["phenotype_qc"]["values"]["plan"]="sim_directions.tsv"
    c.setdefault("runs",{}).update({s:"dir" for s in ("04A","04B","04C","04D",*STEPS,*POST)})
    with (root/"sim_directions.yaml").open("x") as f:
        yaml.safe_dump(c,f,sort_keys=False)
    project(root,"full","dir","dir",options=c)


def generate(base):
    if base.name!="Final" or base.parent.name!="v5.0.0-m5":
        raise ValueError("仅可对独立的 M5 模拟副本使用")
    b,t=base/"Bench",base/"Trio"
    for name,h,i in [("main","main","main"),("repeat","main","repeat"),("triple","main","triple"),
                     ("checkLimit","main","limit"),("checkZero","zero","zero"),("checkTiles","tiles","tiles"),
                     ("checkGeneFree","main","geneFree")]:
        project(b,name,h,i)
    for source,label,out in [("partA_post","merged","partA"),("partB_post","merged","partB"),
                             ("partA_post","partial","partial"),("partA_post","reversed","reversed")]:
        project(b,source,source.split("_")[0],out,correction=label)
    project(t,"full","main","main")
    directions(t)


def delivery_runs(base,version,previous=None):
    """为下一个独立验收批次另写配置，不改前次的目录和配置。"""
    if base.name!="Final" or base.parent.name!="v5.0.0-m5" or not version.isalnum():
        raise ValueError("请指定 M5 模拟目录及新的验收批号")
    for root in (base/"Bench",base/"Trio"):
        for path in sorted(root.glob("m5_*.yaml")):
            cfg=read(root,path.stem)
            if not cfg["post_gwas"]["delivery"].get("simulation"):
                raise ValueError("仅支持模拟项目")
            if previous:
                cfg["runs"]["07H"]=read(root,previous+"_"+path.stem[3:])["runs"]["07H"]
            else:
                cfg["runs"]["07H"]=version+cfg["runs"]["07H"].capitalize()
            cfg["runs"]["07I"]=version+cfg["runs"]["07I"].capitalize()
            dest=root/(version+"_"+path.name[3:])
            with dest.open("x") as f:
                yaml.safe_dump(cfg,f,sort_keys=False,allow_unicode=True)


if __name__=="__main__":
    base=Path(sys.argv[1]).resolve()
    if len(sys.argv)==2:
        generate(base)
    else:
        delivery_runs(base,sys.argv[2],sys.argv[3] if len(sys.argv)==4 else None)
