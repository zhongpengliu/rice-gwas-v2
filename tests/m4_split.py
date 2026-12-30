"""在已分配的计算节点，给同一模拟计划生成独立 06A 和 07E/F 交付。测试专用，不会嵌套提交。"""
from pathlib import Path
import sys
import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from native import launch
from common.settings import load_yaml
from common.post import POST
from common.association import STEPS


def launch_sim(cfg,target,tag):
    root=Path(cfg["data_root"])
    if not (root/"truth.npy").is_file():
        raise ValueError("只允许使用模拟输入")
    project=root/(tag+".yaml")
    with project.open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    run=launch(project,target)
    print(tag,target,run.returncode,flush=True)
    if run.returncode:
        raise RuntimeError((run.stdout+run.stderr)[-3500:])


def batch(root,tag,traits):
    cfg=load_yaml(root/"main.yaml")
    if Path(cfg["data_root"])!=root or not (root/"truth.npy").is_file():
        raise ValueError("模拟目录不符")
    cfg["gwas"]["design"]["traits"]=traits
    for name in ("conditional","loco","groups","pcs","remmax","bpea"):
        cfg["gwas"][name]["enabled"]=False
    cfg["runs"].update({code:tag for code in STEPS})
    cfg["runs"].update({code:tag+code for code in POST})
    cfg["post_gwas"]["correction"]["enabled"]=False
    launch_sim(cfg,"gwas",tag+"_assoc")
    launch_sim(cfg,"post_gwas",tag+"_post")


if __name__=="__main__":
    root=Path(sys.argv[1]).resolve()
    batch(root,sys.argv[2],sys.argv[3:])
