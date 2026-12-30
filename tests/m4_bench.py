"""只用于 M3 的模拟 Bench。复制其小型交接资料到新目录，额外准备带转录本的测试库。"""
from pathlib import Path
from copy import deepcopy
import shutil
import sys
import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common.files import receive,content
from common.settings import load_yaml
from m4_assets import coding


def selected(old):
    # 先按已验收的两条分支和固定测试夹具选择目录，再由 inputs.tsv 确定实际文件。
    accepted={"07A_verify","07B_verify","07C_verify","07B_checkWithout","07C_checkWithout"}
    for owner in ("references/Plant","panels/Bench","studies/Study"):
        for table in sorted((old/owner).glob("*/inputs.tsv")):
            label=table.parent.name
            if label in accepted or label.endswith("_r1") and label[:2] in ("02","03","04","05","06") or (
                    label.startswith("06") and label.endswith("_validated")):
                yield table.parent


def reuse(old,new,create):
    cfg=load_yaml(old/"checkWithout.yaml")
    assert (old/"truth.npy").is_file() and old.name=="Bench" and cfg["panel"]=="Bench"
    assert cfg["data_root"]==str(old) and not cfg["gwas"]["bpea"]["enabled"]
    files={old/"truth.npy"}
    folders=list(selected(old))
    for folder in folders:
        files.add(folder/"inputs.tsv")
        # 早期 02 的 inputs.tsv 不含 report.md，报告仍是复用时的必需文件。
        files.add(folder/"report.md")
        files.update(receive(old,folder,folder.parent.name).values())
    if create:
        if new==old or new.is_relative_to(old) or new.name!="Bench":
            raise ValueError("请为模拟数据指定独立的新 Bench 目录")
        new.mkdir(parents=True)
        for path in sorted(files):
            destination=new/path.relative_to(old)
            destination.parent.mkdir(parents=True,exist_ok=True)
            with path.open("rb") as src,destination.open("xb") as dest:
                shutil.copyfileobj(src,dest)
    count=0
    for folder in folders:
        mirror=new/folder.relative_to(old)
        for name in ("inputs.tsv","report.md"):
            assert content(mirror/name)==content(folder/name)
        count+=len(receive(new,mirror,mirror.parent.name))
    assert content(old/"truth.npy")==content(new/"truth.npy")
    print("PASS M3 origins",len(folders),"tables",count,"rows",len(files),"distinct files including truth",flush=True)
    return cfg


def prepare(old,new):
    seed=reuse(old,new,True)
    coding(new,"rich")
    c=deepcopy(seed)
    c["data_root"]=str(new)
    c["annotations"]=dict(enabled=True,manifest="annotations_rich.yaml")
    c["runs"].update({"02E":"rich","07A":"rich"})
    c["post_gwas"].update(haplotype=dict(enabled=True),prioritize=dict(enabled=True),
                          functional=dict(enabled=True,ricepilaf=True),correction=dict(enabled=True,source_runs=[]))
    def save(cfg,tag):
        with (new/(tag+".yaml")).open("x") as f:
            yaml.safe_dump(cfg,f,sort_keys=False,allow_unicode=True)
    c["runs"].update({s:"main" for s in ("07D","07E","07F","07G")})
    for tag in ("main","repeat","triple"):
        cfg=deepcopy(c)
        cfg["runs"].update({s:tag for s in ("07D","07E","07F","07G")})
        cfg["post_gwas"]["functional"]["ricepilaf"]=tag!="triple"
        save(cfg,tag)
    batches=[{"batch_id":k,"06A":k,"07E":k+"07E","07F":k+"07F"} for k in ("partA","partB")]
    for tag,spec in [("merged",batches),("reversed",batches[::-1]),("partial",batches[:1])]:
        cfg=deepcopy(c)
        cfg["runs"]["07G"]=tag
        cfg["post_gwas"]["correction"]["source_runs"]=spec
        save(cfg,tag)


if __name__=="__main__":
    old,new=[Path(p).resolve() for p in sys.argv[1:3]]
    if sys.argv[3:]==["--verify-only"]:
        reuse(old,new,False)
    elif len(sys.argv)==3:
        prepare(old,new)
    else:
        raise ValueError("需要 M3/Bench 和新的独立模拟目录 Bench")
