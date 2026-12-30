"""在已分配节点用模拟输入预览。缺件、错配或重复输出时不创建任何分析批次。"""
from copy import deepcopy
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
import yaml
BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from native import launch
from common.settings import load_yaml


def run(root):
    def fixture(tag):
        c=load_yaml(root/("m5_"+tag+".yaml"))
        assert (root/"truth.npy").is_file() and root==Path(c["data_root"])
        return c
    base=fixture("main")
    folder=root/"studies"/base["study"]
    before=set(folder.iterdir())
    with TemporaryDirectory() as private:
        def case(name,target,expect,runs=None,config=base):
            cfg=deepcopy(config)
            cfg["runs"].update(runs or {})
            path=Path(private)/(name+".yaml")
            with path.open("x") as f:
                yaml.safe_dump(cfg,f,sort_keys=False)
            result=launch(path,target,"-n")
            msg=result.stdout+result.stderr
            jobs=re.findall(r"Job \d+:\s+(\d\d[A-Z]?)\s",msg)
            if isinstance(expect,str):
                assert result.returncode and expect in msg,(name,msg[-900:])
            else:
                assert not result.returncode and sorted(jobs)==sorted(expect),(name,jobs,msg[-900:])
            print("PASS",name,flush=True)
        h,i,module="post_robustness","post_delivery","post_gwas"
        new={"07H":"dryNew","07I":"dryNew"}
        just={"07I":"dryOnly"}
        case("onlyH",h,["07H"],new)
        case("onlyI",i,["07I"],just)
        case("moduleHI",module,["07","07H","07I"],new)
        case("reuseH",module,["07","07I"],just)
        case("existingH",h,"输出已经存在")
        case("singleNoH",i,"post_robustness",new)
        if (folder/("07I_"+base["runs"]["07I"])).exists():
            case("existingI",i,"输出已经存在")
            case("finished",module,[])
        for step in ("07A","07B","07C","07D","07E","07F","07G","07H","02E","04D","03E","05B","06A","06B"):
            case("missing"+step,i,step,{**just,step:"dryAbsent"})
        for step in ("07B","06A","06K","03E"):
            case("no"+step,h,step,{**new,step:"dryAbsent"})
        for tag in ("partA","partB","partial","reversed","zero","triple"):
            case("read_"+tag,i,["07I"],just,fixture(tag))
        part=fixture("partA")
        case("mismatchDesign",i,"06A",{**just,"07H":"main"},part)
        case("mismatchH",i,"07B",{**just,"07H":"tiles"})
        bad=deepcopy(base)
        bad["post_gwas"]["correction"]=part["post_gwas"]["correction"]
        case("wrongSource",i,"唯一匹配",{**just,"07G":"merged"},bad)
        case("wrongTable",i,"07G",{**just,"07G":"partial"},part)
        part["post_gwas"]["correction"]["enabled"]=True
        case("explicitHI",module,["07","07H","07I"],new,part)
        case("explicitGHI",module,["07","07G","07H","07I"],{**new,"07G":"dryNew"},part)
        case("explicitG", "post_correction",["07G"],{"07G":"dryNew"},part)
        part["post_gwas"]["robustness"]["enabled"]=False
        case("noHiddenH",module,"post_robustness",new,part)
        changed=deepcopy(base)
        changed["post_gwas"]["robustness"]["strict_r2"]=.9
        case("thresholdChanged",i,"07H 参数已变化",just,changed)
        changed["post_gwas"]["robustness"]["strict_r2"]=.3
        case("thresholdTooLow",h,"不能低于",new,changed)
        case("noHaplotypeForH",h,["07H"],{**new,"07F":"dryAbsent"})
        case("noGForH",h,["07H"],{**new,"07G":"dryAbsent"})
    assert set(folder.iterdir())==before


if __name__=="__main__":
    run(Path(sys.argv[1]).resolve())
