"""对隔离的 M3 模拟项目做调度反例。只运行 snakemake -n，任何案例都不提交计算。"""
from copy import deepcopy
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import sys

import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from native import launch


def verify(project):
    base = yaml.safe_load(project.read_text())
    root = Path(base["data_root"])
    assert (root/"truth.npy").is_file() and project.parent==root
    study = root/"studies"/base["study"]
    before = set(study.iterdir())
    seed = deepcopy(base)
    seed["runs"].update({"07A":"DryNew","07B":"DryNew","07C":"DryNew"})
    with TemporaryDirectory() as tmp:
        i=0
        def trial(title,rule,cfg,expect,override=None):
            nonlocal i
            i+=1
            cfg=deepcopy(cfg)
            cfg["runs"].update(override or {})
            project = Path(tmp)/f"t{i}.yaml"
            with project.open("x") as f:
                yaml.safe_dump(cfg,f,sort_keys=False)
            status = launch(project,rule,"-n")
            log = status.stdout+status.stderr
            if isinstance(expect,str):
                assert status.returncode and expect in log, (title,log[-1100:])
            else:
                assert status.returncode==0,(title,log[-1100:])
                jobs = re.findall(r"Job \d+:\s+(\d\d[A-Z]?)\s",log)
                assert sorted(jobs)==sorted(expect),(title,jobs,log[-1000:])
            print("PASS",i,title,flush=True)
        trial("single 07C requires 07B","post_finemap",seed,"post_consensus")
        trial("single 07A","post_magma",seed,["07A"])
        trial("07A doesn't require 05H","post_magma",seed,["07A"],{"05H":"Absent"})
        trial("single 07B doesn't need 07A","post_consensus",seed,["07B"])
        trial("missing 05H","post_gwas",seed,"pop_meff",{"05H":"Absent"})
        trial("missing model","post_consensus",seed,"gwas_blink",{"06H":"Absent"})
        trial("enabled BPEA missing","post_consensus",seed,"gwas_bpea",{"06P":"Absent"})
        cfg = deepcopy(seed)
        cfg["gwas"]["bpea"]["enabled"]=False
        trial("BPEA off","post_consensus",cfg,["07B"],{"06P":"Absent"})
        trial("no implicit step in 07","post_gwas",seed,["07","07A","07B","07C"])
        trial("single 07C with prior 07B","post_finemap",seed,["07C"],{"07B":base["runs"]["07B"]})
        trial("single duplicate rejected","post_magma",base,"输出已经存在")
        trial("explicit prior module can be reused","post_gwas",base,[])
        trial("mismatched 06A run","post_gwas",seed,"06A",{"06A":"r1"})
        cfg = deepcopy(seed)
        cfg["population_structure"]["meff"]["r2"]=.44
        trial("wrong 05H settings","post_consensus",cfg,"05H 参数已变化")
        cfg = deepcopy(seed)
        cfg["post_gwas"]["consensus"]["direct_r2"]=.72
        trial("wrong 07B settings","post_finemap",cfg,"07B 参数已变化",{"07B":base["runs"]["07B"]})
        cfg = deepcopy(seed)
        cfg["post_gwas"]["consensus"]["enabled"]=False
        trial("07C can't implicitly enable 07B","post_gwas",cfg,"post_consensus")
        cfg = deepcopy(seed)
        cfg["gwas"]["farmcpu"]["enabled"]=False
        trial("no automatic downgrade","post_gwas",cfg,"完整分级")
        cfg = deepcopy(seed)
        cfg["post_gwas"]["consensus"]["grading"]="summary"
        trial("no finemap without tiers","post_gwas",cfg,"需要完整分级")
        cfg = deepcopy(seed)
        cfg["post_gwas"]["consensus"]["max_snps"]=8001
        trial("reject wider than 8000","post_consensus",cfg,"max_snps")
        trial("wrong annotation batch","post_magma",seed,"input_annotations",{"02E":"Absent"})
    assert set(study.iterdir())==before
    print("PASS",i,"dry-run checks. No new output folder.")


if __name__=="__main__":
    verify(Path(sys.argv[1]).resolve())
