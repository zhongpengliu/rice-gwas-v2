"""验证各分支。只在隔离的 Bench 创建新 07B/C 批次，复用 07A，禁止触发 02–06。"""
from copy import deepcopy
from pathlib import Path
import math
import sys

import yaml

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from native import launch
from common.files import receive,records
from verify_m3_release import compressed


def verify(project,tag):
    root=project.parent
    original=yaml.safe_load(project.read_text())
    assert __debug__ and (root/"truth.npy").is_file() and str(root)==original["data_root"]
    study=root/"studies"/original["study"]
    def run(label,bpea=True,**options):
        cfg=deepcopy(original)
        name=tag+label
        cfg["runs"].update({"07B":name,"07C":name})
        cfg["gwas"]["bpea"]["enabled"]=bpea
        cfg["post_gwas"]["consensus"].update(options)
        path=root/(name+".yaml")
        with path.open("x") as f:
            yaml.safe_dump(cfg,f,sort_keys=False)
        job=launch(path,"post_gwas",cores=4)
        if job.returncode:
            raise RuntimeError((job.stdout+job.stderr)[-2700:])
        b,c=[receive(root,study/(s+"_"+name),study.name) for s in ("07B","07C")]
        assert any(p.parent.name.startswith("06P_") for p in b.values())==bpea
        return b,c

    b,c=run("Without",False)
    old=receive(root,study/("07B_"+original["runs"]["07B"]),study.name)
    assert old["windows"].read_bytes()==b["windows"].read_bytes()
    original_regions=list(records(old["regions"]))
    new_regions=list(records(b["regions"]))
    assert len(original_regions)>0
    for a,z in zip(original_regions,new_regions,strict=True):
        assert a.pop("BPEA")=="ENABLED" and z.pop("BPEA")=="DISABLED" and a==z
    print("PASS BPEA off has no 06P dependency, reused 07A, same short-block results",flush=True)

    b,c=run("Split",False,seed_bp=5000)
    pairs=list(records(c["split"]))
    assert len(pairs)==2
    assert all(r["Status"]=="OK" and 0<float(r["Conditional_P"])<1.e-6 for r in pairs)
    a,z=pairs
    assert a["Target"]==z["Condition"] and z["Target"]==a["Condition"]
    assert all(r["Complete_N"]==r["N"] for r in pairs)
    print("PASS both GEMMA conditioning directions",[(r["Target"],r["Conditional_P"]) for r in pairs],flush=True)

    b,c=run("Empty",min_hom=120)
    assert not list(records(b["windows"]))
    for name in ("summary","depth","complete","split","credible_sets"):
        assert not list(records(c[name]))
    assert not compressed(c["pips"]) and "NO_ELIGIBLE_WINDOW" in c["report"].read_text()
    assert not any(k.startswith("ld_") for k in c)
    print("PASS no eligible windows, all six outputs empty with headers",flush=True)

    b,c=run("Tiles",max_snps=60)
    windows=list(records(b["windows"]))
    summary=list(records(c["summary"]))
    assert len(windows)==len(summary)>2
    counts={}
    for q,r in zip(windows,summary,strict=True):
        assert q["SNPs"]==r["Input_SNPs"] and int(q["SNPs"])<=60 and q["Split_Reason"]=="SNP_LIMIT"
        counts[r["Trait_ID"],r["Window_ID"]]=r
    assert sum(int(r["SNPs"]) for r in windows)==sum(int(r["SNPs"]) for r in records(old["windows"]))
    assert any(r["Status"]=="TOO_FEW_SNPS" and r["Score_Eligible"]=="0" for r in summary)
    for r in compressed(c["pips"])+list(records(c["credible_sets"])):
        assert counts[r["Trait_ID"],r["Window_ID"]]["Status"]=="CONVERGED"
    print("PASS tiles",[(q["Input_SNPs"],q["Status"]) for q in summary],flush=True)


if __name__=="__main__":
    from common.files import valid
    verify(Path(sys.argv[1]).resolve(strict=True),valid(sys.argv[2]))
