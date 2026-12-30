"""用 simulate_05 的纯模拟面板和原始分型真值，构造独立、乱序的表型，走完 02C/D 和 04。"""
from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import records,save,valid
from common.settings import load_yaml
from native import launch


def prepare(root,panel,study):
    folder = root/"panels"/panel
    ids = [line.split()[1] for line in (folder/"03E_r1/panel.fam").read_text().splitlines()]
    gt = np.load(root/"truth.npy")
    n = len(ids)
    if gt.shape[1]!=n or ids[:3]!=["001","1","NA"] or not (folder/"05C_r1/inputs.tsv").is_file():
        raise ValueError("只接收 tests/simulate_05.py 的模拟面板和已完成的 05 结果")
    rng = np.random.default_rng(2700+n)
    order = rng.permutation(n)
    # 同一条染色体两个独立模拟效应、一个负效应、一个零效应，另设敏感性和不可用列。
    def dose(i):
        x = gt[i].astype(float)
        x[x<0] = x[x>=0].mean()
        return x
    y = {
        "Dual": 20+2.3*dose(3)+1.2*dose(20)+rng.normal(size=n),
        "Reverse": 18-1.8*dose(-5)+rng.normal(size=n),
        "Noise": rng.normal(size=n),
        "Check": 6+1.3*dose(3)+rng.normal(size=n),
        "Fixed": np.full(n,4.)
    }
    y["Reverse"][6::13] = np.nan
    y["Noise"][0] = -9.  # 合法测量，不是 NA
    dest = root/"studies"/valid(study)
    dest.mkdir(parents=True)
    (dest/"study.yaml").write_text("phenotype: measurements.tsv\nid_column: Line\n")
    numeric = lambda z:format(z,".15g") if np.isfinite(z) else "NA"
    rows = [[ids[i],*(numeric(v[i]) for v in y.values())] for i in order]
    if panel=="Unlabelled":
        rows[-1][0] = "extra_only"
    save(dest/"measurements.tsv",["Line",*y],rows)
    save(dest/"trait_plan.tsv","Source_Column Trait_ID Method Planned_Role Zero_Policy Unit Missing_Codes",
         ([k,k,"raw","SENSITIVITY" if k=="Check" else "PRIMARY","keep","mm","NA"] for k in y))
    cfg = load_yaml(BASE/"tests/project.example")
    cfg.update(data_root=str(root),reference="Plant",panel=panel,study=study)
    cfg["genotype_qc"]["identity"]["min_shared_snps"] = 50
    cfg["phenotype_qc"]["columns"]["use_groups"] = panel!="Unlabelled"
    cfg["phenotype_qc"]["export"]["use_panel"] = panel!="Unlabelled"
    target = root/(study+".yaml")
    with target.open("x") as f:
        yaml.safe_dump(cfg,f,sort_keys=False)
    for rule in ("input_traits","input_match","phenotype_qc"):
        run = launch(target,rule,cores=2)
        if run.returncode:
            raise RuntimeError((run.stdout+run.stderr)[-5500:])
    status = list(records(dest/"04D_r1/trait_status.tsv"))
    print(panel,study,[(r["Trait_ID"],r["Role"],r["Paired_N"]) for r in status],flush=True)
    assert [r["Trait_ID"] for r in status if r["Role"]=="PRIMARY"]==["Dual","Reverse","Noise"]
    assert [r["Trait_ID"] for r in status if r["Role"]=="SENSITIVITY"]==["Check"]


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    from simulate_05 import CASES
    p.add_argument("panel",choices=CASES)
    p.add_argument("study",type=valid)
    args = p.parse_args()
    prepare(args.root.resolve(strict=True),args.panel,args.study)
