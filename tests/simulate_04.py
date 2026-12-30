"""只生成模拟研究和验收模拟结果。linked 配套 simulate_03 的面板，independent 无基因型。"""
from argparse import ArgumentParser
from pathlib import Path
import csv
import sys

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.files import save, records, unique, receive
from common.settings import load_yaml


def prepare(root, linked):
    if linked:
        # 仅接收本项目的模拟面板编号，防止指到正式研究。
        ids = [r["Sample_ID"] for r in records(root/"panels/Synthetic/02B_r1/samples.tsv") if r["VCF_Order"]]
        assert len(ids)==946 and ids[:3]==["001","ID_00_1","NA"]
        name,width = "Check",255
    else:
        root.mkdir()
        ids = ["001","1","NA","007","7","G_2",*(f"sim{i}" for i in range(494))]
        name,width = "Other",100
    folder = root/"studies"/name
    folder.mkdir(parents=True)
    cfg = load_yaml(BASE/"tests/project.example")
    cfg.update(data_root=str(root),study=name)
    if not linked:
        for k in ("panel","reference","genotype_qc"):
            cfg.pop(k)
    cfg["phenotype_qc"]["columns"]["use_groups"]=linked
    cfg["phenotype_qc"]["export"]["use_panel"]=linked
    with (root/(name+".yaml")).open("x") as file:
        yaml.safe_dump(cfg,file,sort_keys=False)
    (folder/"study.yaml").write_text("phenotype: input.tsv\nid_column: Material\nmetadata_columns: [Index]\n")
    rng = np.random.default_rng(2530)
    rng.shuffle(ids)
    n = len(ids)
    base = rng.normal(50,8,n)
    x = base[:,None]+np.array([-5,2,3])+rng.normal(0,1,(n,3))
    x[0,:] = np.nan
    x[1::8,1]=np.nan
    x[4::7,2]=np.nan
    values, plan = {}, []
    def trait(src,key,method="raw",role="PRIMARY",**extras):
        plan.append(dict(Source_Column=src,Trait_ID=key,Method=method,Planned_Role=role,
                         Zero_Policy="keep",Unit="mm",**extras))
    for j in range(3):
        field = ["测量甲","site B","trait.3"][j]
        values[field] = ["NA" if np.isnan(z) else format(z,".15g") for z in x[:,j]]
        for k,method,role in [("Height","BLUE","PRIMARY"),("Height_BLUP","BLUP","SENSITIVITY"),
                              ("Height_std","BLUE","SENSITIVITY")]:
            trait(field,k,method,role,Year=str(2019+j),Environment=f"site{j}",
                  Missing_Codes="NA",Scale="zscore" if k=="Height_std" else "raw")
    values["Original"] = [str(1+(i*73)%997) for i in range(n)]
    values["Original"][1:5] = ["#N/A","1NA8","3NA4",""]
    trait("Original","Raw",Missing_Codes="#N/A")
    values["Prepared"] = [str(i/13) for i in range(n)]
    trait("Prepared","Prepared","precomputed")
    values["Constant"] = [2]*n
    trait("Constant","Constant")
    for j in (0,1):
        s = f"dup{j}"
        values[s] = [i*3+30*j for i in range(n)]
        trait(s,"Offset","BLUE",Environment=s)
        s = f"unstable{j}"
        values[s] = [(1-2*j)*v for v in base]
        trait(s,"Singular","BLUP",Environment=s)
    values["ordinal"] = [i%4 for i in range(n)]
    trait("ordinal","Ordinal",Type="ordinal")
    values["empty"] = [""]*n
    trait("empty","Empty")
    values["serial"] = list(range(101,101+n))
    trait("serial","Serial",Serial_Column="Index")
    values["den"] = [2]*n
    values["num"] = list(range(2,n+2))
    values["ratio"] = [v/2 for v in values["num"]]
    values["ratio"][7]=9999
    trait("ratio","Ratio",Numerator="num",Denominator="den",Tolerance="0.001")
    values["other"] = [4]*n
    values["area"] = list(range(3,n+3))
    values["area"][1]=0.25
    trait("area","Area",Reciprocal_With="other")
    values["Odd"] = list(range(1,n+1))
    values["Odd"][5] = 1000000
    trait("Odd","Outlier")
    values["Sparse"] = ["NA" if i%2 else i for i in range(n)]
    trait("Sparse","Sparse",Missing_Codes="NA")
    values["limit"] = [0,1,2,3,4,-1]+[2]*(n-6)
    trait("limit","Range",Min="0",Max="3")
    for j in range(width-len(values)):
        values[f"opt_{j:03d}"] = rng.integers(1,800,size=n)
    plan_fields = list(dict.fromkeys(k for r in plan for k in r))
    save(folder/"trait_plan.tsv",plan_fields,([r.get(k,"") for k in plan_fields] for r in reversed(plan)))
    save(folder/"input.tsv",["Index","Material",*values],
         ([101+i,s,*(v[i] for v in values.values())] for i,s in enumerate(ids)))
    print("PREPARED",folder,len(ids),len(values))

if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["linked","independent"])
    parser.add_argument("root",type=Path)
    opt = parser.parse_args()
    prepare(opt.root.resolve(),opt.mode=="linked")
