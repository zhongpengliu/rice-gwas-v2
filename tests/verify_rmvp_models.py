"""只读核验 simulate_05/06 生成的模拟批次。依次传入 06A、06K、06M panel、06M rmvp_shared 目录。"""
import csv
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.special import stdtr


def rows(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def inputs(folder):
    return {r["Name"]:folder.parents[2]/r["Path"] for r in rows(folder/"inputs.tsv")}


def major(row):
    return np.bincount(row[row>=0], minlength=3).argmax()


def check_mlm(folder, stats, filled, k, x, y):
    """用原生 BRENT 日志中的方差分量，独立解最强标记的广义最小二乘。"""
    log = (folder/"rmvp.log").read_text()
    match = re.search(r"Estimated Vg and Ve:\s+([\d.eE+-]+)\s+([\d.eE+-]+)", log)
    if match is None:
        raise ValueError("缺少 BRENT 方差分量 "+str(folder))
    vg,ve = map(float,match.groups())
    i = min((j for j,r in enumerate(stats) if r["Status"]=="OK"), key=lambda j:float(stats[j]["P"]))
    design = np.column_stack([x,filled[i]])
    invx = np.linalg.solve(vg*k+ve*np.eye(len(y)),design)
    cov = np.linalg.inv(design.T @ invx)
    beta = (cov @ invx.T @ y)[-1]
    se = cov[-1,-1]**0.5
    # 原生方差日志保留六位小数，故 GLS 只比较至相应精度。
    np.testing.assert_allclose([beta,se], [float(stats[i][f]) for f in ("Beta","SE")], rtol=2e-4,atol=2e-4)
    valid = [r for r in stats if r["Status"]=="OK"]
    t = np.array([float(r["Beta"])/float(r["SE"]) for r in valid])
    p = np.array([float(r["P"]) for r in valid])
    np.testing.assert_allclose(np.log10(p),np.log10(2*stdtr(len(y)-design.shape[1],-abs(t))),
                               rtol=1e-8,atol=1e-8)
    return abs(float(stats[i]["Beta"])-beta)


def compare(a, b):
    """两条 FarmCPU 路径采用相同种子、同一剂量编码和同一实测筛选集合。"""
    for left,right in zip(a,b,strict=True):
        for key,value in left.items():
            if value!=right[key]:
                assert key in ("P","SE","Beta"), (key,value,right[key])
                np.testing.assert_allclose(float(value),float(right[key]),rtol=1e-8,atol=0)


def verify(design,mlm,panel,shared):
    root = design.parents[2]
    raw = np.load(root/"truth.npy")
    m,n = raw.shape
    tables = [inputs(folder) for folder in (mlm,panel,shared)]
    assert all(t["design_table"]==design/"inputs.tsv" for t in tables)
    assert "rmvp_table" not in tables[1] and tables[0]["rmvp_table"]==tables[2]["rmvp_table"]
    base = tables[0]["rmvp_table"].parent
    mode = np.array([major(r) for r in raw])
    filled = np.where(raw<0,mode[:,None],raw)
    np.testing.assert_array_equal(filled,np.fromfile(base/"mvp.geno.bin",dtype="i1").reshape((m,n),order="F"))
    k = np.loadtxt(base/"vanraden_k.tsv")
    from_design = inputs(design)
    bim = [r.split() for r in from_design["bim"].read_text().splitlines()]
    ids = [r.split()[1] for r in from_design["fam"].read_text().splitlines()]
    ys,xs = rows(design/"phenotypes.tsv"),rows(design/"covariates.tsv")
    assert [r["Sample_ID"] for r in ys]==ids==[r["Sample_ID"] for r in xs]
    cov = np.array([list(r.values())[1:] for r in xs],dtype=float)
    plan = {r["Trait_ID"]:r for r in rows(design/"plan.tsv") if r["Use"]=="RUN"}
    cfg = yaml.safe_load((design/"report.md").read_text().split("\n~~~yaml\n")[1].split("\n~~~")[0])["scan"]
    summaries = []
    for folder in (mlm,panel,shared):
        table = rows(folder/"summary.tsv")
        assert [r["Trait_ID"] for r in table]==list(plan)
        summaries.append({r["Trait_ID"]:r for r in table})
    for trait,limits in plan.items():
        y = np.array([float(r[trait]) if r[trait]!="NA" else np.nan for r in ys])
        obs = np.isfinite(y)
        g = raw[:,obs]
        flips = sum((r<0).any() and major(r)!=full for full,r in zip(mode,g))
        if base.parent.name=="Bench" and trait=="Reverse":
            assert major(g[4])!=mode[4] and (g[4]<0).any()
        results = []
        for folder,summary,source in zip((mlm,panel,shared),summaries,("rmvp_shared","panel","rmvp_shared")):
            sub = folder/"traits"/trait
            stats = rows(sub/"statistics.tsv.gz")
            results.append(stats)
            s = summary[trait]
            assert s["Source"]==source and s["Status"]=="OK"
            assert len(stats)==m==int(s["Filtered"])+int(s["Tested"])==int(s["SNPs"])
            assert sum(r["Status"]=="OK" for r in stats)==int(s["Valid"])==int(s["Tested"])-int(s["Invalid"])
            assert rows(sub/"hits.tsv")==[r for r in stats if r["Scope"]!="NONE"]
            for i,(r,b) in enumerate(zip(stats,bim,strict=True)):
                assert [r[z] for z in ("CHR","Variant_ID","POS","ALT","REF")]==[b[j] for j in (0,1,3,4,5)]
                valid = g[i][g[i]>=0]
                assert int(r["N"])==obs.sum() and int(r["N_Missing"])==obs.sum()-valid.size
                alt = valid.sum(dtype=np.int64)
                if valid.size:
                    assert abs(float(r["ALT_Freq"])-alt/(2*valid.size))<1e-12
                if (obs.sum()-valid.size)/obs.sum()>cfg["max_missing"]:
                    assert r["Status"]=="MISSING"
                elif len(set(valid))<2:
                    assert r["Status"]=="MONOMORPHIC"
                elif min(alt,2*valid.size-alt)/(2*valid.size)<cfg["min_maf"]:
                    assert r["Status"]=="MAF"
                else:
                    assert r["Status"] in ("OK","INVALID_STAT","INTERNAL_FLOOR","MODEL_COLLINEAR")
                p = float(r["P"]) if r["Status"]=="OK" else np.inf
                expected = ("STUDY" if p<=float(limits["Study_Threshold"]) else
                            "TRAIT" if p<=float(limits["Trait_Threshold"]) else "NONE")
                assert r["Scope"]==expected
            if trait in ("Dual","Reverse"):
                peak,sign = (3,1) if trait=="Dual" else (-5,-1)
                assert float(stats[peak]["Beta"])*sign>0 and stats[peak]["Scope"]!="NONE", stats[peak]
        compare(results[1],results[2])
        error = check_mlm(mlm/"traits"/trait,results[0],filled[:,obs],k[np.ix_(obs,obs)],cov[obs],y[obs])
        print(f"PASS {trait} n={obs.sum()} m={m} mode_flips={flips} FarmCPU_paths=equal MLM_GLS_beta_error={error:.3g}")


if __name__=="__main__":
    verify(*(Path(p).resolve() for p in sys.argv[1:]))
