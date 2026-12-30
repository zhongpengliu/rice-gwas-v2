"""M3 验收。用 Bench 的模拟真值复算 GLS、检查交接与计数，比较独立批次的全部业务表。"""
import csv
import gzip
import math
from collections import Counter,defaultdict
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common.files import receive, records, unique
from common.post import POST,post_parents,post_sections,A_MODELS,B_MODELS
from common.settings import load_yaml,embedded
from common.plan import Plan
from verify_m3_magma import verify as verify_magma


def compressed(path):
    with gzip.open(path,"rt") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def load(config):
    cfg=load_yaml(config)
    root=Path(cfg["data_root"])
    assert __debug__ and root==config.parent and (root/"truth.npy").is_file()
    plan=Plan({k:cfg[k] for k in ("data_root","reference","panel","study","run","runs")})
    chosen,options=post_sections(cfg["post_gwas"],cfg["gwas"],tuple(POST))
    assert chosen==list(POST)
    sections,all_files={},{}
    for step in chosen:
        folder=plan.folder(step)
        items=receive(root,folder,plan.owner[step])
        sections[step]=items
        assert embedded(items["report"])==options[step]
        parents=post_parents(step,options[step])
        for key,alias in parents.items():
            assert items[alias]==plan.folder(key)/"inputs.tsv",(step,key)
        assert set(parents.values())=={k for k,f in items.items() if f.name=="inputs.tsv"}
        for k,f in items.items():
            if folder not in f.parents or k=="report":
                continue
            table=f.relative_to(folder).as_posix()
            all_files[step+"/"+table]=gzip.decompress(f.read_bytes()) if f.suffix==".gz" else f.read_bytes()
        assert {p for p in folder.rglob("*") if p.is_file()}=={f for f in items.values() if folder in f.parents}|{folder/"inputs.tsv"}
    return plan,sections,all_files


def crosscheck(plan,items):
    b,c=items["07B"],items["07C"]
    design=receive(plan.root,plan.folder("06A"),plan.owner["06A"])
    main=receive(plan.root,plan.folder("06B"),plan.owner["06B"])
    table=unique(records(design["plan"]),"Trait_ID")
    status=unique(records(main["summary"]),"Trait_ID")
    truth=np.load(plan.root/"truth.npy")
    m,n = truth.shape
    markers=[r.split()[1] for r in design["bim"].read_text().splitlines()]
    index=dict(zip(markers,range(m),strict=True))
    assert len(index)==m
    phenos=list(records(design["phenotypes"]))
    fam=[row.split()[1] for row in design["fam"].read_text().splitlines()]
    assert fam==[r["Sample_ID"] for r in phenos]
    observed={t:np.array([r[t]!="NA" for r in phenos]) for t in status}
    comparison=list(records(b["comparison"]))
    hits=compressed(b["hit_qc"])
    all_models=set(A_MODELS+B_MODELS)
    conflicts,compared=0,0
    for t,model in status.items():
        rows=[r for r in comparison if r["Trait_ID"]==t]
        models=unique((r for r in rows if r["Layer"]=="MODEL"),"Step")
        assert set(models)==all_models
        for step,r in models.items():
            assert int(r["Tested"])+int(r["Filtered"])+int(r["Not_In_Panel"])==m
            assert int(r["Valid"])+int(r["Invalid"])==int(r["Tested"])
            leads=[q for q in rows if q["Step"]==step and q["Layer"]=="LEAD" and q["Analysis"]==r["Analysis"]]
            common=[q for q in leads if q["Lead_Status"]=="OK"]
            assert len(common)==int(r["Comparable"])
            if common:
                assert float(r["Replication_Rate"])==sum(int(x["Replicated"]) for x in common)/len(common)
            else:
                assert r["Replication_Rate"]=="NA"
        same,=[r for r in rows if r["Analysis"]=="sxx_check" and r["Layer"]=="ROBUSTNESS"]
        data=receive(plan.root,plan.folder("06D"),plan.owner["06D"])
        common,different=0,[]
        for x,y in zip(compressed(main["stats_"+t]),compressed(data["sxx_check_stats_"+t]),strict=True):
            assert x["Variant_ID"]==y["Variant_ID"] and x["N"]==y["N"]
            if x["Status"]==y["Status"]=="OK":
                common+=1
                if np.sign(float(x["Beta"]))!=np.sign(float(y["Beta"])):
                    different.append((x["Variant_ID"],x["P"],y["P"]))
        assert int(same["Shared_Valid"])==common and int(same["Same_Direction"])==common-len(different)
        conflicts+=len(different)
        compared+=common
        print("PASS matching K",t,common,"sign differences",different)
        aa,=[r for r in rows if r["Layer"]=="INTERACTION"]
        assert aa["Status"]=="NOT_CONVERGED" and aa["Strict_Hits"]==aa["BH_Hits"]=="NA"
    bad=[r for r in hits if r["Step"]=="06M" and r["Status"]=="MODEL_COLLINEAR"]
    assert len(bad)==2 and all(r["Seed"]=="0" and r["Region_ID"]=="NA" and r["Model_Lead"]=="0" for r in bad)
    print("PASS denominators and exclusions",len(bad),"direction agreement",compared-conflicts,compared)
    regions=list(records(b["regions"]))
    windows=list(records(b["windows"]))
    assert Counter(q["Evidence_Tier"] for q in regions)=={"Tier 1":2,"Tier 3":2}
    assert not any(r["Trait_ID"]=="Noise" for r in regions)
    for q in regions:
        t=q["Trait_ID"]
        gt=truth[index[q["Rep_SNP"]]]
        for arr,name in [(gt,"Minor_Hom"),(gt[observed[t]],"Minor_Hom_Pheno")]:
            assert min((arr==0).sum(),(arr==2).sum())==int(q[name])
        if q["Evidence_Tier"]=="Tier 1":
            assert set(q["Linked_Models"].split(","))==all_models and q["Independent_Validation_Status"]=="PENDING"
            assert q["InterChr_LD_Status"]=="LD_NOT_TESTED"
        assert q["Strict_Pairs"]==q["BH_Only_Pairs"]=="NA"
        signals=[x for x in hits if x["Trait_ID"]==t and x["Region_ID"]==q["Region_ID"]]
        linked=set()
        for r in signals:
            if r["Model_Lead"]!="1":
                continue
            data=truth[index[r["Variant_ID"]]]
            mask=(gt>=0)&(data>=0)
            r2=np.corrcoef(gt[mask],data[mask])[0,1]**2
            assert math.isclose(r2,float(r["Direct_r2"]),abs_tol=1.e-10)
            if r2>=.60:
                linked.add(r["Step"])
        assert set(q["Linked_Models"].split(","))==linked
    summary=list(records(c["summary"]))
    assert [(r["Trait_ID"],r["Window_ID"]) for r in summary]==[(r["Trait_ID"],r["Window_ID"]) for r in windows]
    pips=compressed(c["pips"])
    sets=list(records(c["credible_sets"]))
    # 独立使用模拟真值与矩阵逆直接算 GLS，不调用白化与 BED 解码函数。
    k=np.loadtxt(design["kinship"])
    cov=np.loadtxt(design["covariates"],delimiter="\t",skiprows=1,usecols=range(1,2+embedded(design["report"])["pcs"]))
    max_error=0.
    for row in summary:
        t,w=row["Trait_ID"],row["Window_ID"]
        records_w=[r for r in pips if (r["Trait_ID"],r["Window_ID"])==(t,w)]
        assert row["Status"]=="CONVERGED" and row["Score_Eligible"]=="1" and row["LD_Plot_Status"]=="OK"
        assert int(row["Input_SNPs"])==sum(int(row[key]) for key in ("Unusable_06B","Low_MAF","Constant","Collinear","Model_SNPs"))
        assert int(row["Model_SNPs"])==len(records_w)
        assert all(0<=float(r["PIP"])<=1 for r in records_w)
        ix=observed[t]
        x=truth[[index[r["Variant_ID"]] for r in records_w]][:,ix].T.astype(float)
        x[x<0]=np.nan
        x=np.where(np.isnan(x),np.nanmean(x,axis=0),x)
        y=np.array([float(r[t]) for r in phenos if r[t]!="NA"])
        z=cov[ix]
        vg,ve=[float(status[t]["Null_"+a]) for a in ("Vg","Ve")]
        mat=np.linalg.inv(vg*k[np.ix_(ix,ix)]+ve*np.eye(len(y)))
        proj=mat-mat@z@np.linalg.inv(z.T@mat@z)@z.T@mat
        calc=np.sqrt(len(y))*x.T@proj@y/np.sqrt(np.diag(x.T@proj@x)*(y@proj@y))
        got=np.array([float(r["Z"]) for r in records_w])
        np.testing.assert_allclose(calc,got,rtol=1.e-10,atol=1.e-10)
        max_error=max(max_error,float(abs(calc-got).max()))
        assert len(y)==int(row["N"])==int(table[t]["N"])
    # 以下为独立的 Bench 模拟真值，严禁在业务脚本中按这些编号筛选。
    expected={("Dual",markers[3]),("Dual",markers[20]),("Reverse",markers[-5])}
    assert len(sets)==len(expected) and {(r["Trait_ID"],r["Variant_ID"]) for r in sets}==expected
    assert all(float(q["Coverage"])>=.95 and float(q["Purity_Min_Abs_R"])>=.5 for q in sets)
    assert all(int(r["N_DP"])==int(r["N"]) and float(r["Median_DP"])==15. for r in records(c["depth"]))
    print("PASS measured GLS",len(pips),"max absolute z error",max_error,"credible sets",len(sets))


def compare(first,second):
    plan,sections,reference=load(first)
    other,_,duplicate=load(second)
    assert all(plan.run[k]!=other.run[k] for k in POST)
    assert all(plan.run[k]==other.run[k] for k in plan.run if k not in POST)
    assert set(reference)==set(duplicate)
    for k,data in reference.items():
        assert data==duplicate[k],k
        print("IDENTICAL",k,len(data))
    print("PASS equal tables and graphics",len(reference))
    crosscheck(plan,sections)
    verify_magma(plan.root,plan.owner["07A"],plan.run["07A"])


if __name__=="__main__":
    compare(*(Path(arg).resolve(strict=True) for arg in sys.argv[1:]))
