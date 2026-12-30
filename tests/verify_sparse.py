"""只读取 simulate_05 的模拟批次。核对 06N、06O，可用 --legacy 在临时目录逐项对照旧算法。"""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
from importlib import import_module
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import chi2

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE/"tests"), str(BASE/"06_gwas/scripts")]
from common.files import receive, records, save, unique
from common.settings import load_yaml
from sparse_data import execute
from verify_05 import decode

aa = import_module("06O_remmax")
KERNELS = BASE/"01_software/checks/sim/kernels"


def compressed(path):
    with gzip.open(path,"rt") as source:
        return list(csv.DictReader(source,delimiter="\t"))


def boundaries():
    """20 对中恰有四对集中在一个位点。改变总对数、命中对数和收敛状态。"""
    data = {(0 if i<4 else i, i+25):(1.,1.,1.,1e-7,1e-7) for i in range(20)}
    _,strict,bh,hub = aa.adjust(data,100000,.05,"CONVERGED")
    assert len(strict)==len(bh)==20 and hub==[20,0,4,.2,"Yes"]
    assert not aa.adjust(data,1000000,.05,"CONVERGED")[1]
    data.popitem()
    assert aa.adjust(data,100000,.05,"CONVERGED")[-1][-1]=="No"
    for fit in ("NOT_CONVERGED","UNVERIFIED"):
        q,strict,bh,hub = aa.adjust(data,100000,.05,fit)
        assert not q
        assert not strict and not bh and hub==["NA"]*5
    assert aa.adjust({},100000,.05,"CONVERGED")[-1]==[0,None,0,0.,"No"]
    print("PASS variance status, full family threshold, empty pairs and 20% hub boundary")


def legacy_n(panel, names, y, marker_count, current, hits):
    # 使用 01 保留的原版 4.9.1 内核。与 R 原表对照前剔除报告精度引起的差异。
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        # 旧内核会把部分文字 ID 当作缺失，仅在临时 FAM 和表型等序替换为无歧义 ID。
        # BED 和 BIM 在原位置只读，04D/06A 保留真实的模拟 ID。
        for ext in ("bed","bim"):
            (work/("copy."+ext)).symlink_to((panel/("sparse30k."+ext)).resolve())
        labels = ["sample_"+str(i) for i in range(len(names))]
        with (work/"copy.fam").open("x") as fam:
            for label in labels:
                print(label,label,0,0,0,-9,sep="\t",file=fam)
        save(work/"traits.tsv","Taxa Value",zip(labels,y))
        execute("mrmlm",["Rscript","--vanilla",KERNELS/"run_blupmrmlm.R",KERNELS/"blup_model.R",
                         work/"copy",work/"traits.tsv","Value",work,str(marker_count),"3","20","2026","1"],
                work,work/"scan.log")
        with (work/"intermediate.csv").open() as f:
            old = list(csv.DictReader(f))
        with (work/"final_results.csv").open() as f:
            old_hits = {r["SNP"]:r for r in csv.DictReader(f)}
        for before,after in zip(old,current,strict=True):
            assert before["SNP"]==after["Variant_ID"] and before["Status"]==after["Status"]
            if before["Status"]=="OK":
                assert np.isclose(float(before["P"]),float(after["P"]),rtol=1e-7,atol=1e-14)
        assert set(old_hits)==set(hits)
        for key,row in hits.items():
            for a,b in [("LOD","LOD"),("Effect","Beta")]:
                assert np.isclose(float(old_hits[key][a]),float(row[b]),rtol=1e-7,atol=5.01e-5)
        print("PASS original BLUPmrMLM",len(current),"markers",len(hits),"hits")


def legacy_o(panel, names, y, current, fit):
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        with (work/"pheno").open("x") as ph, (work/"keep").open("x") as keep:
            for s,value in zip(names,y):
                if value!="NA":
                    print(s,s,1,value,sep="\t",file=ph)
                    print(s,s,sep="\t",file=keep)
        plink = Path(sys.prefix).resolve().parent/"gwas/bin/plink"
        execute("remmax",["python","-B","-s",KERNELS/"run_remmax_epiAA.py",panel/"sparse30k",
                          "pheno","epiAA","1e-5","2026","--keep","keep","--plink",plink],work,work/"scan.log")
        old_fit = aa.convergence(work/"scan.log")
        if fit!="CONVERGED":
            assert not current
            print("PASS old GMAT",old_fit,"new",fit,"no statistics for ineligible trait")
            return
        assert old_fit==fit
        keys = [line.split()[1] for line in (work/"epiAA.bim").read_text().splitlines()]
        before = {}
        with (work/"epiAA").open() as stream:
            next(stream)
            for line in stream:
                i,j,*v = line.split()
                before[keys[int(i)],keys[int(j)]] = list(map(float,v))
        assert len(before)==len(current)
        for row in current:
            expected = before.pop((row["SNP1"],row["SNP2"]))
            values = [float(row[k]) for k in ("EFF","VAR","CHI","P_app","P")]
            np.testing.assert_allclose(expected,values,rtol=1e-7,atol=1e-14)
        assert not before
        print("PASS original GMAT PLINK --mac 1 and REMMAX",fit,len(current),"screened pairs")


def verify(file, steps, legacy):
    boundaries()
    config = load_yaml(file)
    root = Path(config["data_root"])
    assert (root/"truth.npy").is_file(), "仅支持模拟目录"
    def path(step):
        owner = config["panel"] if step=="05G" else config["study"]
        area = "panels" if step=="05G" else "studies"
        out = root/area/(owner)/(step+"_"+config.get("runs",{}).get(step,config["run"]))
        receive(root,out,owner)
        return out
    panel = path("05G")
    a = path("06A")
    names = [s.split()[1] for s in (panel/"sparse30k.fam").read_text().splitlines()]
    markers = [s.split()[1] for s in (panel/"sparse30k.bim").read_text().splitlines()]
    calls = decode(panel/"sparse30k.bed",len(names))
    phe = unique(records(a/"phenotypes.tsv"),"Sample_ID")
    assert list(phe)==names
    traits = [r["Trait_ID"] for r in records(a/"plan.tsv") if r["Use"]=="RUN"]
    alpha = config["gwas"]["design"]["alpha"]
    for step in steps:
        out = path(step)
        summary = unique(records(out/"summary.tsv"),"Trait_ID")
        assert list(summary)==traits
        if step=="06O":
            pairs = compressed(out/"epistasis_pairs.tsv.gz")
            imputation = unique(records(out/"imputation.tsv"),"Trait_ID")
            fits = list(records(out/"fit_audit.tsv"))
            assert set(imputation)=={r["Trait_ID"] for r in fits}==set(traits)
            assert all(r["Variance_Fit"]=="CONVERGED" and r["Status"]=="OK"
                       and r["Trait_ID"] in traits for r in pairs)
            hubs = unique(records(out/"hub_audit.tsv"),"Trait_ID")
        else:
            hits = list(records(out/"hits.tsv"))
            audits = unique(records(out/"fit_audit.tsv"),"Trait_ID")
        for name,row in summary.items():
            y = [r[name] for r in phe.values()]
            observed = np.array([value!="NA" for value in y])
            variable = [key for key,g in zip(markers,calls[:,observed]) if len(set(g)-{-1})>=2]
            m = len(variable)
            assert int(row["Polymorphic"])==m and int(row["N"])==sum(observed)
            print(step,name,"n",sum(observed),"m",m,row["Status"])
            if step=="06N":
                selected = unique((r for r in hits if r["Trait_ID"]==name),"Variant_ID")
                if row["Status"]!="OK":
                    assert not selected and row["Hits"]=="NA"
                    continue
                fit = audits[name]
                assert 0<=float(fit["Gradient"])<float(fit["Tolerance"])
                stats = compressed(out/"traits"/name/"statistics.tsv.gz")
                assert [s["Variant_ID"] for s in stats]==markers
                assert len(selected)==int(row["Hits"])<=int(fit["Selected"])<=int(fit["Screened"])<=m
                assert {s["Variant_ID"] for s in stats if s["Stage"]=="HIT"}==set(selected)
                assert all(float(s["LOD"])>=3 for s in selected.values())
                ok = [r for r in stats if r["Status"]=="OK"]
                assert len(ok)==int(row["Valid"])==m-int(row["Invalid"])
                assert m==int(row["Tested"])
                assert int(row["M_full"])==sum(int(row[k]) for k in ("Not_In_Model_Panel","Filtered_In_Trait","Tested"))
                prob = chi2.sf([(float(s["Beta"])/float(s["SE"]))**2 for s in ok],1)
                np.testing.assert_allclose(prob,[float(s["P"]) for s in ok],rtol=1e-8,atol=1e-14)
                if legacy:
                    legacy_n(panel,names,y,len(markers),stats,selected)
            else:
                part = [r for r in pairs if r["Trait_ID"]==name]
                total = m*(m-1)//2
                assert int(row["M_pairs"])==total
                if total<100000:
                    assert row["Status"]=="INSUFFICIENT_PAIRS" and not part and row["Strict_Hits"]=="NA"
                    continue
                fill = imputation[name]
                selected_keys = set(variable)
                sub = calls[[j for j,key in enumerate(markers) if key in selected_keys]][:,observed]
                missing = int((sub<0).sum())
                assert int(fill["Missing_Before"])==missing==sum(int(fill["Filled_ALT"+str(x)]) for x in range(3))
                assert int(fill["Missing_Sites"])==int((sub<0).any(axis=1).sum())
                assert fill["Missing_After"]==fill["Observed_Changed"]=="0"
                attempts = [f for f in fits if f["Trait_ID"]==name]
                fit = attempts[-1]
                assert fit["Status"]==row["Variance_Fit"]
                if row["Variance_Fit"]!="CONVERGED":
                    assert not part and all(row[k]=="NA" for k in aa.SUMMARY[7:12])
                    assert all(hubs[name][k]=="NA" for k in ("BH_Hits","Top_SNP","Top_Count","Share","Warning"))
                    assert "Randomly select" not in (out/"traits"/name/"remmax.log").read_text()
                    if legacy:
                        legacy_o(panel,names,y,part,row["Variance_Fit"])
                    continue
                assert float(fit["Gradient"])<1e-6 and float(fit["Relative_Update"])<1e-8
                assert all(float(fit[k])>0 for k in ("A","AA","E"))
                assert len(part)+int(row["Invalid"])==int(row["Approx_Pairs"])
                assert int(row["Exact_Pass_Pcut"])==sum(float(r["P"])<1e-5 for r in part)
                valid = part
                for j,r in enumerate(valid):
                    q = min([1.]+[float(s["P"])*total/(i+1) for i,s in enumerate(valid) if i>=j])
                    assert np.isclose(float(r["BH_FDR_FullSet"]),q,rtol=1e-11,atol=0)
                    assert r["SNP1"] in variable and r["SNP2"] in variable
                    assert r["Effect_Allele1"]==r["REF1"] and r["Effect_Allele2"]==r["REF2"]
                if row["Status"]!="OK":
                    assert row["Strict_Hits"]==row["BH_Hits"]==hubs[name]["Warning"]=="NA"
                    assert all(r["SIG_BONF"]==r["SIG_BH_FDR"]=="NA" for r in part)
                else:
                    bh = [r for r in valid if float(r["BH_FDR_FullSet"])<alpha]
                    assert len(bh)==int(row["BH_Hits"])
                    assert int(row["Strict_Hits"])==sum(float(r["P"])<alpha/total for r in valid)
                    counts = Counter(r[k] for r in bh for k in ("SNP1","SNP2"))
                    assert int(hubs[name]["Top_Count"])==max(counts.values(),default=0)
                if legacy and not missing:
                    legacy_o(panel,names,y,part,row["Variance_Fit"])
        print("PASS",step,"panel",config["panel"])


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("steps",choices=["06N","06O"],nargs="+")
    parser.add_argument("--legacy",action="store_true")
    args = parser.parse_args()
    verify(args.project,args.steps,args.legacy)
