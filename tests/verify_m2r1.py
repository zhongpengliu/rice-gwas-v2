"""只读核对两代模拟验收目录，另存供人阅读的分类汇总。"""
from collections import Counter
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE)]
from common.files import save, unique
from verify_rmvp_models import rows, inputs, major


def check_farm(current, previous):
    a, b = inputs(current), inputs(previous)
    for k in ["phenotypes","covariates","bim","bed","fam"]:
        assert inputs(a["design_table"].parent)[k].read_bytes() == inputs(b["design_table"].parent)[k].read_bytes()
    assert rows(current/"hits.tsv")==rows(previous/"hits.tsv")
    totals = Counter()
    for item in rows(current/"summary.tsv"):
        rel = Path("traits")/item["Trait_ID"]/"statistics.tsv.gz"
        for new,old in zip(rows(current/rel),rows(previous/rel),strict=True):
            if old["Status"] == "OK":
                assert new==old
                totals["Unchanged"] += 1
            else:
                assert old["Variant_ID"]==new["Variant_ID"] and new["Scope"]=="NONE"
                totals[old["Status"]+"->"+new["Status"]] += 1
    print("PASS matched simulation, all valid statistics and hits unchanged",dict(totals))


def audit_farm(folder):
    root = folder.parents[2]
    direct = inputs(folder)["design_table"].parent
    raw = np.load(root/"truth.npy")
    fill = np.where(raw<0,np.array([major(r) for r in raw])[:,None],raw)
    pheno = rows(direct/"phenotypes.tsv")
    loops = rows(folder/"iterations.tsv")
    diagnostics = rows(folder/"diagnostics.tsv")
    for s in rows(folder/"summary.tsv"):
        trait = s["Trait_ID"]
        bad = [r for r in diagnostics if r["Trait_ID"]==trait]
        assert len(bad)==int(s["Invalid"])==sum(int(s[k]) for k in ["Model_Collinear","Internal_Floor","Unexplained"])
        assert s["Loop_Audit"]=="VERIFIED"
        final, = [r for r in loops if r["Trait_ID"]==trait and r["Final_Scan"]=="Yes"]
        stats = rows(folder/"traits"/trait/"statistics.tsv.gz")
        index = {r["Variant_ID"]:i for i,r in enumerate(stats)}
        assert len(index)==len(raw)
        sample = [j for j,rec in enumerate(pheno) if rec[trait]!="NA"]
        for r in bad:
            i = index[r["Variant_ID"]]
            assert stats[i]["Status"]==r["Status"] and stats[i]["Scope"]=="NONE"
            assert stats[i]["Beta"]==stats[i]["SE"]==stats[i]["P"]==stats[i]["Pass_Legacy"]=="NA"
            if r["Reason"] in ("IDENTICAL","COMPLEMENT"):
                assert r["Matched_QTN"] in final["Variant_IDs"].split(",") and r["Loop"]==final["Loop"]
                j = index[r["Matched_QTN"]]
                assert i!=j and float(r["Residual_SS"])<1e-8
                ref = fill[j,sample]
                assert np.array_equal(fill[i,sample],ref if r["Reason"]=="IDENTICAL" else 2-ref)
        yield [root.name,trait,s["N"],s["Tested"],s["Valid"],s["Invalid"],s["Model_Collinear"],
               s["Internal_Floor"],s["Unexplained"],final["Loop"],s["Trait_Hits"]]


def compare_grid(root,old,new):
    """用两个版本的实际 200 轮结果验证数值轨迹，防止预算对照换成另一套输入。"""
    grid = []
    prior = unique(rows(old/"summary.tsv"),"Trait_ID")
    probes = {"frequency":new,"mode":new.with_name("06O_mode")}
    by_method = {k:unique([r for r in rows(f/"fit_audit.tsv") if r["Attempt"]=="1"],"Trait_ID")
                 for k,f in probes.items()}
    for item in sorted(root.glob("fit-*-*.log")):
        result = [s.split("\t")[1:] for s in item.read_text().splitlines() if s.startswith("RESULT\t")]
        assert [int(row[6]) for row in result]==[200,500,1000,2000]
        for row in result:
            trait,method,initial,n,m,missing,cap,iterations,ok,g,u,a,aa,e = row
            assert (int(ok)==1)==(float(g)<1e-6 and float(u)<1e-8)
            assert int(iterations)<=int(cap) and n==prior[trait]["N"] and m==prior[trait]["Polymorphic"]
            if initial=="unit" and cap=="200":
                if method=="legacy":
                    expected = prior[trait]["Variance_Components"].split(",")
                else:
                    expected = [by_method[method][trait][k] for k in ("A","AA","E")]
                np.testing.assert_allclose(np.array([a,aa,e],float),np.array(expected,float),rtol=1e-10)
            grid.append(row)
    wanted = {(t,m,s,c) for t in prior for m in ["legacy","frequency","mode"] for s in ["unit","scaled"]
              for c in ["200","500","1000","2000"]}
    assert {(r[0],r[1],r[2],r[6]) for r in grid}==wanted and len(wanted)==len(grid)
    print("PASS native fit trajectories",len(grid)//4,"checkpoints",len(grid),"converged",sum(int(r[8]) for r in grid))
    return grid


def collect(root):
    outcomes = []
    for f in sorted((root/"cases").glob("*/outcome.tsv")):
        record, = rows(f)
        folder = f.parent
        fits = rows(folder/"fit_audit.tsv")
        filled, = rows(folder/"imputation.tsv")
        log = folder/"readback.log"
        checked = log.exists()
        if checked:
            assert "PASS two GMAT readers and K" in log.read_text()
        assert filled["Missing_After"]==filled["Observed_Changed"]=="0"
        assert int(filled["Missing_Before"])==sum(int(filled["Filled_ALT"+v]) for v in "012")
        assert record["Variance_Fit"]==fits[-1]["Status"]
        pairs = rows(folder/"pairs.tsv")
        if record["Variance_Fit"]!="CONVERGED":
            assert not pairs and record["Strict_Hits"]==record["BH_Hits"]=="NA"
        else:
            assert int(record["Strict_Hits"])==sum(r["SIG_BONF"]=="Yes" for r in pairs)
        outcomes.append([folder.name,len(fits),filled["Missing_Before"],"PASS" if checked else "NOT_RUN",
                         fits[0]["Diagnostic"],fits[0]["Boundary"],*record.values()])
    assert outcomes
    return ["Case","Attempts","Missing_Before","Readers_and_K","Diagnostic","Boundary",*record],outcomes


def main(root,previous,dest):
    for r in (root,previous):
        if not __debug__ or not (r/"Bench/truth.npy").is_file():
            raise ValueError("仅接收有真值的模拟目录")
    old = previous/"Bench/studies/Study"
    new = root/"Bench/studies/Study"
    check_farm(new/"06M_validated",old/"06M_final")
    farm = []
    for folder in [new/"06M_validated",*(root/c/"studies/Study/06M_r1" for c in ["OneChrom","Unlabelled","ThreeGroups"])]:
        farm.extend(audit_farm(folder))
    grid = compare_grid(root,old/"06O_final",new/"06O_validated")
    columns,observed = collect(root)
    for name in ["pairs.tsv","fit_audit.tsv","imputation.tsv","outcome.tsv"]:
        assert (root/"cases/strong5"/name).read_bytes()==(root/"cases/strong5repeat"/name).read_bytes()
    dest.mkdir()
    save(dest/"farmcpu.tsv","Dataset Trait_ID N Tested Valid Invalid Model_Collinear Floor Unknown Last_Loop Hits",farm)
    save(dest/"variance_grid.tsv","Trait_ID Method Start N M Missing Cap Iterations Converged Gradient Update A AA E",grid)
    save(dest/"simulations.tsv",columns,observed)
    print("PASS",len(observed),"scenarios,",sum(o[3]=="PASS" for o in observed),"two-reader checks,",
          len(farm),"FarmCPU trait checks; fixed-seed rerun identical")


if __name__=="__main__":
    main(*(Path(x).resolve() for x in sys.argv[1:]))
