"""模拟验收。仅依赖 03E VCF、04D、05、06A 和待检验的 06D/06L，不读取 06B。"""
from pathlib import Path
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE)]
from verify_06 import assay, basis, gls, rows
from common.files import receive, records, unique
from common.settings import load_yaml


class Simulation:
    def __init__(self, config):
        self.cfg = load_yaml(config)
        self.root = Path(self.cfg["data_root"])
        truth = self.root/"truth.npy"
        if not __debug__ or not truth.is_file():
            raise ValueError("仅供模拟输入复算，必须启用断言")
        self.options = self.cfg["gwas"]
        a = self.folder("06A")
        receive(self.root,a,self.cfg["study"])
        ids,self.meta,self.gt = assay(self.folder("03E")/"panel.vcf.gz")
        np.testing.assert_array_equal(self.gt,np.load(truth))
        detail = self.options["design"]
        pcs = unique(records(self.folder("05B")/"pcs.tsv"),"Sample_ID")
        self.x = np.array([[1.,*(float(pcs[s][f"PC{j+1}"]) for j in range(detail["pcs"]))] for s in ids])
        self.ids = ids
        self.plan = {r["Trait_ID"]:r for r in records(a/"plan.tsv") if r["Use"]=="RUN"}
        phenotypes = "traits.tsv" if detail["role"]=="PRIMARY" else "sensitivity.tsv"
        obs = unique(records(self.folder("04D")/phenotypes),"Sample_ID")
        self.traits = {t:np.array([float(obs[s][t]) if s in obs and obs[s][t]!="NA" else np.nan for s in ids])
                       for t in self.plan}

    def folder(self,step):
        area,owner = ("studies","study") if step[:2] in ("04","06") else ("panels","panel")
        run = self.cfg.get("runs",{}).get(step,self.cfg.get("run","r1"))
        return self.root/area/self.cfg[owner]/(step+"_"+run)

    def kinship(self,step):
        path = self.folder(step)
        assert list(unique(records(path/"kinship_ids.tsv"),"Sample_ID"))==self.ids
        return np.loadtxt(path/("kinship.tsv" if step=="05C" else "kinship_bn.tsv"))

    def summary(self,step,branch=""):
        path = self.folder(step)
        receive(self.root,path,self.cfg["study"])
        result = unique(records(path/branch/"summary.tsv"),"Trait_ID")
        assert list(result)==list(self.plan)
        return result

    def stats(self,folder,summary):
        table = rows(folder/"statistics.tsv.gz")
        assert len(table)==len(self.meta)==int(summary["Full_SNPs"])
        for r,(key,pos,ref,alt) in zip(table,self.meta,strict=True):
            assert (r["Variant_ID"],int(r["POS"]),r["REF"],r["ALT"])==(key,pos,ref,alt)
            assert all(k is not None and v is not None for k,v in r.items())
            assert r["Trait_ID"]==summary["Trait_ID"] and r["N"]==summary["N"]
        assert int(summary["Valid"])==sum(r["Status"]=="OK" for r in table)
        assert int(summary["Valid"])+int(summary["Invalid"])==int(summary["Tested"])
        assert int(summary["Tested"])+int(summary["Filtered_In_Trait"])+int(summary["Not_In_Model_Panel"])==len(table)
        return table


def verify(sim,step):
    x = sim.x if step=="06D" else sim.x[:,:1]
    branches = ["discovery"] if step=="06D" else [""]
    if step=="06D" and sim.options.get("emmax",{}).get("sxx_check",False):
        branches.append("sxx_check")
    assert (sim.folder(step)/"sxx_check").exists()==("sxx_check" in branches)
    if step=="06D":
        index = unique(records(sim.folder(step)/"branches.tsv"),"Branch")
        assert set(index)=={"discovery","sxx_check"}
        assert index["discovery"]["Purpose"]=="DISCOVERY" and index["sxx_check"]["Purpose"]=="SOFTWARE_CHECK"
        for branch,row in index.items():
            source,path = ("05J","kinship_bn.tsv") if branch=="discovery" else ("05C","kinship.tsv")
            assert row["Source_Step"]==source
            if branch in branches:
                assert row["Status"]=="COMPLETED" and sim.root/row["Source_Path"]==sim.folder(source)/path
            else:
                assert row["Status"]=="DISABLED" and row["Source_Path"]=="NA"
    for branch in branches:
        check = branch=="sxx_check"
        k = sim.kinship("05C" if check else "05J")
        result = sim.summary(step,branch)
        count,errors,hits = 0,np.zeros(3),[]
        for t,s in result.items():
            assert s["Kinship"]==("sXX" if check else "BN")
            assert int(s["PCs"])==x.shape[1]-1
            if s["Status"] not in ("OK","NO_VALID_TEST"):
                assert s["Tested"]=="NA"
                continue
            path = sim.folder(step)/branch/"traits"/t
            y = sim.traits[t]
            use = np.isfinite(y)
            assert use.sum()==int(s["N"])
            ev,u,ux,uy = basis(k,use,x,y)
            _,_,delta,vg,ve,_ = np.loadtxt(path/"emmax.reml")
            assert vg>0 and ve>0 and math.isclose(delta,ve/vg,rel_tol=1e-6)
            table = sim.stats(path,s)
            for r,g in zip(table,sim.gt,strict=True):
                if r["Status"]!="OK":
                    assert r["P"]==r["Beta"]=="NA" and r["Scope"]=="NONE"
                    continue
                v = g[use].astype(float)
                assert (v<0).sum()==int(r["N_Missing"])
                v[v<0] = v[v>=0].mean()
                beta,se,p,_ = gls(ev,np.column_stack((ux,u@v)),uy,1/delta)
                gap = [abs(beta-float(r["Beta"])),abs(se-float(r["SE"])),
                       abs(math.log10(p)-math.log10(float(r["P"])))]
                assert max(gap[:2])<5e-7 and gap[2]<1e-5,(step,t,r["Variant_ID"],gap)
                errors = np.maximum(errors,gap)
                count += 1
                if r["Scope"]!="NONE":
                    hits.append(r)
            assert int(s["Trait_Hits"])==sum(r["Scope"]!="NONE" for r in table)
        assert hits==list(records(sim.folder(step)/branch/"hits.tsv"))
        print(step,branch or "BN",count,"max_abs_beta_se_logp",errors)


if __name__=="__main__":
    sim = Simulation(Path(sys.argv[1]))
    for step in sys.argv[2:] or ("06D","06L"):
        assert step in ("06D","06L")
        verify(sim,step)
