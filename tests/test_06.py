"""06 的阈值、分型方向和模块交接。全部从临时模拟面板开始。"""
from importlib import import_module
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import shutil
import sys
import unittest

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests"),str(BASE/"06_gwas/scripts")]
from common.association import association_sections
from common.files import RELEASE,records,receive,unique
from common.settings import load_yaml
from mixed_model import audit_wald,check_log,collinear,numeric,screening
from native import launch
from simulate_05 import build
from simulate_06 import prepare
from study_data import bed_matrix,check_response,decode,marker_rows,read_covariates,threshold
from test_project import preview

design = import_module("06A_design")
report = import_module("06C_report")
conditional = import_module("06E_conditional")
ALL = ("06A","06B","06C","06D","06E")


def settings():
    return load_yaml(BASE/"tests/project.example")["gwas"]


class Settings(unittest.TestCase):
    def test_default_only_three(self):
        self.assertEqual(list(association_sections(settings(),ALL)),list(ALL[:3]))

    def test_independent_options(self):
        c = settings()
        for code in ("06D","06H","06I","06L"):
            self.assertEqual(list(association_sections(c,[code])),["06A",code])
        self.assertEqual(list(association_sections(c,["06E"])),["06A","06B","06C","06E"])
        c["conditional"]["enabled"] = True
        self.assertNotIn("06D",association_sections(c,ALL))
        c["emmax"]["enabled"] = True
        self.assertEqual(list(association_sections(c,ALL)),list(ALL))

    def test_reject_wrong_parameters(self):
        for name,key,value in [
            ("design","pcs",False),("design","pcs",-1),("design","alpha",1),
            ("design","alpha",float("nan")),("design","role","REVIEW_ONLY"),
            ("design","min_observed",0),("design","traits",["A","A"]),
            ("design","traits",[0]),("design","traits","A"),("design","traits",["../x"]),
            ("scan","max_missing",1),("scan","min_maf",.51),("scan","min_maf",False),
            ("report","flank_bp",-1),("report","merg_gap_bp",5),
            ("emmax","enabled",1),("conditional","enabled","true"),("conditional","window_bp",0)]:
            cfg = settings()
            cfg[name][key] = value
            with self.subTest(section=name,key=key,value=value),self.assertRaises(ValueError):
                association_sections(cfg,["06E"] if key=="window_bp" else ALL)

    def test_zero_thresholds_and_no_pc(self):
        cfg = settings()
        cfg["design"]["pcs"] = 0
        cfg["scan"] = dict(min_maf=0,max_missing=0)
        cfg["report"] = dict(flank_bp=0,merge_gap_bp=0)
        self.assertEqual(association_sections(cfg,ALL)["06B"],cfg["scan"])
        self.assertEqual(association_sections(cfg,["06D"])["06A"]["scan"],cfg["scan"])

    def test_dense_and_full_config(self):
        cfg = settings()
        for mode in ("full","dense"):
            cfg["multilocus"]["markers"] = mode
            for step in ("06H","06I"):
                self.assertEqual(association_sections(cfg,[step])[step]["markers"],mode)
        cfg["multilocus"]["markers"] = "auto"
        with self.assertRaises(ValueError):
            association_sections(cfg,["06H"])


class Numeric(unittest.TestCase):
    def test_two_bit_dosage_and_padding(self):
        packed = np.array([[0b11100100,0b11111100]],dtype=np.uint8)
        np.testing.assert_array_equal(decode(packed,5),[[2,-1,1,0,2]])
        np.testing.assert_array_equal(decode(packed[0],3),[2,-1,1])

    def test_bad_bed_size_or_orientation(self):
        with TemporaryDirectory() as t:
            p = Path(t)/"data.bed"
            for data in [b"\x6c\x1b\x00\x00",b"\x6c\x1b\x01"]:
                p.write_bytes(data)
                with self.assertRaises(ValueError):
                    bed_matrix(p,4,1)

    def test_marker_alleles_and_order(self):
        with TemporaryDirectory() as t:
            p = Path(t)/"test.bim"
            row = "1 1:52:A:G 0 52 G A\n"
            for data in [row+row,row.replace("G A","A G"),row.replace("G","A")]:
                p.write_text(data)
                with self.assertRaises(ValueError):
                    list(marker_rows(p))

    def test_call_thresholds_inclusive(self):
        gt = np.array([[0,0,0,2],[2,2,2,0],[0,1,2,-1],[1,1,1,1],
                       [-1,-1,-1,-1],[0,0,0,1],[2,2,2,1],[0,2,-1,-1]])
        miss,af,why = screening(gt,dict(min_maf=.25,max_missing=.25))
        np.testing.assert_array_equal(miss,[0,0,1,0,4,0,0,2])
        np.testing.assert_allclose(af,[.25,.75,.5,.5,0,.125,.875,.5])
        self.assertEqual(list(why),["","","","Monomorphic","Missing","MAF","MAF","Missing"])

    def test_response_reasons(self):
        u = np.column_stack([np.ones(6),np.arange(6)])
        y = np.array([-9.,1,4,1,1,np.nan])
        self.assertEqual(check_response(y,u,6),"TOO_FEW_OBSERVATIONS")
        self.assertEqual(check_response(y,u,5),"OK")
        self.assertEqual(check_response(2*u[:,1]+5,u,5),"CONSTANT_OR_CONFOUNDED")
        self.assertEqual(check_response(np.ones(6),u,6),"CONSTANT_OR_CONFOUNDED")
        # K-only 不使用 PC。相同表型与 PC 共线时，截距模型仍可独立判断。
        self.assertEqual(check_response(2*u[:,1]+5,u[:,:1],5),"OK")
        u[:5,1] = 2
        self.assertEqual(check_response(y,u,5),"DEPENDENT_COVARIATES")

    def test_multilocus_bounds(self):
        from verify_multilocus import boundaries
        boundaries()

    def test_covariate_file(self):
        with TemporaryDirectory() as t:
            p = Path(t)/"pc.tsv"
            for values in ["Y\t1\t0\nX\t1\t1\n","X\t1\t1\nY\t1\t1\n","X\t1\t0\nY\t1\tnan\n"]:
                p.write_text("Sample_ID\tIntercept\tPC1\n"+values)
                with self.assertRaises(ValueError):
                    read_covariates(p,["X","Y"])

    def test_collinear_duplicates(self):
        g = np.array([0.,2,2,0,1,1])
        q = np.linalg.qr(np.column_stack([np.ones(6),g]))[0]
        self.assertTrue(collinear(2-g,.5,q))
        g[-1] = -1
        self.assertTrue(collinear(g,.5,q))
        self.assertFalse(collinear(np.array([2,2,0,0,0,1]),.5,q))

    def test_wald_numbers(self):
        values = dict(beta="0",se=".32",p_wald="1",l_remle="1e-5")
        self.assertEqual(numeric(values),(0.,.32,1.))
        for k,v in [("beta","nan"),("beta","-inf"),("se","0"),("se","NA"),("p_wald","0"),
                    ("p_wald","1.01"),("p_wald","-nan"),("l_remle","0")]:
            self.assertIsNone(numeric({**values,k:v}))
        audit_wald([(0.,.32,1.)],25)
        with self.assertRaises(ValueError):
            audit_wald([(1.,1.,1.)],25)

    def test_log_counts(self):
        log = "\n".join("## number of "+s for s in [
            "total individuals = 90","analyzed individuals = 83","covariates = 5",
            "phenotypes = 1","total SNPs/var = 168","analyzed SNPs/var = 125"])
        log+="\n## vg estimate in the null model = 0.1\n## ve estimate in the null model = 0.2\n"
        with TemporaryDirectory() as t:
            p = Path(t)/"test.log"
            p.write_text(log)
            self.assertEqual(check_log(p,90,83,5,168),(125,.1,.2))
            with self.assertRaises(ValueError):
                check_log(p,90,90,5,168)
            p.write_text(log+log)
            with self.assertRaises(ValueError):
                check_log(p,90,83,5,168)

    def test_bonferroni_boundary(self):
        plan = dict(Study_Threshold=".001",Trait_Threshold=".01")
        self.assertEqual([threshold(plan,p) for p in (.001,.01,.01001)],["STUDY","TRAIT","NONE"])
        self.assertAlmostEqual(report.inflation(np.array([.1,.5,.9])),1.)

    def test_regions_clip_merge_and_tie(self):
        sizes = {s:dict(VCF_Chrom="LG"+s,Length=100) for s in ("1","2")}
        hits = [dict(Chrom_ID=c,Position=pos,P=p,Marker=f"{c}_{pos}",Beta=1,Scope="STUDY")
                for c,pos,p in [("1",1,.01),("1",8,.01),("1",16,.001),("1",99,.001),("2",1,.002)]]
        result = list(report.regions(hits,sizes,dict(flank_bp=2,merge_gap_bp=2)))
        self.assertEqual([r[3:7] for r in result],[[1,10,2,"1_1"],[14,18,1,"1_16"],
                                               [97,100,1,"1_99"],[1,3,1,"2_1"]])

    def test_no_regions_no_bim_read(self):
        self.assertEqual(conditional.windows(SimpleNamespace(),[],50),[])


class Workflow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.template = Path(tmp.name).resolve()/"demo"
        build(cls.template,"Small")
        result = launch(cls.template/"demo.yaml","population_structure",cores=2)
        if result.returncode:
            raise RuntimeError((result.stdout+result.stderr)[-2800:])
        result = launch(cls.template/"demo.yaml","pop_emmax_shared",cores=2)
        if result.returncode:
            raise RuntimeError((result.stdout+result.stderr)[-2800:])
        prepare(cls.template,"Small","Enroll")
        result = launch(cls.template/"Enroll.yaml","gwas",cores=2)
        if result.returncode:
            raise RuntimeError((result.stdout+result.stderr)[-2800:])

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()/"case"
        shutil.copytree(self.template,self.root,ignore=shutil.ignore_patterns(".snakemake","logs"))
        self.home = self.root/"studies/Enroll"
        self.panel = self.root/"panels/Small"
        self.project = self.root/"local.yaml"
        self.cfg = load_yaml(self.root/"Enroll.yaml")
        self.cfg.update(data_root=str(self.root),runs={})
        self.gwas = self.cfg["gwas"]
        self.runs = self.cfg["runs"]

    def invoke(self,target,reason=None,dry=True):
        self.project.write_text(yaml.safe_dump(self.cfg,sort_keys=False))
        if dry:
            code,log = preview(self.project,target)
        else:
            result = launch(self.project,target,cores=2)
            code,log = result.returncode,result.stdout+result.stderr
        if reason:
            self.assertNotEqual(code,0,log[-500:])
            self.assertIn(reason,log,log[-1900:])
        else:
            self.assertEqual(code,0,log[-2000:])
        return log

    def test_default_outputs_and_id_order(self):
        for step in ALL[:3]:
            receive(self.root,self.home/(step+"_r1"),"Enroll")
        for step in ALL[3:]:
            self.assertFalse((self.home/(step+"_r1")).exists())
        values = list(records(self.home/"06A_r1/phenotypes.tsv"))
        self.assertEqual([r["Sample_ID"] for r in values[:3]],["001","1","NA"])
        self.assertEqual(float(values[0]["Noise"]),-9)
        self.assertEqual(sum(r["Reverse"]=="NA" for r in values),7)
        info = unique(records(self.home/"06C_r1/summary.tsv"),"Trait_ID")
        self.assertEqual(info["Fixed"]["Use"],"REVIEW_ONLY")
        self.assertEqual(info["Check"]["Use"],"NOT_SELECTED")
        self.assertEqual(info["Dual"]["Best_Marker"],"1:3101:A:G")
        self.assertEqual(info["Reverse"]["N"],"83")
        self.assertIn("Nothing to be done",self.invoke("gwas"))

    def test_figure_uses_current_release(self):
        for name in ("Dual","Noise","Reverse"):
            data = (self.home/"06C_r1/figures"/(name+".pdf")).read_bytes()
            self.assertTrue(data.startswith(b"%PDF"))
            self.assertIn(f"/Creator (rice_gwas v{RELEASE})".encode(),data)

    def test_preview_isolated(self):
        self.runs.update(dict.fromkeys(ALL,"clean"))
        log = self.invoke("gwas")
        for script in ["06A_design","06B_scan","06C_report"]:
            self.assertIn(script+".py",log)
        for script in ["06D_emmax","06E_conditional","05B_pca","04D_export","03E_export"]:
            self.assertNotIn(script+".py",log)
        self.assertFalse(list(self.home.glob("06*_clean")))

    def test_no_backfill_and_no_overwrite(self):
        self.invoke("gwas_design","输出已经存在")
        self.runs.update(dict.fromkeys(ALL,"new"))
        self.invoke("gwas_scan","06A_new")
        self.invoke("gwas_conditional","06A_new")
        self.assertFalse(list(self.home.glob("06*_new")))

    def test_partial_batch(self):
        self.runs["06C"] = "partial"
        (self.home/"06C_partial").mkdir()
        self.invoke("gwas","不能复用")
        self.assertFalse(any((self.home/"06C_partial").iterdir()))

    def test_optional_without_flag(self):
        self.assertIn("06D_emmax.py",self.invoke("gwas_emmax"))
        self.assertIn("06E_conditional.py",self.invoke("gwas_conditional"))
        self.gwas["conditional"]["enabled"] = True
        log = self.invoke("gwas")
        self.assertIn("06E_conditional.py",log)
        self.assertNotIn("06D_emmax.py",log)
        self.assertNotIn("06B_scan.py",log)

    def test_changed_scan_thresholds(self):
        self.gwas["scan"]["max_missing"] = .01
        self.invoke("gwas","06A 参数已变化")
        self.invoke("gwas_emmax","06A 参数已变化")
        self.runs.update({"06A":"tight","06B":"tight","06C":"tight"})
        log = self.invoke("gwas")
        self.assertIn("06B_scan.py",log)
        self.assertIn("06C_report.py",log)
        self.assertIn("06A_design.py",log)

    def test_emmax_switch_preserves_discovery(self):
        # 即使指定尚不存在的 06B 批次，06D 仍只需 06A 和 05J。
        self.runs["06B"] = "notComputed"
        for mode,batch in [(False,"bn"),(True,"both")]:
            self.gwas["emmax"]["sxx_check"] = mode
            self.runs["06D"] = batch
            self.invoke("gwas_emmax",dry=False)
            folder = self.home/("06D_"+batch)
            receive(self.root,folder,"Enroll")
            branches = unique(records(folder/"branches.tsv"),"Branch")
            self.assertEqual(branches["discovery"]["Status"],"COMPLETED")
            self.assertEqual(branches["sxx_check"]["Status"],"COMPLETED" if mode else "DISABLED")
            self.assertEqual((folder/"sxx_check").is_dir(),mode)
        self.assertFalse((self.home/"06B_notComputed").exists())
        first,second = [self.home/("06D_"+batch)/"discovery" for batch in ("bn","both")]
        for name in ("summary.tsv","hits.tsv"):
            self.assertEqual((first/name).read_bytes(),(second/name).read_bytes())
        for row in records(first/"summary.tsv"):
            if row["Status"]=="OK":
                path = Path("traits")/row["Trait_ID"]/"statistics.tsv.gz"
                with gzip.open(first/path) as a,gzip.open(second/path) as b:
                    self.assertEqual(a.read(),b.read())
        self.runs.pop("06B")
        self.gwas["emmax"]["enabled"] = True
        missing = self.home/"06D_both/sxx_check/summary.tsv"
        missing.rename(missing.with_suffix(".missing"))
        self.invoke("gwas","不能复用")

    def test_missing_shared_inputs(self):
        self.runs.update({"05J":"absent","05F":"absent"})
        for target in ("gwas_emmax","gwas_emmax_k"):
            self.invoke(target,"snakemake pop_emmax_shared")
        for target in ("gwas_blink","gwas_mlmm"):
            self.gwas["multilocus"]["markers"] = "dense"
            self.invoke(target,"snakemake pop_hd_panel")
            self.gwas["multilocus"]["markers"] = "full"
            log = self.invoke(target)
            self.assertNotIn("05F_absent",log)
            self.assertNotIn("06B_scan.py",log)

    def test_changed_plan(self):
        self.gwas["design"]["pcs"] = 3
        self.invoke("gwas","06A 参数已变化")
        self.invoke("gwas_emmax","06A 参数已变化")

    def test_missing_upstream(self):
        self.runs.update(dict.fromkeys(ALL,"new"))
        for code in ["04D","05C","05B","03E"]:
            self.runs[code] = "absent"
            self.invoke("gwas",code+"_absent")
            del self.runs[code]
        self.assertFalse(list(self.home.glob("06*_new")))

    def test_corrupted_table_same_length(self):
        path = self.home/"06B_r1/traits/Dual/statistics.tsv.gz"
        before = path.read_bytes()
        path.write_bytes(before[:-1]+bytes([before[-1]^1]))
        self.invoke("gwas","交接记录不符")

    def test_corrupted_kinship_order(self):
        path = self.panel/"05C_r1/kinship_ids.tsv"
        lines = path.read_text().splitlines(keepends=True)
        lines[1],lines[2] = lines[2],lines[1]
        path.write_text("".join(lines))
        self.invoke("gwas","交接记录不符")

    def test_reject_bad_kinship_and_pca(self):
        ids = [r["Sample_ID"] for r in records(self.panel/"05C_r1/kinship_ids.tsv")]
        files = {"ids":"05C_r1/kinship_ids.tsv","pcs":"05B_r1/pcs.tsv","kinship":"05C_r1/kinship.tsv"}
        stub = SimpleNamespace(cfg={"pcs":4},out=self.root,read=lambda step,key,name:self.panel/files[key])
        path = self.panel/files["pcs"]
        lines = path.read_text().splitlines(keepends=True)
        lines[1],lines[2] = lines[2],lines[1]
        path.write_text("".join(lines))
        with self.assertRaisesRegex(ValueError,"05B"):
            design.structure(stub,ids)
        k = self.panel/files["kinship"]
        matrix = np.loadtxt(k)
        matrix[2,5]+=.1
        np.savetxt(k,matrix)
        with self.assertRaisesRegex(ValueError,"05C"):
            design.structure(stub,ids)

    def test_bed_changed_at_execution(self):
        self.runs["06A"] = "wrong"
        path = self.panel/"03E_r1/panel.bed"
        before = path.read_bytes()
        path.write_bytes(before[:-1]+bytes([before[-1]^3]))
        self.invoke("gwas_design","交接内容有变化",dry=False)
        self.assertFalse((self.home/"06A_wrong/inputs.tsv").exists())

    def test_reject_excess_pc_and_review_trait(self):
        self.runs["06A"] = "tooMany"
        self.gwas["design"]["pcs"] = 100
        self.invoke("gwas_design","主成分数量",dry=False)
        self.gwas["design"].update(pcs=4,traits=["Fixed"])
        self.runs["06A"] = "review"
        self.invoke("gwas_design","角色不符",dry=False)

    def test_small_n_not_silently_removed(self):
        self.runs["06A"] = "limited"
        self.gwas["design"]["min_observed"] = 85
        self.invoke("gwas_design",dry=False)
        plan = unique(records(self.home/"06A_limited/plan.tsv"),"Trait_ID")
        self.assertEqual(plan["Reverse"]["Use"],"HOLD")
        self.assertEqual(plan["Reverse"]["Reason"],"TOO_FEW_OBSERVATIONS")
        self.assertEqual(plan["Dual"]["Family_N"],"3")
        self.assertFalse((self.home/"06B_limited").exists())

    def test_subset_does_not_shrink_family(self):
        self.runs["06A"] = "subset"
        self.gwas["design"]["traits"] = ["Dual"]
        self.invoke("gwas_design",dry=False)
        plan = unique(records(self.home/"06A_subset/plan.tsv"),"Trait_ID")
        self.assertEqual(plan["Reverse"]["Use"],"NOT_SELECTED")
        self.assertAlmostEqual(float(plan["Dual"]["Study_Threshold"]),.05/(3*168))
        self.assertEqual(list(next(records(self.home/"06A_subset/phenotypes.tsv"))),["Sample_ID","Dual"])


if __name__=="__main__":
    unittest.main()
