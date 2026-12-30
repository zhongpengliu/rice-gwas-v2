"""04 单元测试与原生 Snakemake 的小型集成测试。只操作新建的临时研究。"""
from argparse import Namespace
from contextlib import redirect_stdout
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import sys
import unittest

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests"),str(BASE/"04_phenotype_qc/scripts")]
from common.files import records, save, unique
from common.phenotype import sections, Stage
from common.settings import load_yaml
from native import launch
from test_inputs import make_book, phenotype
a = import_module("04A_clean")
b = import_module("04B_assess")
d = import_module("04D_export")
EXAMPLE = BASE/"tests/project.example"


def cfg():
    return load_yaml(EXAMPLE)["phenotype_qc"]


class NumericRules(unittest.TestCase):
    def value(self,raw,reason="",zero="keep",codes="",lo="",hi=""):
        return a.clean(raw,reason,dict(Zero_Policy=zero,Missing_Codes=codes,Min=lo,Max=hi))

    def test_zero_is_a_decision(self):
        for s in ("0","-0.000","0e8"):
            self.assertEqual(self.value(s,"ZERO","keep"),(s,""))
            self.assertEqual(self.value(s,"ZERO","missing"),("NA","ZERO_MISSING"))
            self.assertEqual(self.value(s,"ZERO","review"),(s,"ZERO_REVIEW"))

    def test_error_cells_keep_reason(self):
        for s,reason in [("#DIV/0!","EXCEL_ERROR"),("=22","FORMULA_UNEVALUATED"),("0","BOOLEAN"),
                         ("1980-01-01","DATE"),("","EMPTY")]:
            self.assertEqual(self.value(s,reason),("NA",reason))

    def test_missing_exact_match(self):
        self.assertEqual(self.value("NA","TEXT",codes="NA|-9"),("NA","DECLARED_MISSING"))
        self.assertEqual(self.value("-9",codes="NA|-9"),("NA","DECLARED_MISSING"))
        for x in ("3NA4","1NA8","na","NA "):
            self.assertEqual(self.value(x,"TEXT",codes="NA"),("NA","UNRESOLVED_TEXT"))
        self.assertEqual(self.value("-90",codes="-9"),("-90",""))

    def test_finite_numbers(self):
        for x in ("Inf","1e999","1e-900","-inf","nan","True","1,200"," 2 "):
            self.assertEqual(self.value(x)[0],"NA")
        self.assertEqual(self.value("03.40e1","NUMERIC_TEXT"),("03.40e1","NUMERIC_TEXT"))

    def test_closed_boundaries_without_rounding(self):
        for v in ("1.000","1.25","2","1e0"):
            self.assertEqual(self.value(v,lo="1",hi="2")[0],v)
        self.assertEqual(self.value("2.0000000000000000001",hi="2"),("NA","OUT_OF_RANGE"))

    def test_group_missing_and_explained_fraction(self):
        y = np.array([1.,1.,3.,3.,5.,np.nan,99.])
        labels = np.array(["a","a","b","b","c","c",""])
        r2,gap,_ = b.group_metrics(y,{g:labels==g for g in ["a","b","c"]})
        self.assertAlmostEqual(r2,1)
        self.assertEqual(gap,0.5)
        self.assertEqual(b.group_metrics(y,{})[:2],(None,None))

    def test_outlier_and_zero_mad(self):
        for x in (np.zeros(50),np.full(10,np.nan)):
            _,outliers,_,_ = b.summary(x,{},cfg()["columns"])
            self.assertEqual(len(outliers),0)
        self.assertEqual(list(b.summary(np.r_[np.arange(100),500],{},cfg()["columns"])[1]),[100])

    def test_sequence_boundary(self):
        x = np.array([True,True,False,True,True,True,False])
        self.assertEqual(list(b.runs(x,3)),[(3,6)])
        self.assertEqual(list(b.runs(x,4)),[])

    def test_repeated_or_offset_environment(self):
        plan = [dict(Trait_ID="T",Source_Column=k) for k in "xy"]
        x = np.arange(100,dtype=float)
        config = sections(cfg(),"04B")["04B"]
        for delta,code in [(0,"DUPLICATE_ENV"),(20,"FIXED_OFFSET")]:
            y = x+delta
            y[:5]+=5
            flags=[]
            b.compare_pairs(plan,dict(x=x,y=y),config,lambda k,c,**kw:flags.append(c))
            self.assertEqual(flags,[code])
            y[5]+=3
            flags.clear()
            b.compare_pairs(plan,dict(x=x,y=y),config,lambda k,c,**kw:flags.append(c))
            self.assertEqual(flags,[])

    def test_tiny_units_do_not_create_duplicate_environments(self):
        x = np.arange(80)*1e-11
        flags = []
        plan = [dict(Trait_ID="T",Source_Column=k) for k in "xy"]
        b.compare_pairs(plan,dict(x=x,y=2*x),sections(cfg(),"04B")["04B"],lambda k,c,**kw:flags.append(c))
        self.assertEqual(flags,[])

    def test_fam_exact_strings_and_duplicates(self):
        with TemporaryDirectory() as tmp:
            f = Path(tmp)/"panel.fam"
            task = Namespace(cfg={"use_panel":True},links={},read=lambda *args:f)
            rows = ["001 001 0 0 0 -9","1 1 0 0 0 -9","NA NA 0 0 0 -9"]
            f.write_text("\n".join(rows))
            self.assertEqual(d.panel_ids(task),{"001","1","NA"})
            for extra in (rows[0],"1 X 0 0 0 -9","X X"):
                f.write_text("\n".join(rows+[extra]))
                with self.assertRaises(ValueError):
                    d.panel_ids(task)

    def test_bad_parameters(self):
        bad = [("values","invalid_value","ignore"),("values","plan","../other.tsv"),
               ("columns","max_missing",1.1),("columns","min_samples",True),
               ("columns","min_unique",0),("columns","use_groups","false"),
               ("multi_environment","min_overlap",1),("multi_environment","review_h2",float("nan")),
               ("multi_environment","min_environments",1),("export","primary_only",False),
               ("export","export_sensitivity",1)]
        for name,key,value in bad:
            params = cfg()
            params[name][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                sections(params,"04D")

    def test_unrelated_settings(self):
        params = cfg()
        params["multi_environment"]["review_h2"]=6
        self.assertEqual(set(sections(params,"04B")),{"04A","04B"})
        with self.assertRaises(ValueError):
            sections(params,"04C")

    def test_undefined_plan_does_not_approve(self):
        cols = {"非常规表头":{"Unit":"UNKNOWN","Environment":"UNKNOWN","Year":"UNKNOWN"}}
        plan,_ = a.design(cols,None,"review")
        self.assertEqual(plan[0]["Planned_Role"],"REVIEW_ONLY")
        self.assertEqual(plan[0]["Method"],"pending")


class TemporaryStudy(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.home = self.root/"studies/New"
        self.plan = self.home/"trait_plan.tsv"
        self.project = self.root/"demo.yaml"
        self.qc = cfg()
        self.config = dict(data_root=str(self.root),study="New",phenotype_qc=self.qc)
        self.ids = ["NA","001","1","00_A",*[f"S{i}" for i in range(76)]]

    def invoke(self,target,reason=None):
        self.project.write_text(yaml.safe_dump(self.config,sort_keys=False))
        p = launch(self.project,target)
        log = p.stdout+p.stderr
        if reason:
            self.assertNotEqual(p.returncode,0,log[-1500:])
            self.assertIn(reason,log)
        else:
            self.assertEqual(p.returncode,0,log[-2200:])
        return log

    def input(self,values):
        self.home.mkdir(parents=True,exist_ok=True)
        (self.home/"study.yaml").write_text("phenotype: data.tsv\nid_column: Sample\n")
        save(self.home/"data.tsv",["Sample",*values],([s,*(v[i] for v in values.values())]
                                              for i,s in enumerate(self.ids)))
        with redirect_stdout(io.StringIO()):
            phenotype.run(self.root,"New","r1")

    def write_plan(self,fields,rows):
        save(self.plan,fields,rows)

    def only(self,method="raw"):
        self.input({"表型分数":[i+1 for i in range(80)]})
        self.write_plan("Source_Column Trait_ID Method Planned_Role",[["表型分数","Score",method,"PRIMARY"]])

    def test_observed_decimal_roundtrip(self):
        # 十进制读进 R 再格式化，偶尔会比 Python 原值差一个浮点单位。
        a = ["5.68119320249227","0.000000412345678912345","NA",*[str(i+1) for i in range(77)]]
        b = list(reversed(a))
        self.input({"A":a,"B":b})
        self.write_plan("Source_Column Trait_ID Method Planned_Role Missing_Codes",
                        [["A","One","raw","PRIMARY","NA"],["B","Two","precomputed","PRIMARY","NA"]])
        self.invoke("phenotype_qc")
        estimates = list(records(self.home/"04C_r1/estimates.tsv"))
        exported = list(records(self.home/"04D_r1/traits.tsv"))
        for name,values in (("One",a),("Two",b)):
            self.assertEqual([r["Value"] for r in estimates if r["Trait_ID"]==name],values)
            self.assertEqual([r[name] for r in exported],values)

    def test_excel_kinds_and_cell_origin(self):
        make_book(self.home)
        with redirect_stdout(io.StringIO()):
            phenotype.run(self.root,"New","r1")
        self.invoke("pheno_clean")
        changes = {r["Address"]:r for r in records(self.home/"04A_r1/changes.tsv")}
        self.assertEqual(changes["E3"]["Reason"],"EXCEL_ERROR")
        self.assertEqual(changes["E6"]["Reason"],"UNRESOLVED_TEXT")
        self.assertEqual(changes["D5"]["Reason"],"FORMULA_UNEVALUATED")
        self.assertEqual(changes["F6"]["Reason"],"BOOLEAN")
        self.assertEqual(changes["D6"]["Reason"],"ZERO_REVIEW")
        self.assertFalse((self.home/"04B_r1").exists())

    def test_bad_design(self):
        self.home.mkdir(parents=True)
        data = {k:{"Environment":"UNKNOWN","Year":"UNKNOWN","Unit":"UNKNOWN"} for k in ("x","y")}
        header="Source_Column Trait_ID Method "
        for extra,items in [
            ("Diretion",[["x","T","raw","high"]]),
            ("Min",[["x","T","raw","3"]]),
            ("Scale",[["x","T","raw","zscore"]]),
            ("Missing_Codes",[["x","T","raw","0"]]),
            ("Numerator",[["x","T","raw","y"]]),
            ("Type",[["z","Z","raw","continuous"]]),
            ("Type",[["x","T","raw","continuous"],["y","T","raw","continuous"]]),
            ("Type",[["x","T","BLUE","continuous"],["x","T","BLUE","continuous"]]),
            ("Zero_Policy",[["x","A","BLUE","keep"],["x","B","BLUP","missing"]])
        ]:
            with TemporaryDirectory() as folder:
                name=Path(folder)/"plan.tsv"
                save(name,header+extra,items)
                with self.subTest(key=extra),self.assertRaises(ValueError):
                    a.design(data,name,"keep")

    def test_unplanned_ID_does_not_shadow_manual_ID(self):
        self.home.mkdir(parents=True)
        data = {k:{"Environment":"UNKNOWN","Year":"UNKNOWN","Unit":"UNKNOWN"} for k in ("x","y")}
        self.write_plan("Source_Column Trait_ID Method",[["y","T0001","raw"]])
        plan,_ = a.design(data,self.plan,"keep")
        self.assertEqual(len(set(r["Trait_ID"] for r in plan)),2)

    def test_single_precomputed_without_groups_or_genotypes(self):
        self.only("precomputed")
        self.invoke("phenotype_qc")
        out = unique(records(self.home/"04D_r1/traits.tsv"),"Sample_ID")
        self.assertEqual(list(out),self.ids)
        self.assertEqual([row["Score"] for row in out.values()],[str(i+1) for i in range(80)])
        self.assertFalse((self.root/"panels").exists())
        status = list(records(self.home/"04D_r1/trait_status.tsv"))
        self.assertEqual(status[0]["Paired_N"],"NA")
        self.assertEqual(status[0]["Fit"],"OBSERVED")
        self.assertIn("UNIT_UNKNOWN",status[0]["Flags"])

    def test_single_environment_only(self):
        self.only()
        self.invoke("pheno_clean")
        self.invoke("pheno_assess")
        self.assertFalse((self.home/"04C_r1").exists())
        self.invoke("pheno_estimate")
        self.assertFalse((self.home/"04D_r1").exists())
        self.invoke("pheno_export")
        self.assertEqual(len(list(records(self.home/"04D_r1/traits.tsv"))),80)
        self.assertFalse((self.root/"logs/05").exists())

    def test_only_missing_or_unsupported(self):
        self.input({"x":[""]*80,"b":[i%2 for i in range(80)]})
        self.write_plan("Source_Column Trait_ID Method Planned_Role Type",
                        [["x","Empty","raw","PRIMARY","continuous"],["b","Bin","raw","PRIMARY","binary"]])
        self.invoke("phenotype_qc")
        status = list(records(self.home/"04D_r1/trait_status.tsv"))
        for r in status:
            self.assertEqual(r["Role"],"REVIEW_ONLY")
            reasons = r["Reason"].split(";")
            self.assertEqual(len(reasons),len(set(reasons)))
        self.assertIn("NO_PRIMARY",(self.home/"04D_r1/report.md").read_text())
        self.assertEqual((self.home/"04D_r1/traits.tsv").read_text().splitlines(),["Sample_ID",*self.ids])

    def test_thresholds_at_and_beyond(self):
        self.input({k:[(i%u)+1 if i<n else "" for i in range(80)]
                    for k,n,u in (("yes",60,20),("few",59,20),("coarse",60,19))})
        self.write_plan("Source_Column Trait_ID Method Planned_Role",[[k,k,"raw","PRIMARY"]
                         for k in ("yes","few","coarse")])
        self.invoke("phenotype_qc")
        rows = unique(records(self.home/"04D_r1/trait_status.tsv"),"Trait_ID")
        self.assertEqual(rows["yes"]["Role"],"PRIMARY")
        self.assertIn("MISSING",rows["few"]["Reason"])
        self.assertIn("LOW_UNIQUE",rows["coarse"]["Reason"])

    def test_protection_and_changed_settings(self):
        self.only()
        self.invoke("pheno_clean")
        self.invoke("pheno_clean","输出已经存在")
        self.qc["values"]["zero_policy"]="keep"
        self.invoke("pheno_assess","04A 参数已变化")
        self.qc["values"]["zero_policy"]="review"
        path = self.home/"04A_r1/clean.tsv"
        path.write_text(path.read_text().replace("NA\t2","NB\t2",1))
        self.invoke("pheno_assess","交接记录不符")

    def test_missing_upstream_or_plan(self):
        self.input(dict(x=range(80)))
        self.invoke("pheno_estimate","缺少")
        self.assertFalse((self.home/"04A_r1").exists())
        self.qc["values"]["plan"]="absent.tsv"
        self.invoke("pheno_clean","文件缺失")

    def test_change_plan_rejected(self):
        self.only()
        self.invoke("pheno_clean")
        self.plan.write_text(self.plan.read_text().replace("Score","Speed"))
        self.invoke("pheno_assess","交接记录不符")

    def test_do_not_combine_unknown_units(self):
        self.input({"x":range(1,81),"y":[i*i for i in range(1,81)]})
        self.write_plan("Source_Column Trait_ID Method Planned_Role Environment",
                  [["x","X","BLUE","PRIMARY","early"],["y","X","BLUE","PRIMARY","late"]])
        self.invoke("phenotype_qc")
        status = next(records(self.home/"04D_r1/trait_status.tsv"))
        self.assertIn("UNIT_UNCONFIRMED",status["Reason"])
        self.assertEqual(status["Role"],"REVIEW_ONLY")

    def test_failed_design_blocks_all_downstream(self):
        self.input({"x":range(80)})
        self.write_plan("Source_Column Trait_ID Method Planned_Role",[["typo","Bad","raw","PRIMARY"]])
        self.invoke("phenotype_qc","未登记的来源列")
        self.assertFalse((self.home/"04A_r1/inputs.tsv").exists())
        self.assertFalse(any(self.home.glob("04[BCD]_*")))

    def test_activate_design_after_template(self):
        self.input({"new column":range(1,81)})
        self.invoke("pheno_clean")
        example = list(records(self.home/"04A_r1/trait_plan.tsv"))
        self.assertEqual(example[0]["Method"],"pending")
        self.write_plan("Source_Column Trait_ID Method Planned_Role",
                        [["new column","One","raw","PRIMARY"]])
        self.invoke("pheno_assess","性状设计表已变化")
        self.config["runs"]={"04A":"new"}
        self.invoke("phenotype_qc")
        self.assertEqual(next(records(self.home/"04D_r1/traits.tsv"))["One"],"1")
        self.assertEqual(list(records(self.home/"04A_r1/trait_plan.tsv")),example)

    def test_exact_method_and_unrelated_sensitivity(self):
        self.input({"z":[float(k)+0.5 for k in range(80)],"raw":range(1,81)})
        self.write_plan("Source_Column Trait_ID Method Planned_Role",
                        [["z","Other","precomputed","SENSITIVITY"],["raw","Main","raw","PRIMARY"]])
        self.invoke("phenotype_qc")
        before = (self.home/"04D_r1/traits.tsv").read_bytes()
        self.assertEqual(next(records(self.home/"04D_r1/sensitivity.tsv"))["Other"],"0.5")
        self.config["runs"]={"04D":"alt"}
        self.qc["export"]["export_sensitivity"]=False
        self.invoke("phenotype_qc")
        self.assertEqual(before,(self.home/"04D_alt/traits.tsv").read_bytes())
        self.assertEqual(set(next(records(self.home/"04D_alt/sensitivity.tsv"))),{"Sample_ID"})
        self.assertFalse((self.home/"04C_alt").exists())

    def test_coverage_boundaries_and_duplicate_environment(self):
        self.qc["values"]["zero_policy"]="keep"
        self.input({"x":[i+1 if i<56 else "" for i in range(80)],
                    "y":[i+(i%5) if i<30 else "" for i in range(80)],
                    "z":[i+(i%5) if i<29 else "" for i in range(80)]})
        rows = []
        for key,col,env in (("accepted","y","south"),("different","z","south"),("same","y","north")):
            rows.extend([["x",key,"BLUE","PRIMARY","north","cm"],[col,key,"BLUE","PRIMARY",env,"cm"]])
        self.write_plan("Source_Column Trait_ID Method Planned_Role Environment Unit",rows)
        # 同一来源列不能同时声明两个不同地点，故意矛盾的计划应当被拒绝。
        self.invoke("pheno_clean","来源列 y 的处理规则冲突")
        self.config["runs"]={"04A":"verified"}
        self.qc["values"]["plan"]="resolved.tsv"
        save(self.home/"resolved.tsv","Source_Column Trait_ID Method Planned_Role Environment Unit",rows[:4])
        self.invoke("phenotype_qc")
        status = unique(records(self.home/"04D_r1/trait_status.tsv"),"Trait_ID")
        self.assertEqual(status["accepted"]["Role"],"PRIMARY")
        self.assertEqual(int(status["accepted"]["Valid"]),56)
        self.assertEqual(status["different"]["Role"],"REVIEW_ONLY")
        self.assertIn("LOW_OVERLAP",status["different"]["Reason"])

    def test_mismatched_and_disconnected_sources(self):
        self.input({"a":[i+1 if i<40 else "" for i in range(80)],
                    "b":[i*3 if i>=40 else "" for i in range(80)]})
        self.write_plan("Source_Column Trait_ID Method Planned_Role Environment Unit",
                         [["a","Z","BLUE","PRIMARY","A","mm"],["b","Z","BLUE","PRIMARY","B","cm"]])
        self.invoke("phenotype_qc")
        record = next(records(self.home/"04D_r1/trait_status.tsv"))
        self.assertIn("LOW_OVERLAP",record["Reason"])
        self.assertIn("UNIT_UNCONFIRMED",record["Reason"])
        self.assertEqual(record["Fit"],"NOT_FITTED")
        self.assertEqual(record["Valid"],"0")
