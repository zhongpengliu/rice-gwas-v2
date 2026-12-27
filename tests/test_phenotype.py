"""04 的诊断只基于本批字典和测量。验收不需要 03 的结果。"""
from importlib import import_module
import tempfile
import unittest
from unittest.mock import patch
from .fixtures import Path,SRC,example,call,intake,records,config,yaml,np

mod="04_phenotype_qc"
est=import_module(mod+".02_traits")
read_value=import_module(mod+".01_observations").parse


def traits(root,*extras):
    call(mod,"01",root,"measure","r1","--inputs-run","r1",*extras)
    call(mod,"02",root,"measure","r1","--observation-run","r1")
    return root/"studies/measure"/mod/"04B_r1"


def status(b):
    return {row["Trait_ID"]:row for row in records(b/"trait_status.tsv")}


def update(path,fn):
    rows=[r.split("\t") for r in path.read_text().splitlines()]
    path.write_text("".join("\t".join(r)+"\n" for r in fn(rows)))


class TestPhenotypes(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.s=self.root/"studies/measure/02_inputs"
        self.ph=self.s/"raw/measure.tsv"
        self.cfg=yaml.safe_load((SRC/"config/phenotype.yaml").read_text())

    def test_blup_and_role(self):
        ids,truth=example(self.root,n=83,k=3,m=120,fmt="xlsx")
        intake(self.root)
        b=traits(self.root)
        matrix=list(records(b/"traits.tsv"))
        roles=status(b)
        self.assertEqual([r["Sample_ID"] for r in matrix],ids)
        self.assertEqual(list(matrix[0]),["Sample_ID","H","Size","L"])
        self.assertEqual(matrix[-1]["Size"],"NA")
        self.assertEqual(roles["Size"]["Fit"],"OK")
        self.assertTrue(.5<float(roles["Size"]["H2"])<=1)
        self.assertGreater(np.corrcoef([float(r["Size"]) for r in matrix[:-1]],truth[60][:-1])[0,1],.8)
        self.assertEqual(roles["L"]["Report_Role"],"SENSITIVITY")
        self.assertEqual(roles["H"]["H2"],"NA")
        self.assertEqual(roles["R"]["Report_Role"],"REVIEW_ONLY")
        self.assertIn("FORMULA_UNEVALUATED",roles["R"]["Reasons"])
        self.assertFalse((self.root/"panels/lines/03_genotype_qc").exists())

    def test_fixed_standardized(self):
        example(self.root,n=71,k=2,m=84)
        def adjust(rows):
            for row in rows[1:]:
                if row[1]=="Size":
                    row[8]="ZSCORE"
            return rows
        update(self.s/"traits.tsv",adjust)
        self.cfg["multi_environment"]["environment"]="fixed"
        config(self.root/"fixed.yaml",self.cfg)
        intake(self.root)
        b=traits(self.root,"--config",str(self.root/"fixed.yaml"))
        fit=status(b)["Size"]
        self.assertEqual([fit[k] for k in ("Unit","Fit","VSite")],["SD","OK","NA"])
        estimates=[float(r["Size"]) for r in records(b/"traits.tsv") if r["Size"]!="NA"]
        self.assertAlmostEqual(np.mean(estimates),0.,places=8)

    def test_problematic_cells(self):
        example(self.root,n=77,m=37)
        def alter(rows):
            for j in range(1,9):
                rows[j][1]=str(100+j)
            for row in rows[1:-1]:
                row[3]=str(float(row[2])+30)
            rows[2][3]=str(1/float(rows[2][2]))
            rows[15][1]=rows[15][2]="1000000"
            rows[17][1]="3NA4"
            return rows
        update(self.ph,alter)
        original=self.ph.read_bytes()
        intake(self.root)
        b=traits(self.root)
        q=status(b)
        self.assertIn("SERIAL_RUN",q["H"]["Reasons"])
        self.assertIn("ADJACENT_EXTREMES",q["H"]["Reasons"])
        self.assertIn("UNKNOWN_TEXT",q["H"]["Reasons"])
        self.assertIn("DUPLICATE_OR_OFFSET",q["Size"]["Reasons"])
        self.assertIn("POSSIBLE_RECIPROCAL",q["Size"]["Reasons"])
        self.assertEqual(list(next(records(b/"traits.tsv"))),["Sample_ID","L"])
        self.assertEqual(original,self.ph.read_bytes())

    def test_only_single(self):
        example(self.root,n=53,k=2,m=53,groups=0)
        update(self.ph,lambda rows:[r[:2] for r in rows])
        update(self.s/"traits.tsv",lambda rows:rows[:2])
        p=self.s.parent/"study.yaml"
        params=yaml.safe_load(p.read_text())
        params["multi_min_observed"]=None
        config(p,params)
        self.cfg["ranges"]={"Height":dict(min=-10,max=100,unit="cm",action="MISSING",source="test")}
        config(self.root/"p.yaml",self.cfg)
        intake(self.root)
        b=traits(self.root,"--config",str(self.root/"p.yaml"))
        self.assertEqual(status(b)["H"]["Report_Role"],"PRIMARY")
        self.assertEqual(next(records(b.parent/"04A_r1/columns.tsv"))["Group_R2"],"NA")
        self.assertFalse(any(b.glob("fit_*")))

    def test_no_environment_variance(self):
        example(self.root,n=65,k=2,m=83)
        def boundary(rows):
            u=np.random.default_rng(408).normal(size=64)
            alt=u+np.linspace(-.5,.5,64)
            for row,a,b in zip(rows[1:-1],u,alt,strict=True):
                row[2]=str(a)
                row[3]=str(b)
            return rows
        update(self.ph,boundary)
        intake(self.root)
        b=traits(self.root)
        self.assertIn(status(b)["Size"]["Fit"],{"SINGULAR","NONCONVERGED"})
        self.assertNotIn("Size",next(records(b/"traits.tsv")))
        self.assertIn("H",next(records(b/"traits.tsv")))

    def test_ratio_and_no_eligible(self):
        example(self.root,n=63,m=43)
        self.cfg["ratios"]=[dict(numerator="Height",denominator="SizeA",ratio="SizeB",tolerance=.01,source="test")]
        self.cfg["ranges"]={"Legacy":dict(min=1000,max=None,unit="cm",action="REVIEW",source="test")}
        config(self.root/"p.yaml",self.cfg)
        intake(self.root)
        b=traits(self.root,"--config",str(self.root/"p.yaml"))
        self.assertIn("RATIO_MISMATCH",status(b)["H"]["Reasons"])
        self.assertIn("RANGE_REVIEW",status(b)["L"]["Reasons"])
        self.assertEqual(list(next(records(b/"traits.tsv"))),["Sample_ID"])

    def test_full_precision_and_missing_diagnostics(self):
        r=self.cfg["single_environment"]
        row={"Missing":".25","Distinct":"20","Group_R2":".15"}
        self.assertEqual(est.single(row,r),[])
        self.assertEqual(est.single(dict(row,Missing=".250001",Group_R2=".150001"),r),["MISSING","GROUP_R2"])
        self.assertEqual(read_value("0","ZERO_KEEP",None)[0],0.)
        self.assertTrue(np.isnan(read_value("0","ZERO_MISSING",None)[0]))
        self.assertTrue(read_value("1e-999","",None)[2])
        for i,diag in enumerate(["","NA\tNA\tNA\tNA","OK\tNA\tNA\t1","NONCONVERGED\t1\t2\t3"]):
            def output(_,cmd,folder,log):
                if diag:
                    (folder/"diagnosis.tsv").write_text("State\tVG\tVE\tVSite\n"+diag+"\n")
            reasons=[]
            with patch.object(est,"tool",output):
                self.assertIsNone(est.blup(self.root/str(i),np.ones((4,2)),self.cfg["multi_environment"],
                                           np.array([2]*4),{},reasons))
            self.assertTrue(reasons)
