"""05 单元测试和临时面板交接测试。仅使用模拟输入，不读取正式项目。"""
from contextlib import redirect_stdout
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import gzip
import io
import shutil
import sys
import unittest

import numpy as np
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests"),str(BASE/"05_population_structure/scripts")]
from common import files
from common.population import population_sections, fam_ids
from common.settings import load_yaml
from native import launch
from test_project import preview
from test_export import synthetic, OWNER, select, sites, export, EXAMPLE
a,b,c,d,e = [import_module(name) for name in ("05A_prune","05B_pca","05C_kinship","05D_ancestry","05E_ld_decay")]
ALL = ("05A","05B","05C","05D","05E")


def settings():
    return load_yaml(EXAMPLE)["population_structure"]


class Rules(unittest.TestCase):
    def test_default(self):
        self.assertEqual(list(population_sections(settings(),ALL)),list(ALL[:3]))

    def test_both_options(self):
        cfg = settings()
        cfg["ancestry"]["enabled"] = cfg["ld_decay"]["enabled"] = True
        self.assertEqual(list(population_sections(cfg,ALL)),list(ALL))

    def test_optional_single_target(self):
        self.assertEqual(set(population_sections(settings(),["05D"])),{"05A","05D"})
        self.assertEqual(set(population_sections(settings(),["05E"])),{"05E"})

    def test_cache_independent_of_switch(self):
        cfg = settings()
        selected = population_sections(cfg,["05D"])
        cfg["ancestry"]["enabled"]=True
        self.assertEqual(selected,population_sections(cfg,["05D"]))

    def test_bad_parameters(self):
        for step,key,field,value in [
            ("05A","pruning","window",1),("05A","pruning","step",51),
            ("05A","pruning","r2",1.1),("05B","pca","components",False),
            ("05C","kinship","markers","pruned"),("05C","kinship","method","unexpected"),
            ("05D","ancestry","seeds",[]),("05D","ancestry","seeds",[4,4]),
            ("05D","ancestry","cv",1),("05D","ancestry","k_min",13),
            ("05D","ancestry","min_ancestry",float("nan")),("05D","ancestry","enabled",1),
            ("05E","ld_decay","bin_kb",501),("05E","ld_decay","max_distance_kb",0),
            ("05E","ld_decay","by_group","true"),("05E","ld_decay","min_maf",.6),
            ("05E","ld_decay","typo",1)]:
            cfg = settings()
            cfg[key][field] = value
            with self.subTest(key=key,field=field),self.assertRaises(ValueError):
                population_sections(cfg,[step])

    def test_step_isolation(self):
        cfg = settings()
        cfg["pruning"]["step"]=100
        self.assertEqual(list(population_sections(cfg,["05C"])),["05C"])
        with self.assertRaises(ValueError):
            population_sections(cfg,["05B"])

    def test_fam_literal_ids(self):
        with TemporaryDirectory() as folder:
            f = Path(folder)/"ids.fam"
            lines = "".join(f"{s} {s} 0 0 0 -9\n" for s in ("NA","001","1"))
            f.write_text(lines)
            self.assertEqual(fam_ids(f),["NA","001","1"])
            for suffix in ("NA NA 0 0 0 -9\n","Q R 0 0 0 -9\n","A A 0 0 0 21\n"):
                f.write_text(lines+suffix)
                with self.assertRaises(ValueError):
                    fam_ids(f)

    def test_duplicate_marker_ids(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"prune.in"
            path.write_text("A\nA\n")
            with self.assertRaises(ValueError):
                a.marker_ids(path)

    def test_bed_padding_and_actual_mismatch(self):
        with TemporaryDirectory() as folder:
            src,dst = [Path(folder)/f for f in ("raw","pruned")]
            for prefix in (src,dst):
                prefix.with_suffix(".fam").write_text("x x 0 0 0 -9\ny y 0 0 0 -9\n")
                prefix.with_suffix(".bim").write_text("1 m 0 1 T A\n")
                prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x03")
            def check():
                return a.check_subset(src,dst,{"m"},set(),["x","y"],{"1":dict(SNPs=1,Name="chr")})
            dst.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\xf3")
            self.assertEqual(check()[0][-2:],[1,0])
            dst.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\xf2")
            with self.assertRaisesRegex(ValueError,"改变分型"):
                check()

    def test_pca_zero_eigenvalue_and_id(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)/"z"
            p.with_suffix(".eigenval").write_text("1\n0\n")
            f = p.with_suffix(".eigenvec")
            f.write_text("A A .707107 0\nB B -.707107 0\nC C 0 1\n")
            self.assertEqual(b.read_pcs(p,list("ABC"),2)[1].shape,(3,1))
            with self.assertRaises(ValueError):
                b.read_pcs(p,list("BAC"),2)
            f.write_text("A A 0.57735 0\nB B 0.57735 0\nC C 0.57735 0\n")
            with self.assertRaisesRegex(ValueError,"满秩"):
                b.read_pcs(p,list("ABC"),2)

    def test_kinship_semidefinite(self):
        k = np.eye(4)-np.ones((4,4))/4
        self.assertLess(max(c.validate(k,4)),1e-12)

    def test_kinship_failure_modes(self):
        for k in (np.eye(3),np.full((2,2),np.nan),np.eye(2),np.zeros((2,2)),np.array([[1,-1],[-.5,1]])):
            with self.assertRaises(ValueError):
                c.validate(k,2)
        # 行和为零且对角线为正，仍有负特征值。
        k = np.array([[1,2,-3],[2,1,-3],[-3,-3,6]])
        with self.assertRaisesRegex(ValueError,"半正定"):
            c.validate(k,3)

    def test_gemma_counts(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"log"
            path.write_text("number of analyzed individuals = 12\nnumber of analyzed SNPs/var = 36\n")
            c.verify_log(path,12,36)
            for n,m in [(11,36),(12,37)]:
                with self.assertRaises(ValueError):
                    c.verify_log(path,n,m)

    def test_label_switch(self):
        q = np.array([[1.,0.,0.],[0.,.3,.7],[.2,.8,0.]])
        error,order = d.match_components(q,q[:,[2,0,1]])
        self.assertEqual(order,"2,3,1")
        self.assertEqual(error,0.)

    def test_cv_incomplete_search_and_tie(self):
        def ok(k):
            return dict(Status="OK",Seed=13,Q=np.eye(5,k),CV=.5)
        fits = {1:[ok(1),dict(Status="NOT_CONVERGED")],2:[ok(2)],3:[ok(3)]}
        self.assertEqual(d.summarize(fits),(2,{2:.5,3:.5}))
        self.assertEqual(d.summarize({1:[dict(Status="INVALID_CV")]}),(None,{}))

    def test_ancestry_labels(self):
        self.assertEqual(d.group(np.array([1.]),.6),"K1")
        self.assertEqual(d.group(np.array([.5,.5]),.5),"MIXED")
        self.assertEqual(d.group(np.array([.59,.41]),.6),"MIXED")
        self.assertEqual(d.group(np.array([.4,.6]),.6),"Q2")

    def test_convergence_and_proportions(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            log = root/"run.log"
            log.write_text("Failed to converge\n")
            self.assertEqual(d.fit_result(root,2,3,2)[0],"NOT_CONVERGED")
            log.write_text("Converged in 1 iterations\nCV error (K=2): nan\n")
            self.assertEqual(d.fit_result(root,2,3,2)[0],"INVALID_CV")
            log.write_text("Converged in 1 iterations\nCV error (K=2): 0.5\n")
            (root/"pruned.2.P").write_text("0 1\n.4 .2\n1 0\n")
            for matrix in ("0 0\n0 1\n",".1 1\n0 1\n","1 0\n","1 0\nNaN 1\n"):
                (root/"pruned.2.Q").write_text(matrix)
                with self.assertRaises(ValueError):
                    d.fit_result(root,2,3,2)

    def test_group_handling(self):
        task = SimpleNamespace(cfg={"by_group":True},ids=list("abcd"),groups=["A","B","","A"])
        self.assertEqual(e.groups(task)[1:],[("GROUP","A",["a","d"]),("GROUP","B",["b"])])
        task.groups = [""]*4
        self.assertEqual(len(e.groups(task)),1)

    def test_ld_weighting_and_endpoints(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"data.gz"
            with gzip.open(path,"wt") as f:
                print("#Dist Mean_r^2 Mean_D' Sum_r^2 Sum_D' NumberPairs",file=f)
                print("1 1 NA 1 NA 1\n1000 0 NA 0 NA 9\n1001 0.5 NA 1 NA 2",file=f)
            bins = e.defaultdict(lambda:[0,0])
            e.aggregate(bins,e.read_bins(path,2000,1000))
            self.assertEqual(dict(bins),{0:[1.,10],1:[1.,2]})
            with self.assertRaises(ValueError):
                list(e.read_bins(path,1000,1000))

    def test_ld_no_extrapolation(self):
        for points,answer in [([],"NO_PAIRS"),([(0,.1)],"BELOW_AT_START"),([(0,1)],"NOT_REACHED"),
                              ([(0,.5),(3,.1)],"GAP_AT_CROSSING"),([(0,.3),(1,.2)],"CROSSED")]:
            self.assertEqual(e.crossing(points,.2)[0],answer)


class Integration(unittest.TestCase):
    """每个用例都使用一次性的副本。实际调用 01、Snakemake 及各步程序。"""
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.template = Path(tmp.name).resolve()
        with redirect_stdout(io.StringIO()):
            synthetic(cls.template)
            with patch.object(files,"RELEASE","2.3.2"):
                select.run(cls.template,OWNER,"choice","assessed",config=EXAMPLE)
                sites.run(cls.template,OWNER,"filtered","choice",jobs=2,config=EXAMPLE)
                export.run(cls.template,OWNER,"panel","filtered")

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()/"data"
        shutil.copytree(self.template,self.root)
        self.panel = self.root/"panels"/OWNER
        self.project = self.root/"sim.yaml"
        self.config = dict(data_root=str(self.root),reference="Ref",panel=OWNER,
            runs={"02A":"ref5","02B":"raw3","03A":"masked","03B":"assessed",
                  "03C":"choice","03D":"filtered","03E":"panel"},
            population_structure=settings())
        self.pop = self.config["population_structure"]
        self.pop["pca"]["components"] = 3

    def invoke(self,target,reason=None,dry=False):
        self.project.write_text(yaml.safe_dump(self.config,sort_keys=False))
        if dry:
            status,log = preview(self.project,target)
        else:
            result = launch(self.project,target)
            status,log = result.returncode,result.stdout+result.stderr
        if reason:
            self.assertNotEqual(status,0,log[-850:])
            self.assertIn(reason,log)
        else:
            self.assertEqual(status,0,log[-2000:])
        return log

    def test_core_preview_isolated(self):
        log = self.invoke("population_structure",dry=True)
        for script in ("05A_prune.py","05B_pca.py","05C_kinship.py"):
            self.assertIn(script,log)
        for script in ("05D_ancestry.py","05E_ld_decay.py","03E_export.py","04D_export.py"):
            self.assertNotIn(script,log)
        self.assertFalse(list(self.panel.glob("05*")))

    def test_optional_preview(self):
        self.pop["ancestry"]["enabled"] = True
        self.pop["ld_decay"]["enabled"] = True
        log = self.invoke("population_structure",dry=True)
        for script in ("05D_ancestry.py","05E_ld_decay.py"):
            self.assertIn(script,log)
        self.assertFalse(list(self.panel.glob("05*")))

    def test_one_step_no_backfill(self):
        for goal in ("pop_pca","pop_ancestry"):
            self.invoke(goal,"缺少",dry=True)
        self.assertFalse(list(self.panel.glob("05*")))
        self.assertIn("05C_kinship.py",self.invoke("pop_kinship",dry=True))
        self.assertIn("05E_ld_decay.py",self.invoke("pop_ld",dry=True))

    def test_no_export_or_substitution(self):
        self.config["runs"]["03E"]="other"
        self.invoke("population_structure","缺少",dry=True)
        self.assertFalse((self.panel/"03E_other").exists())

    def test_different_bed_same_size(self):
        path = self.panel/"03E_panel/panel.bed"
        before = path.read_bytes()
        path.write_bytes(before[:-1]+bytes([before[-1]^3]))
        self.invoke("pop_prune","面板内容与交接记录不符")
        self.assertFalse((self.panel/"05A_r1/inputs.tsv").exists())

    def test_single_and_modified_settings(self):
        self.invoke("pop_prune")
        folder = self.panel/"05A_r1"
        files.receive(self.root,folder,OWNER)
        self.assertFalse((self.panel/"05B_r1").exists())
        self.assertFalse((self.panel/"05C_r1").exists())
        self.invoke("pop_prune","输出已经存在",dry=True)
        self.pop["pruning"]["r2"] = .3
        self.invoke("pop_pca","05A 参数已变化",dry=True)
        self.invoke("pop_kinship",dry=True)

    def test_same_sized_substituted_kinship(self):
        self.invoke("pop_kinship")
        path = self.panel/"05C_r1/kinship.tsv"
        raw = path.read_bytes()
        path.write_bytes(b"9"+raw[1:])
        self.invoke("population_structure","交接记录不符",dry=True)
        self.assertFalse((self.panel/"05A_r1").exists())

    def test_completed_and_partial(self):
        self.invoke("population_structure")
        for step in ALL[:3]:
            files.receive(self.root,self.panel/(step+"_r1"),OWNER)
        self.assertFalse((self.panel/"05D_r1").exists())
        self.assertFalse((self.panel/"05E_r1").exists())
        self.assertFalse((self.root/"studies").exists())
        self.invoke("population_structure")
        self.config["runs"]["05B"]="partial"
        (self.panel/"05B_partial").mkdir()
        self.invoke("population_structure","不能复用",dry=True)


if __name__=="__main__":
    unittest.main()
