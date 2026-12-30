"""M1 的编译、可选面板与调度边界。全用临时目录，模拟缺件时不触碰 01。"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import subprocess
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"03_genotype_qc/scripts"),str(BASE/"05_population_structure/scripts")]
from common.plan import Plan, TARGETS
from common.population import SECTIONS, population_sections
from common.settings import load_yaml
from common.pruning import marker_ids
from derived import count_meff, run, thin
calls = import_module("03A_calls")


class M1(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.config = load_yaml(BASE/"tests/project.example")["population_structure"]

    def test_compiler_and_headers(self):
        with patch.object(calls,"ENVS",self.root), patch.object(calls,"GENO",self.root/"genotype"):
            with self.assertRaisesRegex(ValueError, "gapit.*GCC"):
                calls.build_worker(self.root/"mask")
            cc = self.root/"gapit/bin/x86_64-conda-linux-gnu-gcc"
            cc.parent.mkdir(parents=True)
            cc.touch(mode=0o700)
            for name in ["include/htslib/vcf.h","include/htslib/tbx.h","lib/libhts.so"]:
                with self.assertRaisesRegex(ValueError, "genotype.*"+name):
                    calls.build_worker(self.root/"mask")
                f = calls.GENO / name
                f.parent.mkdir(exist_ok=True,parents=True)
                f.touch()
            with patch.object(subprocess, "run", side_effect=subprocess.CalledProcessError(1,[cc])):
                with self.assertRaisesRegex(ValueError,"链接失败.*gapit.*genotype"):
                    calls.build_worker(self.root/"mask")
        self.assertFalse((self.root/"mask").exists())

    def test_only_core_is_default(self):
        c = self.config
        self.assertEqual(list(population_sections(c,tuple(SECTIONS))),["05A","05B","05C"])
        for code in ("05F","05G","05H","05I","05J"):
            self.assertEqual(list(population_sections(c,[code])),[code])
            c[SECTIONS[code]]["enabled"] = True
            self.assertEqual(list(population_sections(c,tuple(SECTIONS))),["05A","05B","05C",code])
            c[SECTIONS[code]]["enabled"] = False

    def test_missing_parent_never_creates_outputs(self):
        plan = Plan(dict(data_root=str(self.root),panel="new",reference="ref"))
        for code in ("02E","05F","05G","05H","05I","05J"):
            parent = "02A" if code=="02E" else "03E"
            for targets in ({TARGETS[code]}, {"inputs" if code=="02E" else "population_structure"}):
                if code=="02E" and "inputs" in targets:
                    continue
                with self.assertRaisesRegex(ValueError, "snakemake "+TARGETS[parent]):
                    plan.needs(code,targets)
        self.assertEqual(list(self.root.iterdir()),[])

    def test_invalid_limits(self):
        cfg=self.config
        for field,value in (("r2",0),("step",101),("max_snps",30001),("seed",True),("enabled","no")):
            bad={**cfg, "sparse_panel":{field:value}}
            with self.assertRaises(ValueError):
                population_sections(bad,["05G"])

    def test_meff_empty_drop_and_duplicate(self):
        p = self.root/"source.bim"
        p.write_text("1 A 0 1 G C\n3 B 0 2 C A\n")
        self.assertEqual(count_meff(p,{"A","B"},set(),2),2)
        self.assertEqual(count_meff(p,{"A"},{"B"},2),1)
        for keep,drop in [({"A"},{"A"}),(set(),{"A","B"}),({"C"},{"A"})]:
            with self.assertRaises(ValueError):
                count_meff(p,keep,drop,2)
        p.write_text("1 A 0 1 G C\n3 A 0 2 C A\n")
        with self.assertRaises(ValueError):
            count_meff(p,{"A","B"},set(),2)

    def test_sampling_only_above_cap(self):
        def sample(src,opts,tmp,label,env):
            self.assertEqual(opts[2:],["--thin-count",2,"--seed",71,"--make-just-bim"])
            self.assertEqual(env,"genotype")
            (tmp/"thin.bim").write_text("1 A 0 1 G T\n2 B 0 7 C A\n")
        task = SimpleNamespace(cfg=dict(max_snps=2,seed=71),plink=sample)
        for keep in ({"A"},{"A","B"}):
            self.assertEqual(thin(task,None,self.root,keep,set()),self.root/"ld.prune.in")
        keep,drop = set("ABC"),{"E"}
        result=thin(task,None,self.root,keep,drop)
        self.assertEqual(marker_ids(result),keep)
        self.assertEqual(drop,{"C","E"})

    def test_failed_pruning_never_publishes(self):
        def failure(src,opts,tmp,label,env):
            (tmp/"ld.prune.in").write_text("A\n")
            raise RuntimeError("模拟 PLINK 失败")
        for step in ("05F","05G","05H"):
            task=SimpleNamespace(prefix=lambda:(None,2),cfg=self.config[SECTIONS[step]],
                                 out=self.root, plink=failure)
            with self.assertRaisesRegex(RuntimeError,"PLINK"):
                run(task,step)
            self.assertEqual(list(self.root.iterdir()),[])


if __name__=="__main__":
    unittest.main(verbosity=2)
