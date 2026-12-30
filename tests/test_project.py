"""模拟项目的参数传递、资源计算、旧批次复用。只做临时目录预览，不提交 Slurm。"""
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import json
import shlex
import sys
import unittest

import yaml

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE), str(BASE/"tests"), str(BASE/"03_genotype_qc/scripts")]
import policy
from native import run_snakemake
from common.settings import load_yaml
from test_inputs import make_reference, make_panel, make_study
from test_export import synthetic, OWNER, select, sites


def preview(project, *targets, profile=BASE/"profiles/default"):
    p = run_snakemake(project, *targets, "-n", "-p", "--snakefile", BASE/"Snakefile",
                      "--configfile", project, "--workflow-profile", profile)
    return p.returncode, p.stdout+p.stderr


def profile_for(folder, jobs, cores):
    profile = yaml.safe_load((BASE/"profiles/default/config.yaml").read_text())
    profile["__variables__"]["parallel_jobs"] = jobs
    profile["__variables__"]["threads"]["qc_sites"] = cores
    (folder/"config.yaml").write_text(yaml.safe_dump(profile, sort_keys=False))


def arguments(log, script):
    line = next(s for s in log.splitlines() if "/"+script+".py " in s)
    return shlex.split(line)


class ProjectConfig(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.project = self.root/"custom.yaml"
        self.cfg = load_yaml(EXAMPLE)
        self.cfg.update(data_root=str(self.root), reference="OtherRef", panel="Other", study="New")
        self.qc = self.cfg["genotype_qc"]
        make_reference(self.root/"references/OtherRef")
        make_panel(self.root/"panels/Other")
        make_study(self.root/"studies/New")

    def save(self):
        self.project.write_text(yaml.safe_dump(self.cfg, sort_keys=False))

    def test_independent_config_and_no_dry_run_output(self):
        self.qc["calls"]["min_dp"] = 5
        self.qc["sites"]["min_maf"] = 0.03
        self.cfg["runs"] = {"03D":"alt", "03E":"alt"}
        self.save()
        status, log = preview(self.project,"inputs","genotype_qc")
        self.assertEqual(status,0,log)
        for step, script in zip(("03A","03B","03C","03D"),
                                ("03A_calls","03B_samples","03C_select","03D_sites"),strict=True):
            args = arguments(log,script)
            self.assertEqual(json.loads(args[args.index("--settings")+1]), policy.section(self.qc,step))
        self.assertNotIn("--settings",arguments(log,"03E_export"))
        self.assertIn("Other/03D_alt",log)
        self.assertNotIn("rice946",log)
        self.assertFalse((self.root/"logs").exists())
        self.assertFalse(list(self.root.glob("*/*/0[23]*")))

    def test_profile_drives_preview(self):
        self.save()
        profile = self.root/"profile"
        profile.mkdir()
        for jobs, cores in [(1,6),(3,31)]:
            with self.subTest(jobs=jobs,cores=cores):
                profile_for(profile,jobs,cores)
                status, log = preview(self.project,"inputs","genotype_qc",profile=profile)
                self.assertEqual(status,0,log)
                args = arguments(log,"03D_sites")
                self.assertEqual(int(args[args.index("--jobs")+1]),cores//2)
                self.assertIn(f"{cores} 核",log)

    def test_site_task_needs_two_cores(self):
        self.save()
        profile = self.root/"profile"
        profile.mkdir()
        profile_for(profile,2,1)
        status, log = preview(self.project,"inputs","genotype_qc",profile=profile)
        self.assertNotEqual(status,0,log)
        self.assertIn("03D 至少需要两个核",log)

    def test_invalid_cutoffs_rejected_during_preview(self):
        self.qc["sites"]["min_maf"] = 0.51
        self.save()
        status, log = preview(self.project,"inputs","genotype_qc")
        self.assertNotEqual(status,0,log)
        self.assertIn("min_maf",log)

    def test_unrelated_step_is_independent(self):
        self.qc["sites"]["min_maf"] = 0.8
        self.save()
        status, log = preview(self.project,"inputs")
        self.assertEqual(status,0,log)
        self.assertNotIn("03D_sites.py",log)
        self.assertEqual(set(policy.project_sections(self.qc,"03A")),{"03A"})

    def test_missing_and_unknown_parameters(self):
        for change in [{"min_dp":False},{"min_dp":-1},{"min_dpp":4}]:
            qc = {**self.qc, "calls": {**self.qc["calls"], **change}}
            with self.subTest(change=change),self.assertRaises(ValueError):
                policy.project_sections(qc,"03A")
        del self.qc["calls"]["min_gq"]
        with self.assertRaisesRegex(ValueError,"min_gq"):
            policy.project_sections(self.qc,"03A")

    def test_no_inheritance_from_other_project(self):
        del self.cfg["genotype_qc"]
        self.save()
        status, log = preview(self.project,"inputs")
        self.assertEqual(status,0,log)
        status, log = preview(self.project,"genotype_qc")
        self.assertNotEqual(status,0,log)
        self.assertIn("填写 genotype_qc",log)

    def test_repeated_key(self):
        self.save()
        with self.project.open("a") as stream:
            stream.write("\nrun: wrong\n")
        status, log = preview(self.project,"inputs")
        self.assertNotEqual(status,0,log)
        self.assertIn("重复",log)

    def test_invalid_section_types(self):
        for change in [{"samples":None},{"population_type":"triploid"},{"call":{}},
                       {"sites":dict(self.qc["sites"],population_type="selfing_diploid")}]:
            with self.subTest(change=change),self.assertRaises(ValueError):
                policy.project_sections({**self.qc,**change})


class Reuse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name).resolve()
        with redirect_stdout(io.StringIO()):
            synthetic(cls.root)
            select.run(cls.root,OWNER,"choice","assessed",config=EXAMPLE)
            sites.run(cls.root,OWNER,"filtered","choice",jobs=1,config=EXAMPLE)

    def setUp(self):
        self.project = self.root/"simulated.yaml"
        self.qc = load_yaml(self.root/"source.yaml")
        self.cfg = dict(data_root=str(self.root),reference="Ref",panel=OWNER,genotype_qc=self.qc,
                        runs={"02A":"ref5","02B":"raw3","03A":"masked","03B":"assessed",
                              "03C":"choice","03D":"filtered","03E":"new"})

    def check_export(self, reason=None):
        self.project.write_text(yaml.safe_dump(self.cfg))
        status, log = preview(self.project,"qc_export")
        if reason:
            self.assertNotEqual(status,0,log)
            self.assertIn(reason,log)
        else:
            self.assertEqual(status,0,log)
            self.assertIn("03E_export.py",log)
            self.assertNotIn("03D_sites.py",log)
        self.assertFalse((self.root/f"panels/{OWNER}/03E_new").exists())

    def test_known_parameters(self):
        self.check_export()

    def test_changed_call_filter(self):
        self.qc["calls"]["min_dp"] = 4
        self.check_export("03A 参数已变化")

    def test_changed_selection(self):
        self.qc["selection"]["quality"]["review_action"] = "hold"
        self.check_export("03C 参数已变化")

    def test_changed_evidence(self):
        self.cfg["evidence"] = "manual.tsv"
        self.check_export("03C 人工证据已变化")

    def test_changed_sites(self):
        self.qc["sites"]["max_missing"] = 0.15
        self.check_export("03D 参数已变化")
