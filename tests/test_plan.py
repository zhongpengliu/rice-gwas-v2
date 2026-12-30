"""用短小独立的面板验证旧版交接、边界和失败保护。"""
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import io
import sys
import unittest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_inputs import make_reference, make_panel, reference, genotype, make_study
from native import launch
from common.plan import Plan
from common import files


class Handover(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.cfg = dict(data_root=str(self.root), reference="Ref", panel="Batch")
        self.ref, self.panel = self.root/"references/Ref", self.root/"panels/Batch"
        make_reference(self.ref)
        make_panel(self.panel)
        self.project = self.root/"project.yaml"
        self.project.write_text(yaml.safe_dump(self.cfg))

    def plan(self, **changes):
        p = Plan({**self.cfg, **changes})
        p.outputs("02A", "sequences.tsv")
        p.outputs("02B", "samples.tsv chromosomes.tsv")
        return p

    def previous(self):
        with patch.object(files, "RELEASE", "2.3.4"), redirect_stdout(io.StringIO()):
            reference.run(self.root,"Ref","r1")
            genotype.run(self.root,"Batch","r1","Ref@r1")

    def test_old_registration_can_feed_qc(self):
        self.previous()
        p = self.plan()
        self.assertEqual(p.needs("03A",set()),[str(self.panel/"02B_r1/inputs.tsv")])
        self.assertEqual(p.outputs("02B","samples.tsv chromosomes.tsv"),[])
        self.assertFalse((self.root/"studies").exists())

    def test_reference_must_match(self):
        self.previous()
        with self.assertRaisesRegex(ValueError,"02A"):
            self.plan(runs={"02A":"different"}).needs("03A",set())

    def test_incomplete_output_is_not_reused(self):
        (self.panel/"02B_r1").mkdir()
        with self.assertRaisesRegex(ValueError,"不能复用"):
            self.plan().table("02B",build=True)

    def test_registered_file_changed(self):
        self.previous()
        with (self.panel/"02B_r1/samples.tsv").open("a") as f:
            f.write("bogus\n")
        with self.assertRaisesRegex(ValueError,"大小"):
            self.plan().needs("03A",set())

    def test_explicit_module_boundary(self):
        p = self.plan()
        with self.assertRaisesRegex(ValueError,"02B"):
            p.needs("03A",{"genotype_qc"})
        self.assertEqual(p.needs("03A",{"inputs","genotype_qc"}),[str(self.panel/"02B_r1/inputs.tsv")])
        with self.assertRaisesRegex(ValueError,"03C"):
            p.needs("03D",{"qc_sites"})
        self.assertEqual(p.needs("03D",{"genotype_qc"}),[str(self.panel/"03C_r1/inputs.tsv")])

    def test_only_selected_runs_change(self):
        p = self.plan(runs={"03D":"new","03E":"new"})
        self.assertEqual(p.folder("03C"),self.panel/"03C_r1")
        self.assertEqual(p.folder("03E"),self.panel/"03E_new")

    def test_unknown_step_bad_id_and_unknown_option(self):
        for change in [dict(runs={"XX":"r1"}),dict(run="../bad"),dict(panel=""),dict(threads=8),
                       dict(data_root=None),dict(evidence="../move.tsv")]:
            with self.subTest(change=change),self.assertRaises(ValueError):
                self.plan(**change)

    def test_reserved_directory_rejects_other_path_and_existing_content(self):
        target = self.panel/"02B_r1"
        target.mkdir()
        with self.assertRaises(FileExistsError):
            files.fresh(target,self.ref)
        (target/"partial").write_text("keep\n")
        with self.assertRaises(FileExistsError):
            files.fresh(target,target)
        self.assertEqual((target/"partial").read_text(),"keep\n")

    def test_force_cannot_overwrite_partial_batch(self):
        target = self.ref/"02A_r1"
        target.mkdir()
        (target/"sequences.tsv").write_text("original\n")
        result = launch(self.project,"input_reference","--force")
        self.assertNotEqual(result.returncode,0)
        self.assertIn("输出已经存在",result.stdout+result.stderr)
        self.assertEqual((target/"sequences.tsv").read_text(),"original\n")

    def test_trait_only_project(self):
        study = self.root/"studies/New"
        make_study(study)
        self.project.write_text(yaml.safe_dump(dict(data_root=str(self.root),study="New")))
        result = launch(self.project,"input_traits")
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertTrue((study/"02C_r1/inputs.tsv").is_file())
        self.assertFalse((self.ref/"02A_r1").exists())
        self.assertFalse((study/"02D_r1").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
