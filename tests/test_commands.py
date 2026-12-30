"""模拟输入的四个独立入口及完整模块复用。该文件也可直接运行。"""
from pathlib import Path
import csv
import sys
import unittest
from tempfile import TemporaryDirectory
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from native import launch
from test_inputs import make_reference, make_panel, make_book


class InputCommands(unittest.TestCase):
    def test_reference_panel_traits_and_match(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            ref, panel, study = root/"references/Demo", root/"panels/Set", root/"studies/Sheet"
            make_reference(ref)
            make_panel(panel, ids=["1","001","S01"], binary=True, extra=True)
            make_book(study)
            config = dict(data_root=str(root), reference="Demo", panel="Set", study="Sheet",
                          run="r1", runs={"02A":"v8","02B":"x","02C":"measure2","02D":"z"})
            project = root/"project.yaml"

            def invoke(name, reject=None):
                project.write_text(yaml.safe_dump(config))
                result = launch(project, name)
                log = result.stdout + result.stderr
                if reject:
                    self.assertNotEqual(result.returncode, 0, log)
                    self.assertIn(reject, log)
                else:
                    self.assertEqual(result.returncode, 0, log)

            invoke("input_match","缺少")
            invoke("input_reference")
            self.assertFalse(list(panel.glob("02*")))
            invoke("input_panel")
            self.assertFalse(list(study.glob("02*")))
            invoke("input_traits")
            self.assertFalse(list(study.glob("02D*")))
            invoke("input_match")
            target = study/"02D_z/sample_map.tsv"
            with target.open() as f:
                pairs = [(x["Sample_ID"],x["Phenotype_Row"]) for x in csv.DictReader(f,delimiter="\t")]
            self.assertEqual(pairs,[("1","5"),("001","3"),("S01","6"),("other","")])
            before = {p:p.stat().st_mtime_ns for p in root.glob("*/*/02*/*") if p.is_file()}
            invoke("inputs")
            invoke("input_match","输出已经存在")
            config["runs"].update({"02A":"none", "02B":"other"})
            invoke("input_panel","缺少")
            config["runs"]["02C"] = "../invalid"
            invoke("input_traits","invalid")
            self.assertFalse(any(p.name.startswith("03") for p in root.rglob("*")))
            self.assertEqual(before,{p:p.stat().st_mtime_ns for p in before})


if __name__ == "__main__":
    unittest.main(verbosity=2)
