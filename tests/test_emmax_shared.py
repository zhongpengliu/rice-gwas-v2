"""05J 手工小例。只写临时目录，不读取项目、结果或软件环境。"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import Mock, patch
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"05_population_structure/scripts"))
shared = import_module("05J_emmax")


class EmmaxInput(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.ids = ["M3", "A_9", "I14", "M8", "Z1"]
        self.chroms = {"1": {"SNPs": "1"}, "2": {"SNPs": "0"}, "3": {"SNPs": "1"}}
        self.bed = self.folder/"panel.bed"
        self.tfam = self.folder/"emmax.tfam"
        self.tped = self.folder/"emmax.tped"
        self.tfam.write_text("".join(f"{s} {s} 0 0 0 -9\n" for s in self.ids))
        # 两行 ALT 剂量分别为 [2,1,0,缺,1] 和 [2,0,0,0,缺]，含反向杂合与 BED 尾部补位。
        self.bed.write_bytes(b"\x6c\x1b\x01\x78\x02\xfc\x01")
        (self.folder/"panel.bim").write_text("1 1:8:A:T 0 8 T A\n3 3:9:T:C 0 9 C T\n")
        self.tped.write_text("1 1:8:A:T 0 8 1 1 2 1 2 2 0 0 1 2\n3 3:9:T:C 0 9 1 1 2 2 2 2 2 2 0 0\n")
        # 非缺失均值分别为 1 和 1/2。按两个位点手算 K，缺失的中心化值为 0。
        self.expected = np.array([[12, -3, -6, -3, 0], [-3, 1, 1, 1, 0], [-6, 1, 4, 1, 0],
                                  [-3, 1, 1, 1, 0], [0, 0, 0, 0, 0]])/6
        self.log = self.folder/"emmax-kin.log"
        self.log.write_text("Identified 5 individuals from TFAM file\n"
                            "At SNP 0, intermediately computing kinship matrix with 1 SNPs..\n"
                            "Computing kinship matrix with the remaining 1 SNPs..\nnex = 0\nnex_call_rate = 0\n")
        self.kin = self.folder/"kinship_bn.tsv"
        np.savetxt(self.kin, self.expected, fmt="%.10f")

    def verify(self):
        return shared.verify_conversion(self.folder/"panel", self.folder, self.ids, self.chroms)

    def test_hand_calculated_bn_and_rounding(self):
        reference, missing = self.verify()
        self.assertEqual(missing, 2)
        np.testing.assert_allclose(reference, self.expected, atol=1e-14)
        self.assertLess(shared.verify_kinship(self.folder, reference, 2), 1e-10)

    def test_wrong_sample_order(self):
        self.ids.reverse()
        with self.assertRaisesRegex(ValueError, "TFAM"):
            self.verify()

    def test_wrong_marker_dose_and_missing(self):
        original = self.tped.read_text()
        for before, after in [("1:8:A:T", "1:8:T:A"), ("1 1", "2 2"), ("0 0", "0 1"),
                              ("0 0", "1 1"), ("0 0", "3 3"), ("0 0", "00")]:
            with self.subTest(after=after), self.assertRaises(ValueError):
                self.tped.write_text(original.replace(before, after))
                self.verify()

    def test_truncated_and_extra_data(self):
        for path in (self.bed, self.tped):
            original = path.read_bytes()
            for wrong in (original[:-3], original+b"\n"):
                with self.subTest(path=path), self.assertRaises(ValueError):
                    path.write_bytes(wrong)
                    self.verify()
            path.write_bytes(original)

    def test_marker_count_per_chromosome(self):
        self.chroms["2"]["SNPs"], self.chroms["3"]["SNPs"] = "1", "0"
        with self.assertRaisesRegex(ValueError, "计数"):
            self.verify()

    def test_all_missing(self):
        self.bed.write_bytes(self.bed.read_bytes()[:3] + b"\x55\x01\xfc\x01")
        self.tped.write_text(self.tped.read_text().replace("1 1 2 1 2 2 0 0 1 2", "0 0 0 0 0 0 0 0 0 0"))
        with self.assertRaisesRegex(ValueError, "全缺失"):
            self.verify()

    def test_bad_k(self):
        for invalid in (self.expected*2, self.expected[:-1], self.expected*np.nan):
            with self.assertRaisesRegex(ValueError, "BN"):
                np.savetxt(self.kin, invalid)
                shared.verify_kinship(self.folder, self.expected, 2)

    def test_log_does_not_match(self):
        original = self.log.read_text()
        for old, new in [("nex = 0", "nex = 1"), ("5 individuals", "4 individuals"), ("1 SNPs", "0 SNPs")]:
            with self.assertRaisesRegex(ValueError, "纳入日志"):
                self.log.write_text(original.replace(old, new))
                shared.verify_kinship(self.folder, self.expected, 2)

    def test_failed_tool_does_not_publish(self):
        out = self.folder/"result"
        out.mkdir()
        def plink(prefix, opts, tmp, name):
            for file in (self.tfam, self.tped):
                (tmp/file.name).write_bytes(file.read_bytes())
        task = SimpleNamespace(ids=self.ids, chroms=self.chroms, n=len(self.ids), out=out, plink=plink,
                               prefix=lambda: (self.folder/"panel", 2), save=Mock())
        with patch.object(shared, "run_tool", side_effect=RuntimeError("模拟退出")), \
                self.assertRaisesRegex(RuntimeError, "模拟退出"):
            shared.run(task)
        task.save.assert_not_called()
        self.assertEqual(list(out.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
