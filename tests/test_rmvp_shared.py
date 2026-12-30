"""只用合成 GT。analysis 环境下另用 01 的 rMVP 实际导入并计算 K。"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "05_population_structure/scripts"))
shared = import_module("05I_rmvp")
RAW = np.array([[0, 1, 1, 1, 2, -1], [2, 2, 0, 0, -1, -1], [2, 1, 1, 2, -1, -1],
                [2, 2, 2, 1, -1, 0], [0, 1, 1, 2, 1, 2],
                [0, 0, 0, 1, 2, -1], [2, 0, 1, -1, -1, -1]], dtype="i1")
FILLED = np.array([[0, 1, 1, 1, 2, 1], [2, 2, 0, 0, 0, 0], [2, 1, 1, 2, 1, 1],
                   [2, 2, 2, 1, 2, 0], [0, 1, 1, 2, 1, 2],
                   [0, 0, 0, 1, 2, 0], [2, 0, 1, 0, 0, 0]], dtype="i1")
IDS = ["B", "A", "C", "Z", "P", "Q"]
M, N = RAW.shape


def reference():
    # 手算各位点 ALT 计数，独立构造 VanRaden 分子与分母。
    p = np.array([6, 4, 8, 9, 7, 3, 3]) / (2*N)
    z = FILLED.T - 2*p
    return (z @ z.T) / (2 * sum(p * (1-p)))


class TestShared(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.tmp = Path(folder.name)
        self.prefix = self.tmp / "panel"
        codes = {-1: 1, 0: 3, 1: 2, 2: 0}
        with (self.tmp / "panel.bed").open("wb") as bed, (self.tmp / "panel.bim").open("w") as bim, \
                (self.tmp / "panel.vcf").open("w") as vcf:
            bed.write(b"\x6c\x1b\x01")
            print('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=vcf)
            print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", *IDS, sep="\t", file=vcf)
            for i, row in enumerate(RAW, 1):
                word = sum(codes[d] << (2*j) for j, d in enumerate(row))
                bed.write(word.to_bytes((N+3)//4, "little"))
                print(1, f"1:{i}:A:T", 0, i, "T", "A", sep="\t", file=bim)
                print(1, i, f"1:{i}:A:T", "A", "T", ".", "PASS", ".", "GT",
                      *(["0/0", "0/1", "1/1", "./."][d] for d in row), sep="\t", file=vcf)

    def test_mode_ties_and_missing(self):
        filled, totals = shared.impute(RAW)
        np.testing.assert_array_equal(filled, FILLED)
        np.testing.assert_array_equal(totals, [6, 3, 1])
        with self.assertRaisesRegex(ValueError, "全缺失"):
            shared.impute(np.full((1, N), -1))

    def test_verify_and_tampering(self):
        (self.tmp / "mvp.geno.ind").write_text("\n".join(IDS) + "\n")
        (self.tmp / "mvp.geno.map").write_text("SNP\tCHROM\tPOS\tREF\tALT\n" + "".join(
            f"1:{i}:A:T\t1\t{i}\tA\tT\n" for i in range(1, M+1)))
        matrix = self.tmp / "mvp.geno.bin"
        matrix.write_bytes(FILLED.tobytes(order="F"))
        k = self.tmp / "vanraden_k.tsv"
        np.savetxt(k, reference())
        totals, checked, error = shared.verify(self.tmp, self.prefix, IDS, M)
        self.assertEqual((list(totals), checked), ([6, 3, 1], N))
        self.assertLess(error, 1e-12)
        np.savetxt(k, reference()*2)
        with self.assertRaisesRegex(ValueError, "复算"):
            shared.verify(self.tmp, self.prefix, IDS, M)
        wrong = FILLED.copy()
        wrong[0, -1] = 0
        matrix.write_bytes(wrong.tobytes(order="F"))
        with self.assertRaisesRegex(ValueError, "众数"):
            shared.verify(self.tmp, self.prefix, IDS, M)
        with self.assertRaisesRegex(ValueError, "样本顺序"):
            shared.verify(self.tmp, self.prefix, IDS[::-1], M)

    def test_failed_import(self):
        out = self.tmp / "05I_x"
        out.mkdir()
        task = SimpleNamespace(out=out, n=N, jobs=1, prefix=lambda: (self.prefix, M))
        def fail(tmp, log, n, m, jobs):
            (tmp / "mvp.geno.bin").write_bytes(b"partial")
            log.write_text("模拟导入失败")
            raise RuntimeError("模拟导入失败")
        with patch.object(shared, "prepare_vcf"), patch.object(shared, "compute", fail):
            with self.assertRaisesRegex(RuntimeError, "导入失败"):
                shared.run(task)
        self.assertEqual(list(out.iterdir()), [out / "rmvp.log"])

    @unittest.skipUnless((Path(sys.prefix).resolve().parent / "rmvp/bin/Rscript").is_file(),
                         "只在 01 的 analysis 环境调用 rMVP")
    def test_native_major_and_kinship(self):
        shared.compute(self.tmp, self.tmp / "rmvp.log", N, M, 1)
        totals, checked, _ = shared.verify(self.tmp, self.prefix, IDS, M)
        self.assertEqual((list(totals), checked), ([6, 3, 1], N))
        np.testing.assert_allclose(np.loadtxt(self.tmp / "vanraden_k.tsv"), reference(), atol=1e-8)


if __name__ == "__main__":
    unittest.main()
