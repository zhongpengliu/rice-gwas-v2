"""仅用 Pixi 下的 PLINK 复核 07B。所有分型在临时目录合成，无需研究数据。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import unittest

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE/"07_post_gwas/scripts"), str(BASE/"06_gwas/scripts")]
from region_logic import plink_ld


class MissingPairs(unittest.TestCase):
    def check_pairs(self, columns, expected):
        with TemporaryDirectory() as tmp:
            n = len(columns[0])
            path = Path(tmp)/"panel"
            path.with_suffix(".fam").write_text("".join(f"s{i} s{i} 0 0 0 -9\n" for i in range(n)))
            calls = {f"1:{i}:A:T":np.array(v) for i,v in enumerate(columns,1)}
            path.with_suffix(".bim").write_text("".join(
                f"1 {key} 0 {i} T A\n" for i,key in enumerate(calls,1)))
            code = {2:0, -1:1, 1:2, 0:3}
            packed = bytes(sum(code[v] << (2*j) for j,v in enumerate(col[i:i+4]))
                           for col in columns for i in range(0,n,4))
            bed = path.with_suffix(".bed")
            bed.write_bytes(b"\x6c\x1b\x01"+packed)
            panel = SimpleNamespace(out=Path(tmp),bed=bed,chr=["1"],task=SimpleNamespace(jobs=1))
            pairs = plink_ld(panel,set(calls),calls)
            self.assertEqual([pairs[k] for k in sorted(pairs)], expected)

    def test_two_edges_and_one_complete_lead(self):
        self.check_pairs([[0,2]*4+[-1]*8,[0,2]*8,[-1]*8+[0,2]*4], [1.,None,1.])

    def test_no_common_genotype(self):
        self.check_pairs([[0,2]*4+[-1]*8,[-1]*8+[0,2]*4], [None])

    def test_zero_variance_on_joint_subset(self):
        self.check_pairs([[0]*8+[2]*8,[0,2]*4+[-1]*8], [None])

    def test_true_zero_ld(self):
        self.check_pairs([[0,0,2,2]*4,[0,2]*8], [0.])


if __name__ == "__main__":
    unittest.main()
