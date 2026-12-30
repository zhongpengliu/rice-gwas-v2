"""只使用临时模拟交接，比较 07H 多进程与单进程的两张 TSV，验证异常和输入身份传递。"""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests"),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from test_07h_delivery import H,handoff
from common.association import Study
from common.files import receive


class Scheduling(unittest.TestCase):
    def compare(self,**case):
        with TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
            root=Path(tmp)
            args=handoff(root,**case)
            runs=[]
            for n in (1,7):
                args.jobs=n
                args.run=f"workers{n}"
                task=Study("07H",args)
                H.run(task)
                output=receive(root,task.out,args.study)
                runs.append(({k:output[k].read_bytes() for k in ("tier","leave")},
                             task.original,task.verified))
            self.assertEqual(runs[0],runs[1])

    def test_leads(self):
        self.compare()

    def test_empty(self):
        self.compare(empty=True)

    def test_incomplete(self):
        self.compare(unavailable=True,reverse=True)

    def test_missing_subset(self):
        self.compare(missing="observed")

    def test_missing_panel(self):
        self.compare(missing="all")

    def test_error_propagates(self):
        with TemporaryDirectory() as tmp,redirect_stdout(StringIO()):
            args=handoff(Path(tmp),invalid="signal")
            args.jobs=7
            task=Study("07H",args)
            with self.assertRaisesRegex(RuntimeError,"原始统计核验失败"):
                H.run(task)
            self.assertFalse((task.out/"inputs.tsv").exists())


if __name__=="__main__":
    unittest.main()
