"""07 离线交付和不同研究设计。测试目录与前序工作区相互独立。"""
from importlib import import_module
import json
import re
import shutil
import tempfile
import unittest
from .fixtures import Path,call,records,example
from .test_association import design,regions
from .test_genotype import build
from .test_phenotype import traits
from .test_population import population
from common.files import save

MOD="07_delivery"
report=import_module(MOD+".01_report")


def read_data(path):
    raw=path.read_text()
    return json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>',raw,re.S)[1])


def full(root):
    example(root,n=77,k=2,m=90,fmt="csv",groups=0)
    # 不可信的显示名仅作为文本，不能把网页数据块提前结束。
    source=root/"studies/measure/02_inputs/traits.tsv"
    source.write_text(source.read_text().replace("\tH\t\tH\t","\tH\t</script><b>x</b>\tH\t"))
    build(root)
    traits(root)
    population(root,ancestry=False,ld=False,standalone=True)
    design(root,"all")
    regions(root,"trait1","H","all")
    regions(root,"trait2","Size","all")
    call("06_gwas","08",root,"measure","main","--input-run","all","--region-run","trait2",
         "--region-run","trait1","--conditional-run","trait1","--finemap-run","trait1")
    return root/"studies/measure"/MOD


class TestDelivery(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.home=Path(cls.tmp.name)
        cls.root=cls.home/"one"
        cls.out=full(cls.root)
        call(MOD,"01",cls.root,"measure","r1","--result-run","main","--simulation")

    def test_standalone(self):
        root=self.home/"new"
        src=self.out/"07A_r1"
        copied=root/src.relative_to(self.root)
        shutil.copytree(src,copied)
        call(MOD,"02",root,"measure","check","--report-run","r1")
        data=read_data(copied/"index.html")
        self.assertEqual([r["id"] for r in data["traits"]],["H","Size"])
        self.assertTrue(data["meta"]["simulation"])
        self.assertIsNone(data["meta"]["usage"])
        self.assertEqual(data["history"],[])
        self.assertEqual(data["traits"][0]["plan"]["Name_CN"],"</script><b>x</b>")
        self.assertNotIn("</script><b>",(copied/"index.html").read_text())
        self.assertEqual(data["traits"][1]["summary"]["FineMap"],"NOT_REQUESTED")
        self.assertEqual(data["meta"]["group_source"],"UNAVAILABLE")
        self.assertFalse((root/"panels").exists())
        image=copied/"figures/T001.png"
        image.write_bytes(image.read_bytes()[:-1]+b"x")
        call(MOD,"02",root,"measure","bad","--report-run","r1",fail="交接内容已改变")

    def test_reference_and_usage(self):
        save(self.root/"previous.tsv","Trait_ID Report_Role N Study_Hits Regions",
             [["H","SENSITIVITY",50,0,0],["old","PRIMARY",34,1,1]])
        save(self.root/"jobs.tsv","Job_ID Study_ID Result_Run Module CPUs Elapsed_Seconds State",
             [["a","measure","main","06",2,600,"COMPLETED"],["b","measure","main","06",4,600,"FAILED"]])
        call(MOD,"01",self.root,"measure","both","--result-run","main","--comparison","previous.tsv",
             "--usage","jobs.tsv","--simulation")
        call(MOD,"02",self.root,"measure","both","--report-run","both")
        data=read_data(self.out/"07A_both/index.html")
        self.assertEqual(data["meta"]["usage"]["hours"],1)
        self.assertEqual({r[1] for r in data["history"]},{"NEW","OLD_ONLY","ROLE_CHANGED"})
        call(MOD,"01",self.root,"measure","both","--result-run","main",fail="已经存在")

    def test_refuse_old_cost(self):
        path=self.root/"oldjob.tsv"
        save(path,"Job_ID Study_ID Result_Run Module CPUs Elapsed_Seconds State",
             [["a","measure","old","05",2,600,"COMPLETED"]])
        self.assertRaises(ValueError,report.cost,path,"measure","main")

    def test_no_signal(self):
        design(self.root,"sensitivity","L","SENSITIVITY")
        regions(self.root,"null","L","sensitivity")
        call("06_gwas","08",self.root,"measure","null","--input-run","sensitivity","--region-run","null")
        call(MOD,"01",self.root,"measure","null","--result-run","null","--simulation")
        call(MOD,"02",self.root,"measure","null","--report-run","null")
        data=read_data(self.out/"07A_null/index.html")
        self.assertEqual(data["meta"]["role"],"SENSITIVITY")
        self.assertEqual(data["traits"][0]["regions"],[])
        self.assertEqual(data["traits"][0]["summary"]["Regions"],"0")
