"""补充证据必须能回到同一个性状和同一主检验，多模型共用样本不算独立重复。"""
from importlib import import_module
import tempfile
import unittest
from .fixtures import Path,records,call
from .test_association import base_study,design,primary,MOD,regions
from common.files import save
from common.bed import markers

genes=import_module(MOD+".07_genes")
MODELS=("emmax","emmax_cov","rmvp_mlm","rmvp_farmcpu","blink","mlmm","blupmrllm")


def catalog(root,region="h"):
    rows=[["refA","Demo-1",c,start,end,strand,f"Demo{c}{start}","",""]
          for c in range(1,4) for start,end,strand in ((2,4200,"+"),(6200,8600,"-"),(11600,14640,"+"))]
    save(root/"genes.tsv",genes.GENE,rows)
    call(MOD,"07",root,"measure","g","--region-run",region,"--gene-table","genes.tsv",
         "--upstream-bp","1111","--downstream-bp","663")


class TestRetainedSignal(unittest.TestCase):
    def test_blup_positive(self):
        import csv
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            out=base_study(root,n=183,k=3,m=240,seed=808)
            design(root,"a","H")
            primary(root)
            call(MOD,"03",root,"measure","positive","--association-run","h","--model","blupmrllm")
            folder=out/"06C_positive"
            self.assertEqual(next(records(folder/"summary.tsv"))["Fit"],"CONVERGED")
            best=min(records(folder/"secondary.tsv"),key=lambda r:float(r["P"]))
            self.assertEqual(best["Marker"],"1:14401:A:G")
            with (folder/"final_results.csv").open() as f:
                self.assertTrue(any(r["SNP"]==best["Marker"] and float(r["LOD"])>=3 for r in csv.DictReader(f)))


class TestSecondary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.root=Path(cls.tmp.name)
        cls.out=base_study(cls.root,n=83,k=3,m=120)
        design(cls.root,"a","H")
        regions(cls.root)
        catalog(cls.root)

    def test_other_models(self):
        runs=[]
        for model in MODELS:
            with self.subTest(model=model):
                call(MOD,"03",self.root,"measure",model,"--association-run","h","--model",model)
                runs.extend(["--secondary-run",model])
                folder=self.out/("06C_"+model)
                summary,=records(folder/"summary.tsv")
                self.assertIn(summary["Fit"],("OK","CONVERGED"))
                self.assertEqual(int(summary["N"]),82)
                tested=[r for r in records(folder/"secondary.tsv") if r["Status"]=="OK"]
                self.assertEqual(len(tested),int(summary["M"]))
                peak=min(tested,key=lambda r:float(r["P"]))
                if model=="blupmrllm":
                    sparse=self.root/"panels/lines/05_population/05C_r1/data/sparse_panel"
                    actual={m[1] for m in markers(sparse)}
                    self.assertEqual(actual,{r["Marker"] for r in tested})
                    self.assertNotIn("1:7201:A:G",actual)
                else:
                    self.assertEqual(peak["Marker"],"1:7201:A:G")
                if model.startswith("emmax"):
                    self.assertGreater(float(peak["Beta_ALT"]),0)
                ids=list(records(folder/"sample_ids.tsv"))
                self.assertEqual([r["Sample_ID"] for r in ids[:2]],["001","1"])
        base=["--input-run","a","--region-run","h","--gene-run","g","--conditional-run","h","--finemap-run","h"]
        call(MOD,"08",self.root,"measure","joint",*base,*runs)
        c=self.out/"06H_joint"
        support={r["Model"]:r for r in records(c/"support.tsv")}
        self.assertEqual(set(support),set(MODELS))
        self.assertEqual(support["blupmrllm"]["Status"],"NOT_TESTED")
        self.assertEqual(support["blupmrllm"]["P"],"NA")
        self.assertEqual(next(records(c/"loci.tsv"))["Overlapping_Genes"],"3")
        call(MOD,"08",self.root,"measure","twice",*base,*runs,"--secondary-run","mlmm",fail="重复登记")
        call(MOD,"03",self.root,"measure","short","--association-run","h","--model","remmax",fail="100000")

    def test_magma_and_ids(self):
        rows=list(records(self.out/"06G_g/genes.tsv"))
        self.assertEqual(len(rows),9)
        self.assertEqual([rows[1]["Analysis_Start"],rows[1]["Analysis_End"]],["5537","9711"])
        self.assertEqual(min(rows,key=lambda r:float(r["P"]))["Gene_ID"],"Demo16200")
        self.assertEqual(rows[0]["Analysis_Start"],"1")
        self.assertEqual(rows[-1]["Analysis_End"],"14640")
        limits={"1":100}
        path=self.root/"bad.tsv"
        row=["refA","Demo-1",1,12,63,"+","Example","","IRIC_1"]
        save(path,genes.GENE,[row])
        with self.assertRaisesRegex(ValueError,"RAP_ID"):
            genes.genes(path,dict(reference_id="refA",assembly="Demo-1"),limits,12,1)

    def test_pilaf_score_contract(self):
        key=("2","40","99","LOC_Os02g10000")
        head=["Chrom_ID","Start","End","Gene",*genes.COLUMNS]
        vals=[0]*len(genes.COLUMNS)
        for i,data in enumerate(([],[[*key,*vals]],[[*key,2,*vals[1:]]],[[*key,"",*vals[1:]]])):
            file=self.root/("q"+str(i)+".tsv")
            save(file,head,data)
            if i in (0,3):
                self.assertRaises(ValueError,genes.pilaf,file,{key},"MSU7")
            else:
                self.assertEqual(genes.pilaf(file,{key},"MSU7")[key],0 if i==1 else 2)
                self.assertRaises(ValueError,genes.pilaf,file,{key},"Another")
        self.assertEqual(genes.pilaf(None,{key},"Another"),{})

    def test_missing_or_mixed_plan(self):
        design(self.root,"all")
        primary(self.root,"new",batch="all")
        call(MOD,"04",self.root,"measure","new","--association-run","new")
        call(MOD,"08",self.root,"measure","incomplete","--input-run","all","--region-run","new",fail="运行计划")
        call(MOD,"08",self.root,"measure","cross","--input-run","a","--region-run","new",fail="批次")
        call(MOD,"08",self.root,"measure","dup","--input-run","a","--region-run","h","--region-run","h",fail="重复")
