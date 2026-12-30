"""07H 和 07I 的边界检验。仅内存和临时模拟输入。"""
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from tempfile import TemporaryDirectory
import sys
import unittest
import numpy as np

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"06_gwas/scripts"),str(BASE/"07_post_gwas/scripts")]
from common.delivery import source_label,coverage_scope,check_figures
from common.post import DEFAULTS, post_options,post_parents,A_MODELS,B_MODELS
from common.plan import TARGETS
from materials import groups, frequencies, spaced, score, breeding, cross_validate
from tables import workbook, scalar
from figures import shared,shared_directions
from openpyxl import load_workbook

H=import_module("07H_robustness")


class Audit(unittest.TestCase):
    def setUp(self):
        self.hits=[dict(step=s,lead=True,p=1e-9) for s in ("06B","06M")]

    def result(self,v,level=.6,omit=None):
        return H.assess(self.hits,{"06B":1.,"06M":v},level,.00001,.0001,"PASS",omit)[0]

    def test_exact_sixty(self):
        self.assertEqual(self.result(.60),"Tier 1")
        self.assertEqual(self.result(np.nextafter(.60,0)),"Tier 2")

    def test_exact_eighty(self):
        self.assertEqual(self.result(.80,.80),"Tier 1")
        self.assertEqual(self.result(np.nextafter(.80,0),.80),"Tier 2")

    def test_drop_at_eighty(self):
        self.assertEqual((self.result(.7),self.result(.7,.80)),("Tier 1","Tier 2"))

    def test_model_dependent(self):
        self.assertEqual(self.result(.98,omit="06M"),"Tier 2")
        self.assertEqual(self.result(.98,omit="06B"),"Tier 3")

    def test_missing_link(self):
        self.assertEqual(self.result(None),"NOT_GRADED")

    def test_one_vote_per_model(self):
        x=self.hits+[dict(step="06M",p=.1,lead=False)]
        self.assertEqual(H.assess(x,{"06B":1.,"06M":.9},.6,.001,.01,"PASS")[2],(1,1,1,1))

    def test_three_strict_single(self):
        x=[dict(step=s,p=1e-7,lead=True) for s in ("06B","06D","06K")]
        self.assertEqual(H.assess(x,{h["step"]:1. for h in x},.8,.001,.01,"PASS")[0],"Tier 1")

    def test_rejected_stays_rejected(self):
        self.assertEqual(H.assess(self.hits,{"06B":1.,"06M":1.},.8,.001,.01,"LOW_HOM_PANEL")[0],"Tier 3")

    def test_summary_stays_ungraded(self):
        self.assertEqual(H.assess(self.hits,{"06B":1.,"06M":1.},.8,.001,None,"PASS")[0],"NOT_GRADED")

    def test_pairwise_complete(self):
        calls={"a":np.array([-1,0,2,1,0,2]),"b":np.array([2,2,0,-1,2,0])}
        self.assertEqual(H.paired("a","b",calls,np.array([0,1,0,1,1,0],bool)),((4,1.),(2,None)))

    def test_observed_split(self):
        calls={"a":np.array([0,0,2,2]*20),"b":np.array([0,2,0,2]+[0,0,2,2]*19)}
        (n,p),(m,q)=H.paired("a","b",calls,np.arange(80)<4)
        self.assertEqual((n,m,self.result(p),self.result(q)),(80,4,"Tier 1","Tier 2"))

    def test_no_counterfeit_model(self):
        self.assertEqual(set(A_MODELS+B_MODELS),{"06B","06D","06K","06L","06M","06H","06I"})
        self.assertFalse(set(A_MODELS+B_MODELS)&{"06N","sxx","06O","06P","06E","06F","06G","06J"})


class BatchTests(unittest.TestCase):
    def test_49_steps(self):
        self.assertEqual(len(TARGETS),49)
        self.assertEqual(TARGETS["07I"],"post_delivery")

    def test_unique_triplet(self):
        x={"06A":"a","07E":"b","07F":"c"}
        specs=[dict(x,batch_id="partA")]
        self.assertEqual(source_label(specs,x),"partA")
        for k in x:
            with self.assertRaises(ValueError):
                source_label(specs,{**x,k:"other"})
        with self.assertRaises(ValueError):
            source_label(specs*2,x)

    def test_same_count_wrong_id(self):
        with self.assertRaises(ValueError):
            coverage_scope({"a","b"},{"a","b"},{"a","b"},["a","x"])

    def test_duplicate(self):
        with self.assertRaises(ValueError):
            coverage_scope({"a","b"},{"a","b"},{"a","b"},["a","a","b"])

    def test_incomplete(self):
        with self.assertRaises(ValueError):
            coverage_scope({"a","b"},{"a","b"},{"b"},["b"])

    def test_order(self):
        self.assertEqual(coverage_scope({"a","b"},{"a","b"},{"a","b"},["b","a"]),"FULL_STUDY_PLAN")

    def test_subset(self):
        self.assertEqual(coverage_scope({"a","b"},{"a"},{"a"},["a"]),"BATCH_SUBSET")

    def test_no_hidden_h_dependencies(self):
        self.assertEqual(set(post_parents("07H",{})),{"06A","03E","07B","06B"})
        self.assertNotIn("05D",post_parents("07I",{}))

    def test_full_parents(self):
        cfg=dict(use_ancestry=True,extensions=["06O","06P"])
        self.assertTrue({"02A","02D","02E","03E","04D","05D","06O","06P","07G","07H"}
                        <=set(post_parents("07I",cfg)))

    def test_config(self):
        cfg=post_options({"delivery":{"figures":{"formats":["png"]}}})
        self.assertEqual(cfg["07I"]["figures"],dict(dpi=300,formats=["png"]))
        self.assertEqual(DEFAULTS["07I"]["figures"]["formats"],["pdf","png"])

    def test_bad_settings(self):
        for opts in (dict(figures=dict(formats=["exe"])),dict(figures=dict(dpi=0)),
                     dict(population=dict(min_group_samples=True)),dict(breeding=dict(min_call_rate=0)),
                     dict(breeding=dict(folds=1)),dict(breeding=dict(max_loci=0)),dict(unknown=3),
                     dict(breeding=dict(top_n=21)),dict(simulation={}),dict(figures=dict(dpi=False))):
            with self.subTest(opts=opts), self.assertRaises(ValueError):
                post_options({"delivery":opts})


class Groups(unittest.TestCase):
    def test_no_group(self):
        labels=groups(["i","j"],{"i":{"Subspecies":"NA"},"j":{"Subspecies":"."}})
        self.assertEqual(labels,("NO_GROUPS",[None,None]))

    def test_no_mix(self):
        ids=["i","j"]
        tags={"i":{"Subspecies":"A"},"j":{"Subspecies":""}}
        sky={i:{"Ancestry":"Q2"} for i in ids}
        self.assertEqual(groups(ids,tags,sky),("Subspecies",["A",None]))

    def test_fallback(self):
        ids=["i","j","q","n","u"]
        tags={i:{"Subspecies":"."} for i in ids}
        sky={i:{"Ancestry":x} for i,x in zip(ids,["Q7","MIXED","Q1","K1","UNASSIGNED"])}
        self.assertEqual(groups(ids,tags,sky),("Ancestry",["Q7",None,"Q1",None,None]))
        del sky["i"]
        with self.assertRaises(ValueError):
            groups(ids,tags,sky)

    def freq(self,x,n=2):
        r=[dict(Trait_ID="T",Region_ID="Q1",Rep_SNP="2:19:A:G")]
        return frequencies(r,{"2:19:A:G":np.array(x)},"Subspecies",list("BACDBACD"),n)

    def test_pairs(self):
        pairs,summary=self.freq([0,1,2,0,0,2,2,0])
        self.assertEqual((len(summary),len(pairs)),(4,6))
        self.assertEqual({(p["Group_A"],p["Group_B"]) for p in pairs},
                         {("A","B"),("A","C"),("A","D"),("B","C"),("B","D"),("C","D")})
        self.assertEqual(pairs[0]["Freq_A"],.75)
        self.assertEqual(pairs[3]["Wright_Fst"],1.)
        self.assertEqual(pairs[4]["Wright_Fst"],"NA")
        self.assertEqual(pairs[4]["Status"],"FIXED_SAME_ALLELE")

    def test_missing_calls(self):
        pairs,summary=self.freq([0,1,1,-1,0,1,1,0])
        self.assertEqual((len(pairs),summary[-1]["Called_N"],summary[-1]["Status"]),(3,1,"TOO_FEW_CALLS"))
        by_pair={(r["Group_A"],r["Group_B"]):r["Wright_Fst"] for r in pairs}
        self.assertEqual(by_pair["A","C"],0)
        self.assertAlmostEqual(by_pair["B","C"],1/3)
        self.assertFalse(self.freq([0]*8,n=3)[0])


class Direction(unittest.TestCase):
    def test_partial_calls(self):
        x=np.array([[2,0],[0,-1],[-1,-1],[1,1],[-1,0]])
        y,n=score(x,[True,False],1)
        np.testing.assert_allclose(y,[2,0,np.nan,1,2])
        np.testing.assert_array_equal(n,[2,1,0,2,1])
        self.assertTrue(np.isnan(score(x,[True,False],2)[0][4]))

    def test_cross_validation(self):
        x=np.tile([0,2],50)
        result=cross_validate(x[:,None],x,1,1,12,50)
        self.assertEqual(result["CV5_N_Evaluated"],100)
        self.assertAlmostEqual(result["CV5_Signed_R2"],1)
        self.assertEqual(cross_validate(x[:,None],x,1,1,12,101)["CV5_Status"],"INSUFFICIENT_DATA")

    def test_negative_r2(self):
        x=np.tile([0,2],50)
        y=np.repeat(np.arange(50),2)
        self.assertLess(cross_validate(x[:,None],y,1,1,12,50)["CV5_Signed_R2"],0.)

    def test_no_direction_per_fold(self):
        x=np.array([0]*97+[2]*3)
        self.assertEqual(cross_validate(x[:,None],x,1,1,12,50)["CV5_Status"],"INSUFFICIENT_PREDICTIONS")

    def test_boundary(self):
        rows=[dict(Primary_Min_P=.01,CHR="1",Rep_BP=i,Region_ID=str(i),Rep_SNP=str(i)) for i in (21,9,20,10)]
        chosen=spaced(rows,dict(min_distance_bp=11,max_loci=3))
        self.assertEqual([r["Rep_BP"] for r in chosen],[9,20])

    def run_trait(self,direction,reverse=False):
        ids=[f"a{x:03d}" for x in range(80)]
        if reverse:
            ids.reverse()
        order=[int(s[1:]) for s in ids]
        v=np.tile([0,2],40)[order]
        d=SimpleNamespace(n=80,ids=ids,plan={"T":dict(Role="R",Direction=direction)},rules=dict(role="R"),
                          traits=["T"],y={"T":v+np.array(order)*.012})
        rows=[dict(Trait_ID="T",Primary_Min_P=.01,CHR="2",Rep_BP=100,Region_ID="Q",Rep_SNP="2:100:A:G")]
        return breeding(d,rows,{"2:100:A:G":v},{i:dict(Name=i,Subspecies="A") for i in ids},
                        DEFAULTS["07I"]["breeding"])

    def test_high_low(self):
        a=self.run_trait("high")
        b=self.run_trait("low")
        self.assertEqual((a[1][0]["Scored_Allele"],b[1][0]["Scored_Allele"]),("ALT","REF"))
        self.assertEqual((len(a[2]),len(b[2])),(20,20))
        self.assertTrue(max(r["Phenotype"] for r in b[2])<min(r["Phenotype"] for r in a[2]))

    def test_unknown(self):
        a=self.run_trait("unknown")
        self.assertFalse(a[2])
        self.assertEqual(a[0][0]["Status"],"OK")
        self.assertTrue(all(r["Composite_N_Traits"]==0 and r["Composite_Score"]=="NA" for r in a[3]))

    def test_invalid_direction(self):
        with self.assertRaisesRegex(ValueError,"育种方向"):
            self.run_trait("higher")

    def test_order_independent(self):
        a,b=self.run_trait("low"),self.run_trait("low",True)
        self.assertEqual(a[2],b[2])
        self.assertEqual(a[0][0]["CV5_Signed_R2"],b[0][0]["CV5_Signed_R2"])


class Outputs(unittest.TestCase):
    def test_literal_cells(self):
        values=[{"Trait_ID":"00007","Sample_ID":"999999999999999991","Name":"=1+2","P":"2e-300","Rank":"4"},
                {"Trait_ID":"00008","Sample_ID":"A","Name":"#N/A","P":"1e-321","Rank":"5"}]
        with TemporaryDirectory() as root:
            path=Path(root)/"test.xlsx"
            workbook(path,{"Status":"SIMULATION"},[("Table",values,""),("Empty",[],"Sample_ID Rank")])
            book=load_workbook(path)
            self.assertEqual(book["Table"]["C2"].data_type,"s")
            self.assertEqual(book["Table"]["C3"].data_type,"s")
            self.assertEqual(book["Table"]["D2"].value,2e-300)
            self.assertEqual(book["Table"]["D3"].value,"1e-321")
            self.assertEqual(book["Table"]["B2"].value,"999999999999999991")
            self.assertEqual(book["Empty"].max_row,1)
            book.close()
            with self.assertRaises(FileExistsError):
                path.open("xb")

    def test_markers(self):
        self.assertEqual(scalar("Gene_ID","000002"),"000002")
        self.assertEqual(scalar("Group","0024"),"0024")
        self.assertEqual(scalar("N","24"),24)

    def test_missing_figure(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)
            png=folder/"figures/01/trait.png"
            pdf=png.with_suffix(".pdf")
            (folder/"index.html").write_text('<a href="figures/01/trait.pdf"><img src="figures/01/trait.png"></a>')
            check_figures(folder,{png,pdf},["png","pdf"])
            with self.assertRaises(ValueError):
                check_figures(folder,{png},["png","pdf"])
            with self.assertRaises(ValueError):
                check_figures(folder,{png,pdf,pdf.with_stem("other")},["png","pdf"])

    def test_non_participant(self):
        item=dict(Trait_A="A",Trait_B="B",Variant_ID="2:1:T:C",Status_A="OK",Status_B="OK",Beta_A=1,Beta_B=-1)
        signs=shared_directions([item])
        self.assertNotIn(("C",item["Variant_ID"]),signs)
        self.assertEqual(len(signs),2)
        with self.assertRaises(ValueError):
            shared_directions([item,dict(item,Beta_A=-1)])

    def test_overlap(self):
        first=dict(CHR="1",Start=1,End=5,Region_ID="Q",Rep_SNP="1:4:A:T",Trait_ID="A")
        second=dict(first,Trait_ID="B",Start=5,End=10,Rep_SNP="1:5:T:A")
        data=SimpleNamespace(kept=[first,second],traits=[])
        effects={"A":{"1:4:A:T":("OK",1,.01),"1:5:T:A":("OK",2,.01)},"B":{"1:5:T:A":("OK",-3,.01)}}
        shared(data,effects,[])
        self.assertEqual([(r["In_Overlap"],r["Direction"]) for r in data.shared],[(0,"NA"),(1,"OPPOSITE")])
        directions=shared_directions(data.shared)
        self.assertEqual(directions["B","1:5:T:A"],-1)
        self.assertNotIn(("B","1:4:A:T"),directions)
        second["Start"]=6
        shared(data,effects,[])
        self.assertFalse(data.shared)


if __name__=="__main__":
    unittest.main()
