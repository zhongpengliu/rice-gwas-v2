"""07I 构造验收。只读内存模拟，所有数字和预期答案限定在测试中。"""
from pathlib import Path
from types import SimpleNamespace as Obj
from tempfile import TemporaryDirectory
from itertools import permutations
import sys
import unittest

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from common.post import FORMAL, EXPLORATORY, FUSION_RULE, post_sections, post_parents, check_fusion
from common.delivery import source_label,coverage_scope
from common.settings import load_yaml
from common.files import content
import delivery_hits as extra
import delivery_audit as audit
import report_web
from robust_sources import model_layers
from supplementary import UNIQUE,COLUMNS
from tables import split_tables


def statuses(t="SampleX"):
    return {(t,s):dict(Status="OK",Hit_N="0",Layer="MODEL" if s in FORMAL else "EXPLORATORY")
            for s in FORMAL+EXPLORATORY}


def comparison(step,limits,other,status,unique):
    return dict(Trait_ID="SampleX",Step=step,Variant_ID="9:202:A:T",Comparison_Status=status,
                Expected_N="7" if step=="06N" else "6",Unique_Hit=unique,
                Other_Hit_Models=other,Other_Hit_N="0" if other=="NA" else "1",
                Limitation_Reasons=limits,LD_Status="NO_COMPARABLE_PAIR",Region_ID="X",
                Comparable_N=str((7 if step=="06N" else 6)-(0 if limits=="NA" else len(limits.split(",")))),
                Pass_P_Full="NA" if step=="06N" else "1")


class Supplement(unittest.TestCase):
    def test_all_six_categories_and_real_denominators(self):
        data=[]
        cases=[("06I=NOT_IN_PANEL","06K","SHARED","0"),
               ("NA","NA","UNIQUE_CONFIRMED","1"),
               ("06H=NOT_IN_PANEL,06I=NOT_IN_PANEL","NA","PANEL_LIMITED","NA"),
               ("06D=COLLINEAR","NA","QC_LIMITED","NA"),
               ("06K=NO_VALID_TEST","NA","MODEL_UNAVAILABLE","NA"),
               ("06L=MAF,06H=NOT_IN_PANEL","NA","MIXED_LIMITATION","NA")]
        for i,(limits,other,name,value) in enumerate(cases):
            results=statuses()
            if name=="MODEL_UNAVAILABLE":
                results["SampleX","06K"]["Status"]="NO_VALID_TEST"
            row=comparison("06M",limits,other,name,value)
            row["Variant_ID"]=f"6:{i+1}:G:A"
            extra.verify_same_site(row,results,set(other.split(","))-{"NA"})
            data.append(row)
        model=statuses()
        model["SampleX","06M"]["Hit_N"]="6"
        for order in [data,list(reversed(data))]:
            rows=extra.classify(order,["SampleX"],model)
            farm,=[r for r in rows if r["Step"]=="06M"]
            self.assertTrue(all(farm[c]==1 for c in UNIQUE))
            self.assertEqual(farm["Panel_Full"],1)
            self.assertEqual(farm["No_Comparable_LD"],6)
            self.assertEqual(len(rows),4)

    def test_only_06n_outside(self):
        m=statuses()
        m["SampleX","06N"]["Hit_N"]="1"
        r=comparison("06N","NA","NA","UNIQUE_CONFIRMED","1")
        r.update(Region_ID="NA",LD_Status="NO_REGION",LOD="3.5",P="NA")
        extra.verify_same_site(r,m,set())
        rows=extra.classify([r],["SampleX"],m)
        self.assertEqual([(x["Step"],x["Outside"]) for x in rows if x["Outside"]],[("06N",1)])
        self.assertEqual(r["Expected_N"],"7")
        self.assertEqual(sum(x["Panel_Full"] for x in rows),0)

    def test_unavailable_and_empty_have_different_outputs(self):
        m=statuses()
        m["SampleX","06N"].update(Status="NOT_CONVERGED",Hit_N="NA")
        results={r["Step"]:r for r in extra.classify([],["SampleX"],m)}
        self.assertEqual(results["06M"]["SHARED"],0)
        self.assertEqual(results["06N"]["SHARED"],"NA")
        self.assertEqual(results["06N"]["Status"],"NOT_CONVERGED")

    def test_malformed_and_falsely_unique(self):
        r=comparison("06M","06H=NOT_IN_PANEL","NA","PANEL_LIMITED","NA")
        for field,value in [("Expected_N","4"),("Unique_Hit","1"),("Other_Hit_N","2"),("Comparison_Status","SHARED"),
                            ("Limitation_Reasons","06H=NOT_IN_PANEL,06H=NOT_IN_PANEL"),
                            ("Limitation_Reasons","06B=NOT_IN_PANEL"),("Limitation_Reasons","06H=MADE_UP")]:
            with self.subTest(field=field),self.assertRaises(ValueError):
                extra.verify_same_site({**r,field:value},statuses(),set())
        with self.assertRaises(ValueError):
            extra.verify_same_site(r,statuses(),{"06B"})

    def test_partner_states_and_boundaries(self):
        row=dict(Trait_ID="x",Step="06M",Region_ID="r",Variant_ID="1:74:G:T",Other_Regional_Models="06B",
                 Direct_LD_Models="NA",Partner_N="1",LD_Comparable_N="0",
                 LD_Status="NO_COMPARABLE_PAIR",Partner_Details="06B@1:11:A:T@0@NA")
        partners={("06B","1:11:A:T")}
        self.assertEqual(extra.partner_status(row,partners,.6,30),"NO_COMPARABLE_PAIR")
        for v,why in [(.59,"BELOW_THRESHOLD"),(.60,"DIRECT_SUPPORT"),(.61,"DIRECT_SUPPORT")]:
            valid=dict(row,Partner_Details=f"06B@1:11:A:T@27@{v}",LD_Status=why,
                       LD_Comparable_N="1",Direct_LD_Models="06B" if v>=.6 else "NA")
            self.assertEqual(extra.partner_status(valid,partners,.6,30),why)
        with self.assertRaises(ValueError):
            extra.partner_status(row,set(),.6,30)

    def test_identity_and_06n_lod_not_p(self):
        k=("z","06N","1:31:G:A")
        raw=dict(Model="BLUPmrMLM",N="8",CHR="1",POS="31",REF="G",ALT="A",Beta="0.5",LOD="4.2",P="NA",Threshold="LOD>=3")
        row=dict(raw,Trait_ID=k[0],Step=k[1],Variant_ID=k[2],Layer="EXPLORATORY",Effect_Allele="A",
                 Selected="NA",Pass_P_HD="NA",Pass_P_Full="NA")
        extra.verify_native([row],{k:raw})
        for bad in [[],[row,row],[dict(row,Effect_Allele="G")],[dict(row,Pass_P_Full="1")],[dict(row,N="7")]]:
            with self.assertRaises(ValueError):
                extra.verify_native(bad,{k:raw})


class RegionAndCandidates(unittest.TestCase):
    def test_primary_hit_without_window(self):
        for qc,q,expected in [("PASS",None,"NO_REGION"),("LOW_HOM_PANEL",None,"GT_REJECTED"),
                              ("PASS",dict(Evidence_Tier="NOT_GRADED"),"NOT_GRADED"),
                              ("PASS",dict(Evidence_Tier="Tier 3",QC_Flag="PASS"),"TIER_3"),
                              ("PASS",dict(Evidence_Tier="Tier 3",QC_Flag="WARN_INTERCHR_LD"),"REGION_QC")]:
            self.assertEqual(audit.primary_route({"GT_QC":qc},q,None,None),expected)
        q=dict(QC_Flag="PASS",Evidence_Tier="Tier 1")
        with self.assertRaises(ValueError):
            audit.primary_route(dict(GT_QC="PASS"),q,None,None)
        self.assertEqual(audit.primary_route(dict(GT_QC="PASS"),q,{"Window_ID":"w"},{"Score_Eligible":"0"}),"WINDOW_NOT_ELIGIBLE")
        data=Obj(plan={"tt":{"Trait_Threshold":"0.001"}})
        pending={"k":{"P":"0.001"}}
        audit.check_scan_hit(data,"tt","k",pending["k"],.001,pending)
        self.assertFalse(pending)
        with self.assertRaises(ValueError):
            audit.check_scan_hit(data,"tt","k",{},.001,pending)

    def test_zero_one_two_candidates_and_unevaluable(self):
        q=dict(Trait_ID="X",Region_ID="R",Rep_SNP="1:9:C:A",Evidence_Tier="Tier 1",
               Independent_Validation_Status="PENDING")
        for n in (0,1,2,3,4):
            data=[dict(q,Gene_ID=f"g{j}",Selected="1",Is_TE="NO",M_Batch=str(n),
                       Haplotype_Test_Status="NO_VALID_GROUPS",QK_Net_Contrast_P="NA") for j in range(n)]
            coverage={"X":{"Candidates":str(n)},"Zero":{"Candidates":"0"}}
            if n>3:
                with self.assertRaises(ValueError):
                    audit.candidate_counts({("X","R"):q},data,coverage,coverage,3)
            else:
                for ordered in permutations(data):
                    out=audit.candidate_counts({("X","R"):q},ordered,coverage,coverage,3)
                    self.assertEqual(out["X","R"],n)
            with self.assertRaises(ValueError):
                audit.candidate_counts({("X","R"):q},data,{**coverage,"X":{"Candidates":"91"}},coverage,3)

    def test_single_setting_family_and_unavailable(self):
        status=statuses()
        status["SampleX","06H"]["Status"]="NO_VALID_TEST"
        head=dict(Trait_ID="SampleX",Region_ID="Qx",Rep_SNP="1:8:G:A",CHR="1",Start="1",End="18",
                  Fusion_Rule=FUSION_RULE)
        models={"06B","06D","06K"}
        active=",".join(sorted(models))
        q=dict(head,Evidence_Tier="Tier 1",Rep_Priority="1",Tier_Reason="STRICT_SINGLE_ONLY",QC_Flag="PASS",
               Model_Leads=",".join(f"{s}=1:8:G:A" for s in sorted(models)),Linked_Models=active)
        h=dict(head,Baseline_Tier="Tier 1",Original_Tier="Tier 1",Strict_Tier="Tier 1",Observed_Tier="NOT_GRADED",
               Strict_Changed="0",Observed_Changed="NA",Strict_Models=active,Observed_Models="NA",
               Observed_Status="MISSING_LD",Baseline_Models=active,Baseline_Reason=q["Tier_Reason"],
               QC_Flag="PASS",Rep_Priority="1",LOO_Tested="6",LOO_With_Hit="3",LOO_Changed="3",Dependent_Models=active)
        rows=[]
        for s in FORMAL:
            skip=s=="06H"
            rows.append(dict(head,Model=s,Original_Tier="Tier 1",Model_Status=status["SampleX",s]["Status"],
                       Status="MODEL_UNAVAILABLE" if skip else "OK" if s in models else "NO_REGIONAL_HIT",
                       Lead=head["Rep_SNP"] if s in models else "NA",
                       Lead_Status="OK" if s in models else "UNAVAILABLE" if skip else "NO_REGIONAL_HIT",
                       Without_Tier="NA" if skip else "Tier 2" if s in models else "Tier 1",
                       Without_Models="NA" if skip else ",".join(sorted(models-{s})),
                       Changed="NA" if skip else str(int(s in models))))
        audit.validate_omissions(q,h,list(reversed(rows)),FORMAL,status)
        for bad in (rows[:-1],rows[:-1]+[rows[0]],rows[:-1]+[dict(rows[-1],Model="06N")],
                    rows[:-1]+[dict(rows[-1],Trait_ID="wrong")],rows[:-1]+[dict(rows[-1],Changed="1")]):
            with self.assertRaises(ValueError):
                audit.validate_omissions(q,h,bad,FORMAL,status)
        for bad in (dict(Strict_Models="06N"),dict(LOO_Tested="7"),dict(Rep_Priority="2"),dict(Observed_Changed="0")):
            with self.assertRaises(ValueError):
                audit.validate_omissions(q,dict(h,**bad),rows,FORMAL,status)


class CoverageAndOutput(unittest.TestCase):
    def test_scope_is_distinct_from_correction(self):
        family={"x","y","zero"}
        specs=[dict(batch_id="a",**{"06A":"a6","07E":"ea","07F":"fa"}),
               dict(batch_id="b",**{"06A":"b6","07E":"eb","07F":"fb"})]
        self.assertEqual(source_label(specs,{"06A":"a6","07E":"ea","07F":"fa"}),"a")
        for bad in [{"06A":"b6","07E":"ea","07F":"fa"},{"06A":"a6","07E":"ea","07F":"fb"}]:
            with self.assertRaises(ValueError):
                source_label(specs,bad)
        self.assertEqual(coverage_scope(family,{"x","zero"},{"x","zero"},["zero","x"]),"BATCH_SUBSET")
        self.assertEqual(coverage_scope(family,family,family,sorted(family)),"FULL_STUDY_PLAN")
        for wrong in [["x","y","wrong"],["x","y"],["x","y","x"]]:
            with self.assertRaises(ValueError):
                coverage_scope(family,family,family,wrong)

    def test_declared_seven_and_exploration_not_eight_removals(self):
        for name in ("project.yaml","tests/07I_partA.yaml","tests/07I_partB.yaml",
                     "tests/07I_partial.yaml","tests/07I_trio.yaml"):
            cfg=load_yaml(BASE/name)
            chosen,p=post_sections(cfg["post_gwas"],cfg["gwas"],["07I"])
            self.assertEqual(chosen,["07I"])
            self.assertEqual(set(p["07H"]["models"]),set(FORMAL))
            self.assertTrue(all(p[k]["Fusion_Rule"]==FUSION_RULE for k in ("07B","07C","07D","07E","07F","07G","07H","07I")))
            check_fusion("07I",p["07I"])
            for bad in (dict(Fusion_Rule="V0"),dict(extensions=list(FORMAL)),dict(simulation="true")):
                with self.assertRaises(ValueError):
                    check_fusion("07I",dict(p["07I"],**bad))
            self.assertIn("06N",post_parents("07I",p["07I"]))
            self.assertNotIn("06N",post_parents("07H",p["07H"]))

    def test_h_wrong_source_and_mixed_rules(self):
        cfg=load_yaml(BASE/"project.yaml")
        _,rules=post_sections(cfg["post_gwas"],cfg["gwas"],["07I"])
        task=Obj(sources={"consensus_table":"good"},read=lambda step,alias:"wrong" if step=="07H" else "good")
        with self.assertRaisesRegex(ValueError,"07H"):
            audit.sources(task,rules)
        task.read=lambda step,alias:"good"
        audit.sources(task,rules)
        for step in ("07H","07G","07B"):
            with self.assertRaisesRegex(ValueError,"Fusion_Rule"):
                audit.sources(task,{**rules,step:dict(rules[step],Fusion_Rule="legacy")})

    def test_zero_regions_still_check_both_layers(self):
        rows=[]
        from model_evidence import MODELS
        for s in FORMAL+EXPLORATORY:
            rows.append(dict(Trait_ID="none",Step=s,Analysis="discovery" if s=="06D" else MODELS[s],
                         Layer="MODEL" if s in FORMAL else "EXPLORATORY",N="45",Status="OK",Hit_N="0"))
        traits={"none":{"N":"45"}}
        self.assertEqual(len(model_layers(rows,traits,FORMAL,EXPLORATORY)),8)
        for bad in [rows[:-1],rows+[rows[0]],rows[:-1]+[dict(rows[-1],Layer="MODEL")]]:
            with self.assertRaises(ValueError):
                model_layers(bad,traits,FORMAL,EXPLORATORY)

    def test_preserve_exact_tsv_including_header_only(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            src=root/"hits.tsv"
            for i,tail in enumerate(["","abc\tNA\t1.000000000000000004e-125\n"]):
                src.write_text("\t".join(COLUMNS)+"\n"+tail)
                out=root/str(i)
                out.mkdir()
                srcid=content(src)
                data=Obj(out=out,multi_path=src,task=Obj(tables={"07B":{"supplementary":{"Content_ID":srcid}}}))
                dest=extra.copy_original(data)
                self.assertEqual(dest.read_bytes(),src.read_bytes())
                with self.assertRaises(FileExistsError):
                    extra.copy_original(data)

    def test_sheet_splitting_and_long_text_no_truncation(self):
        payload="稻一🌾"*24007
        data=[dict(Trait_ID="t",Gene_ID=str(n),Detail=payload if n==3 else "") for n in range(7)]
        parts=split_tables([("Supplementary_Hits",data,""),("No_Hits",[],"Trait_ID Gene_ID")],limit=3)
        restored=[r for name,rows,_ in parts if name.startswith("Supplementary_Hits") for r in rows]
        self.assertEqual([r["Gene_ID"] for r in restored],[str(n) for n in range(7)])
        long=[r for name,rows,_ in parts if name.startswith("Long_Values") for r in rows]
        self.assertTrue(all(r["Record"]==4 and r["Field"]=="Detail" for r in long))
        self.assertEqual("".join(r["Value"] for r in long),payload)
        self.assertTrue(all(len(r["Value"].encode("utf-16-le"))<=65534 for r in long))
        self.assertTrue(all(len(rows)<=3 for _,rows,_ in parts))
        self.assertIn(("No_Hits",[],"Trait_ID Gene_ID"),parts)
        self.assertTrue(any(name=="Sheet_Index" for name,_,_ in parts))

    def test_html_preserves_identifiers_and_exact_values(self):
        label="A&<x>"
        rows=[dict(Trait_ID=label,P="1.23e-409",Beta="0.1234567890123456789")]
        parser=report_web.EvidencePage()
        parser.feed(report_web.table("verify",rows,dict(Trait_ID="性状",P="P",Beta="效应")))
        parser.close()
        self.assertEqual(parser.tables["tab-verify"],[[label,label,rows[0]["P"],rows[0]["Beta"]]])


if __name__=="__main__":
    unittest.main()
