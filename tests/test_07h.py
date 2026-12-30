"""07H 手算案例。只用内存分型；给定的模型、坐标和等级均为测试真值。"""
from importlib import import_module
from pathlib import Path
from itertools import permutations
import sys
import unittest

import numpy as np

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"07_post_gwas/scripts")]
H=import_module("07H_robustness")
from common.post import FORMAL, post_sections, check_fusion, post_parents
from common.settings import load_yaml
from robust_logic import reproduce_rep, cross_status
from robust_sources import model_layers

FULL,EFF=1e-4,1e-3
A="2:1000:A:G"
B="2:2200:G:T"


def hit(step,key,p,lead=True):
    return dict(key=key,step=step,p=p,pos=int(key.split(":")[1]),qc="PASS",lead=lead,original={})


def make_q(tier="Tier 1",priority=1,qc="PASS"):
    return dict(Trait_ID="PlantZ",Region_ID="Q7",CHR="2",Start="20",End="3100",Rep_BP="1000",
                Rep_SNP=A,Rep_Priority=str(priority),Evidence_Tier=tier,QC_Flag=qc,
                Tier_Reason="MISSING_REQUIRED_LD" if priority==4 else "STRICT_AND_MULTI")


def evaluate(p=1e-6,v=.75,sub=1.,missing_model=None,duplicate=False):
    hits=[hit("06B",A,p),hit("06M",B,1e-9)]
    if duplicate:
        hits.append(hit("06M",A,3e-7,False))
    peaks=H.model_peaks(hits)
    pair={"06B":((40,1.),(25,1.)), "06M":((37,v),(0 if sub is None else 23,sub))}
    qc="REVIEW_MISSING_LD" if v is None else "PASS"
    status={("PlantZ",s):dict(Status="NO_VALID_TEST" if s==missing_model else "OK") for s in FORMAL}
    old=H.assess(hits,{"06B":1.,"06M":v},.6,FULL,EFF,qc)
    q=make_q(old.tier,4 if v is None else 1 if old.tier=="Tier 1" else 2,qc)
    row,detail=H.contrasts(q,hits,peaks,pair,old,np.arange(40)<25,FORMAL,status,.6,.8,FULL,EFF)
    H.check_delivery({("PlantZ","Q7"):q},FORMAL,[row],detail)
    return row,{r["Model"]:r for r in detail}


class FixedEvidence(unittest.TestCase):
    def test_two_strict_routes_close_to_threshold(self):
        for p,base,lower in [(1e-6,"Tier 1","Tier 2"),(FULL,"Tier 2","Tier 3")]:
            for value,want in [(np.nextafter(.8,0),lower),(.8,base),(np.nextafter(.8,1),base)]:
                row,data=evaluate(p,value)
                self.assertEqual((row["Original_Tier"],row["Strict_Tier"]),(base,want))
                self.assertEqual(row["Strict_Changed"],int(want!=base))
                self.assertEqual(data["06M"]["Strict_Linked"],int(value>=.80))

    def test_observed_is_independent_of_strict(self):
        for p,at,below in [(1e-6,"Tier 1","Tier 2"),(.0006,"Tier 2","Tier 3")]:
            for v,want in [(np.nextafter(.60,0),below),(.60,at),(np.nextafter(.60,1),at)]:
                row,_=evaluate(p,.8,v)
                self.assertEqual((row["Strict_Tier"],row["Observed_Tier"]),(at,want))
                self.assertEqual(row["Observed_Changed"],int(at!=want))

    def test_hard_threshold_with_measured_genotypes(self):
        # 二分类位点，第二个 ALT 集合为第一个的真子集，r²=(m-1)/(m+1)。
        for m in [8,9,10]:
            x=np.array([2]*m+[0]*m)
            y=np.array([2]*(m-1)+[0]*(m+1))
            (n,v),_=H.paired(A,B,{A:x,B:y},np.ones(2*m,bool))
            self.assertEqual((n,v),(2*m,(m-1)/(m+1)))
            self.assertEqual(evaluate(v=v)[0]["Strict_Tier"],"Tier 1" if m>=9 else "Tier 2")

    def test_drop_all_hits_of_one_model_keep_rep(self):
        for p,want in [(1e-6,"Tier 2"),(.0004,"Tier 3")]:
            row,data=evaluate(p,duplicate=True)
            self.assertEqual((row["LOO_Tested"],row["LOO_Changed"],row["LOO_With_Hit"]),(7,2,2))
            self.assertEqual(row["Dependent_Models"],"06B,06M")
            m=data["06M"]
            self.assertEqual((m["Without_Tier"],m["B"],m["Linked_B"],m["Without_Models"]),(want,0,0,"06B"))
            a=data["06B"]
            self.assertEqual((a["Rep_SNP"],a["Without_Tier"],a["Remaining_A"],a["Linked_A"]),(A,"Tier 3",0,0))
            self.assertEqual(a["Without_Models"],"06M")

    def test_no_regional_hit_and_unavailable(self):
        row,data=evaluate(missing_model="06D")
        self.assertEqual(row["LOO_Tested"],6)
        self.assertEqual(data["06D"]["Status"],"MODEL_UNAVAILABLE")
        self.assertEqual(data["06D"]["Changed"],"NA")
        self.assertEqual(data["06K"]["Status"],"NO_REGIONAL_HIT")
        self.assertEqual(data["06K"]["Changed"],0)
        self.assertEqual(data["06K"]["Without_Tier"],row["Original_Tier"])

    def test_observed_no_common_calls_does_not_change_full_loo(self):
        x=np.array([0,2]*3+[-1]*6+[2,0]*8)
        y=np.array([-1]*6+[0,2]*3+[2,0]*8)
        (n,v),(m,w)=H.paired(A,B,{A:x,B:y},np.arange(28)<12)
        self.assertEqual((n,v,m,w),(16,1.,0,None))
        row,data=evaluate(v=v,sub=w)
        self.assertEqual((row["Observed_Status"],row["Observed_Missing_LD"]),("MISSING_LD","06M"))
        self.assertEqual((row["Observed_Tier"],row["Observed_Changed"]),("NOT_GRADED","NA"))
        self.assertEqual((row["Baseline_Tier"],row["LOO_Tested"]),("Tier 1",7))
        self.assertEqual((data["06M"]["Observed_Linked"],data["06M"]["Observed_r2"]),("NA","NA"))

    def test_observed_monomorphic(self):
        x=np.array([0,2]*5+[0,2]*8)
        y=np.array([0]*10+[0,2]*8)
        _,(n,v)=H.paired(A,B,{A:x,B:y},np.arange(len(x))<10)
        self.assertEqual((n,v),(10,None))
        self.assertEqual(evaluate(sub=v)[0]["Observed_Status"],"MISSING_LD")

    def test_fourth_rank_stays_ungraded(self):
        row,data=evaluate(v=None,sub=None)
        self.assertEqual((row["LOO_Tested"],row["LOO_Changed"],row["Dependent_Models"]),(0,0,"NA"))
        self.assertTrue(all(r["Changed"]=="NA" and r["Without_Tier"]=="NOT_GRADED" for r in data.values()))
        for mode in ("Original","Baseline","Strict","Observed"):
            self.assertEqual(row[mode+"_Tier"],"NOT_GRADED")

    def test_strict_single_and_regional_fallback(self):
        hits=[hit(s,A,1e-5) for s in ["06B","06D","06L"]]
        ld={"06B":1.,"06D":.80,"06L":.81}
        self.assertEqual(H.assess(hits,ld,.8,FULL,EFF,"PASS").reason,"STRICT_SINGLE_ONLY")
        self.assertEqual(H.assess(hits,ld,.8,FULL,EFF,"PASS","06B").tier,"Tier 2")
        a,b=hit("06L",A,1e-5),hit("06M",B,1e-8)
        result=H.assess([a,b],{"06L":.20,"06M":1.},.6,FULL,EFF,"PASS")
        self.assertEqual((result.tier,result.reason,result.direct[1]),("Tier 2","REGIONAL_A1",0))

    def test_qc_summary_and_no_self_promotion(self):
        hits=[hit(s,A,1e-6) for s in ("06B","06M")]
        ld={"06B":1.,"06M":1.}
        for flag in ("WARN_INTERCHR_LD","LOW_HOM_OBSERVED","LOW_HOM_PANEL"):
            self.assertEqual(H.assess(hits,ld,.60,FULL,EFF,flag).tier,"Tier 3")
        self.assertEqual(H.assess(hits,ld,.60,FULL,None,"PASS").tier,"NOT_GRADED")
        self.assertEqual(H.assess(hits,ld,.60,FULL,EFF,"REVIEW_MISSING_LD").tier,"NOT_GRADED")
        for steps,p in [(("06B","06K","06D"),.0003),(("06I","06H"),1e-10)]:
            group=[hit(s,A,p) for s in steps]
            self.assertEqual(H.assess(group,dict.fromkeys(steps,1.),.6,FULL,EFF,"PASS").tier,"Tier 3")


def expected_candidate(h,rank,direct,exact,counts,n,missing="NA"):
    h["original"]=dict(Rep_Priority=str(rank),Direct_Count=str(direct),Exact_N=str(exact),
                       Candidate_Paired_N=n,Candidate_Missing_LD=missing)
    for k,value in zip(("A","A1","A2","B"),counts,strict=True):
        h["original"]["Candidate_"+k]=str(value)


class IndependentRanking(unittest.TestCase):
    def test_same_tier_wrong_rep_and_false_priority(self):
        # B 有更小的 P，直接支持、同位点数相同，GEMMA 提名 A 优先。
        a,b=hit("06B",A,1e-5),hit("06M",B,1e-12)
        calls={k:np.tile([0,2],10) for k in (A,B)}
        for h in (a,b):
            expected_candidate(h,1,2,1,(1,1,1,1),f"{A}=20,{B}=20")
        peaks=H.model_peaks([b,a])
        self.assertEqual(reproduce_rep(make_q(),peaks,calls,.6,FULL,EFF),A)
        with self.assertRaisesRegex(ValueError,"Rep_SNP"):
            reproduce_rep(dict(make_q(),Rep_SNP=B,Rep_BP="2200"),peaks,calls,.6,FULL,EFF)
        b["original"]["Rep_Priority"]="2"
        with self.assertRaisesRegex(ValueError,"Rep_Priority"):
            reproduce_rep(make_q(),peaks,calls,.6,FULL,EFF)

    def test_multi_nominations_and_equal_p_permuted(self):
        x=hit("06B",A,1e-8)
        hits=[x,hit("06K",B,1e-5),hit("06D",B,1e-6),hit("06M",A,1e-6)]
        calls={k:np.tile([0,2],13) for k in (A,B)}
        for h in hits:
            expected_candidate(h,1,4,2,(3,3,3,1),f"{A}=26,{B}=26")
        for items in permutations(hits):
            peaks=H.model_peaks([*items,hit("06B",B,1e-8)])
            self.assertIs(peaks["06B"],x)
            self.assertEqual(reproduce_rep(make_q(),peaks,calls,.6,FULL,EFF),A)

    def test_local_priority_over_nearby_larger_group(self):
        left=hit("06B",A,1e-5)
        right=[hit(s,B,.0002) for s in ("06D","06K","06L")]
        x,y=np.tile([0,0,2,2],8),np.tile([0,2,0,2],8)
        ns=f"{A}=32,{B}=32"
        for h in right:
            expected_candidate(h,3,3,3,(3,0,3,0),ns)
        for multi in (False,True):
            near=[left,hit("06I",A,1e-7)] if multi else [left]
            rank=1 if multi else 2
            for h in near:
                expected_candidate(h,rank,len(near),len(near),(1,1,1,int(multi)),ns)
            peaks=H.model_peaks(right+near)
            self.assertEqual(reproduce_rep(make_q(priority=rank),peaks,{A:x,B:y},.6,FULL,EFF),A)

    def test_edge_missing_and_all_missing(self):
        C="2:2900:A:T"
        x,y,z=hit("06D",B,1e-6),hit("06B",A,2e-6),hit("06M",C,1e-9)
        calls={B:np.array([0,2]*4+[-1]*8),A:np.tile([0,2],8),C:np.array([-1]*8+[0,2]*4)}
        expected_candidate(x,4,2,1,(2,2,2,0),f"{A}=8,{B}=8,{C}=0",C+"=NO_COMMON_CALL")
        expected_candidate(y,1,3,1,(2,2,2,1),f"{A}=16,{B}=8,{C}=8")
        expected_candidate(z,4,2,1,(1,1,1,1),f"{A}=8,{B}=0,{C}=8",B+"=NO_COMMON_CALL")
        self.assertEqual(reproduce_rep(make_q(),H.model_peaks([x,z,y]),calls,.60,FULL,EFF),A)
        expected_candidate(x,4,1,1,(1,1,1,0),f"{B}=8,{C}=0",C+"=NO_COMMON_CALL")
        expected_candidate(z,4,1,1,(0,0,0,1),f"{B}=0,{C}=8",B+"=NO_COMMON_CALL")
        q=dict(make_q(priority=4),Rep_SNP=C,Rep_BP="2900")
        self.assertEqual(reproduce_rep(q,H.model_peaks([x,z]),calls,.6,FULL,EFF),C)

    def test_cross_chromosome_risk_and_missing(self):
        k="5:302:A:G"
        x=np.tile([0,2],8)
        row=dict(Rep_SNP=A,Anchor_CHR="5",Panel_N="16",Panel_r2="1.0",Observed_N="16",
                 Observed_r2="1.0",Status="WARN_INTERCHR_LD",Observed_Status="WARN_INTERCHR_LD")
        obs=np.ones(16,bool)
        self.assertEqual(cross_status(make_q(),{k},{k:row},{A:x,k:x},obs,.25),"WARN_INTERCHR_LD")
        with self.assertRaisesRegex(ValueError,"参照不完整"):
            cross_status(make_q(),{k},{},{A:x,k:x},obs,.25)
        row.update(Panel_r2="NA",Observed_r2="NA",Status="LD_PARTIAL_MISSING",Observed_Status="LD_PARTIAL_MISSING")
        self.assertEqual(cross_status(make_q(),{k},{k:row},{A:x,k:np.zeros(16)},obs,.25),"LD_PARTIAL_MISSING")


class Contract(unittest.TestCase):
    def test_strict_not_below_baseline_and_no_other_stages(self):
        for f in ("tests/07H_bench.yaml","tests/07H_trio.yaml","tests/07H_sxx.yaml","tests/07H_summary.yaml"):
            cfg=load_yaml(BASE/f)
            post=cfg["post_gwas"]
            enabled,params=post_sections(post,cfg["gwas"],["07H"])
            self.assertEqual(enabled,["07H"])
            models=params["07H"]["models"]
            self.assertEqual(set(post_parents("07H",params["07H"])),{"03E","06A","07B",*models})
            self.assertNotIn("06N",models)
            check_fusion("07H",params["07H"])
            for bad in [dict(models=[*models,"06N"]),dict(models=models+models),dict(Fusion_Rule="V0"),dict(strict_r2=1.1)]:
                with self.assertRaises(ValueError):
                    check_fusion("07H",{**params["07H"],**bad})
            post["robustness"]["strict_r2"]=.6
            post_sections(post,cfg["gwas"],["07H"])
            post["robustness"]["strict_r2"]=float(np.nextafter(.6,0))
            with self.assertRaisesRegex(ValueError,"低于"):
                post_sections(post,cfg["gwas"],["07H"])

    def test_models_even_when_no_regions(self):
        models={"06B":"GEMMA","06D":"discovery","06K":"RMVP_MLM","06L":"EMMAX_K",
                "06M":"RMVP_FARMCPU","06H":"BLINK","06I":"MLMM","06N":"BLUPmrMLM"}
        for traits in ({"a":{"N":"26"}},{"t07":{"N":"80"},"new":{"N":"77"}}):
            rows=[dict(Trait_ID=t,Step=s,N=plan["N"],Layer="EXPLORATORY" if s=="06N" else "MODEL",
                       Analysis=label,Status="NOT_CONVERGED" if s=="06N" else "OK",Hit_N="NA" if s=="06N" else "0")
                  for t,plan in traits.items() for s,label in reversed(models.items())]
            self.assertEqual(len(model_layers(rows,traits,FORMAL,["06N"])),len(traits)*len(models))
            for bad in (rows[1:],rows+[rows[0]],rows[:-1],rows[1:]+[dict(rows[0],Layer="MODEL")],
                        rows[:-1]+[dict(rows[-1],Step="06O")],rows[:-1]+[dict(rows[-1],N="66")]):
                with self.assertRaises(ValueError):
                    model_layers(bad,traits,FORMAL,["06N"])
        H.check_delivery({},FORMAL,[],[])

    def test_loo_duplicate_unknown_missing_and_wrong_count(self):
        row,data=evaluate()
        records=list(data.values())
        original={("PlantZ","Q7"):make_q()}
        for damaged in (records[:-1],records[:-1]+[records[1]],records[:-1]+[dict(records[-1],Model="06N")],
                        records[:-1]+[dict(records[-1],Trait_ID="other")]):
            with self.assertRaises(ValueError):
                H.check_delivery(original,FORMAL,[row],damaged)
        for changed in (dict(LOO_Tested=6),dict(Dependent_Models="NA"),dict(Rep_SNP="bad")):
            with self.assertRaises(ValueError):
                H.check_delivery(original,FORMAL,[dict(row,**changed)],records)


if __name__=="__main__":
    unittest.main()
