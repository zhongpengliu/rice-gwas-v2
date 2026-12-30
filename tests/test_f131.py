"""v1.3.1 第一步。只用合成分型与临时清单，不访问研究面板或下游。"""
from importlib import import_module
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import sys
import unittest
import yaml

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE/"07_post_gwas/scripts"), str(BASE/"06_gwas/scripts")]
from common import files
from common.batches import Batch
from common.settings import load_yaml
from common.post import FORMAL, MAIN_EFFECTS, FUSION_RULE, POST, DEFAULTS, CONSENSUS_FILES, post_sections, post_parents
import region_logic as logic
import model_evidence as evidence
import supplementary as extra
consensus = import_module("07B_consensus")
CFG = DEFAULTS["07B"]
STRICT, EFFECTIVE = 0.0001, 0.001


def hit(step, pos, p=1e-5):
    return dict(c="3", key=f"3:{pos}:A:T", pos=pos, step=step, p=p, lod=None, qc="PASS")


def region(hits, calls, peff=EFFECTIVE):
    mask = np.ones(len(next(iter(calls.values()))), dtype=bool)
    records = logic.form_regions(hits, calls, mask, {}, {"3":300000}, CFG, STRICT, peff)
    q, = records
    q["counts"] = logic.counts(q["hits"], STRICT, peff)
    edges = {tuple(sorted((a,b))):logic.r2(calls[a],calls[b])[1]
             for a in calls for b in calls if a < b}
    consensus.grade(q, edges, "PASS", STRICT, peff, CFG)
    return q


class EvidenceRules(unittest.TestCase):
    def test_strict_and_effective(self):
        for a1, expected in [(1,2),(2,2),(3,1),(4,1)]:
            self.assertEqual(logic.tier((4,a1,4,0)), f"Tier {expected}")
        self.assertEqual(logic.decision((3,3,3,0),(3,3,3,0))[1], "STRICT_SINGLE_ONLY")
        for counts in [(4,0,4,0),(0,0,0,1),(0,0,0,2),(1,0,0,1)]:
            self.assertEqual(logic.tier(counts), "Tier 3")

    def test_tier2_uses_regional_a1_only(self):
        self.assertEqual(logic.decision((2,1,2,1),(1,0,1,0))[0], "Tier 2")
        self.assertEqual(logic.decision((2,0,2,1),(1,0,1,0))[0], "Tier 3")
        self.assertEqual(logic.decision((2,0,2,1),(0,0,0,1))[0], "Tier 3")
        self.assertEqual(logic.decision((2,0,2,1),(1,0,1,1))[0], "Tier 2")

    def test_ld_threshold_for_both_routes(self):
        for p, levels in [(STRICT/2,[2,1,1]),(STRICT,[3,2,2])]:
            for ld,level in zip([np.nextafter(.6,0),.6,np.nextafter(.6,1)],levels):
                a,b=hit("06B",1,p),hit("06M",2)
                q=dict(rep=a,leads={"06B":a,"06M":b},signal="SINGLE",
                       counts=logic.counts([a,b],STRICT,EFFECTIVE))
                edge={(a["key"],b["key"]):ld}
                consensus.grade(q,edge,"PASS",STRICT,EFFECTIVE,CFG)
                self.assertEqual(q["tier"],f"Tier {level}")

    def test_p_boundary_and_selection(self):
        for value, passed in [(np.nextafter(STRICT,0),True),(STRICT,False),(np.nextafter(STRICT,1),False)]:
            self.assertEqual(evidence.eligible("06M",{"P":str(value)},STRICT,EFFECTIVE,500)[0],passed)
        for value,passed in [(np.nextafter(EFFECTIVE,0),1),(EFFECTIVE,0),(np.nextafter(EFFECTIVE,1),0)]:
            self.assertEqual(logic.counts([hit("06D",5,value)],STRICT,EFFECTIVE)[2],passed)
            self.assertEqual(evidence.eligible("06H",{"P":str(value)},STRICT,EFFECTIVE,500)[0],bool(passed))
        self.assertFalse(evidence.eligible("06I",dict(P="1e-410",Selected="0"),STRICT,EFFECTIVE,500)[0])
        self.assertTrue(evidence.eligible("06I",dict(P="1e-410",Selected="1"),STRICT,EFFECTIVE,500)[0])
        self.assertEqual(logic.counts([hit("06B",1),hit("06B",2),hit("06M",3),hit("06N",4)],STRICT,EFFECTIVE),(1,1,1,1))

    def test_competing_peaks_80kb(self):
        for size in (32,68):
            x = np.tile([0,0,2,2],size//4)
            y = np.tile([0,2,0,2],size//4)
            for multi in (False,True):
                a=hit("06B",10000)
                near=[a,hit("06M",10020)] if multi else [a]
                far=[hit("06D",90000,.0003), hit("06L",90000,.0003)]
                if multi:
                    far.append(hit("06K",90030,.0002))
                calls={r["key"]: x if r in near else y for r in near+far}
                for group in (near+far,far+near,list(reversed(near+far))):
                    q=region(group,calls)
                    self.assertEqual(q["rep"]["key"],a["key"])
                    self.assertEqual(q["tier"],"Tier 1" if multi else "Tier 2")
                    self.assertEqual(q["rep"]["candidate"][0],1 if multi else 2)
                    self.assertEqual(far[0]["candidate"][0],3)

    def test_order_independent_exact_nominations(self):
        hits=[hit("06D",90),hit("06L",90,1e-8),hit("06B",70),hit("06M",5)]
        calls={r["key"]:np.array([0,2,0,2]) for r in hits}
        for group in permutations(hits):
            best, leads=logic.representative(group,calls,.6,STRICT,EFFECTIVE)
            self.assertEqual((best["pos"],best["step"],best["candidate"][:3]),(90,"06L",[1,4,2]))
            self.assertEqual(len(leads),4)
        best,_=logic.representative([hits[2],hits[3]],calls,.6,STRICT,EFFECTIVE)
        self.assertEqual(best["step"],"06B")

    def test_missing_edge_only_vs_all_missing(self):
        a,b,c=hit("06B",10),hit("06M",20),hit("06D",30)
        left=np.array([0,2]*4+[-1]*8)
        right=np.array([-1]*8+[0,2]*4)
        calls={a["key"]:left,b["key"]:np.array([0,2]*8),c["key"]:right}
        q=region([a,b,c],calls)
        self.assertEqual([h["candidate"][0] for h in (a,b,c)],[4,1,4])
        self.assertEqual((q["rep"]["step"],q["tier"]),("06M","Tier 1"))
        q=region([a,c],{a["key"]:left,c["key"]:right})
        self.assertEqual(q["tier"],"NOT_GRADED")
        self.assertIn("NO_COMMON_CALL",a["candidate"][-1])
        self.assertEqual(q["rep"]["candidate"][0],4)

    def test_summary_no_peff(self):
        a,b=hit("06B",5),hit("06M",10)
        q=region([a,b],{h["key"]:np.array([0,2]*6) for h in [a,b]},None)
        self.assertEqual((q["tier"],q["reason"]),("NOT_GRADED","SUMMARY_ONLY"))
        self.assertIsNone(q["rep"]["candidate"][5])
        self.assertIsNone(q["counts"][2])

    def test_no_exploratory_seeds(self):
        h=hit("06N",1,None)
        self.assertFalse(logic.is_seed(h,[h],100,STRICT))
        with self.assertRaisesRegex(ValueError,"探索"):
            logic.form_regions([h],{},[],{},{"3":1000},CFG,STRICT,EFFECTIVE)
        self.assertEqual(logic.form_regions([],{},[],{},{"3":100},CFG,STRICT,EFFECTIVE),[])

    def test_rejected_not_a_vote_or_anchor(self):
        bad=hit("06M",10)
        bad["qc"]="LOW_HOM_PANEL"
        q=region([bad],{bad["key"]:np.zeros(12)})
        self.assertEqual((q["tier"],q["reason"]),("Tier 3","LOW_HOM_PANEL"))
        self.assertEqual(q["counts"],(0,0,0,0))
        self.assertEqual(bad["candidate"][1],0)

    def test_qc_after_selection_never_changes_representative(self):
        a,b=hit("06B",5),hit("06M",30)
        calls={h["key"]:np.array([0,2]*8) for h in [a,b]}
        q=region([a,b],calls)
        for risk,level in (("WARN_INTERCHR_LD","Tier 3"),("LD_PARTIAL_MISSING","NOT_GRADED")):
            consensus.grade(q,{tuple(sorted(calls)):1.0},risk,STRICT,EFFECTIVE,CFG)
            self.assertEqual(q["tier"],level)
            self.assertIs(q["rep"],a)

class ComparisonRules(unittest.TestCase):
    def test_six_classes_and_counts(self):
        cases = [
            ({"06B":"HIT","06H":"NOT_IN_PANEL"}, "SHARED", 0, 5),
            ({}, "UNIQUE_CONFIRMED", 1, 6),
            ({"06I":"NOT_IN_PANEL","06H":"NOT_IN_PANEL"}, "PANEL_LIMITED", "NA", 4),
            ({"06B":"MAF","06K":"MODEL_COLLINEAR"}, "QC_LIMITED", "NA", 4),
            ({"06B":"NO_VALID_TEST"}, "MODEL_UNAVAILABLE", "NA", 5),
            ({"06B":"MAF","06H":"NOT_IN_PANEL","06D":"DISABLED"}, "MIXED_LIMITATION", "NA", 3)]
        for limits, status, unique, comparable in cases:
            states = {**dict.fromkeys(FORMAL,"TESTED_NEGATIVE"),**limits,"06M":"HIT"}
            row = extra.compare("06M",states)
            self.assertEqual((row[0],row[1],row[-1],row[-2]),(6,comparable,status,unique))
            self.assertEqual(row[2],int(status=="SHARED"))
            self.assertEqual(extra.compare("06N",states)[0],7)
        for step in ("06I","06H","06M"):
            self.assertEqual(extra.compare(step,dict.fromkeys(FORMAL,"TESTED_NEGATIVE"))[:3],[6,6,0])

    def test_missing_and_unknown_results(self):
        for states in ({},dict.fromkeys(FORMAL,"UNKNOWN")):
            with self.assertRaises(ValueError):
                extra.compare("06N",states)

    def test_model_layers(self):
        reports=[]
        for s in MAIN_EFFECTS:
            status="NOT_CONVERGED" if s=="06N" else "OK"
            evidence.replication(reports,"trait",s,"case",dict(N=81,Status=status),{},{},{})
        extra.check_layers(reports,"trait",MAIN_EFFECTS)
        self.assertEqual(reports[-1][1],"EXPLORATORY")
        for bad in (reports[:-1],reports+[reports[-1]]):
            with self.assertRaises(ValueError):
                extra.check_layers(bad,"trait",MAIN_EFFECTS)
        reports[-1][1]="MODEL"
        with self.assertRaises(ValueError):
            extra.check_layers(reports,"trait",MAIN_EFFECTS)

    def test_partner_states(self):
        a,b=hit("06N",5,None),hit("06K",7)
        q=dict(id="a",qc_flag="PASS",tier="Tier 2",hits=[])
        x=np.array([0,0,2,2]*3)
        calls={a["key"]:x}
        self.assertEqual(extra.partners(a,None,calls,.6)[-2],"NO_REGION")
        self.assertEqual(extra.partners(a,q,calls,.6)[-2],"NO_OTHER_REGIONAL_HIT")
        q["hits"]=[b]
        for y,status in [(x,"DIRECT_SUPPORT"),(np.zeros(12),"NO_COMPARABLE_PAIR"),
                         (np.tile([2,0,0,2],3),"BELOW_THRESHOLD")]:
            calls[b["key"]]=y
            self.assertEqual(extra.partners(a,q,calls,.6)[-2],status)


class PublicContract(unittest.TestCase):
    def test_cross_batch_interface_only(self):
        # 只核对公共参数和来源表。这里没有启动校正或其他下游程序。
        sources=[{"batch_id":"A","06A":"d1","07E":"e1","07F":"f1"}]
        params={"correction":{"source_runs":sources}}
        self.assertEqual(post_sections(params,None,["07G"])[1]["07G"],
                         {"source_runs":sources,"Fusion_Rule":"v1.3.1"})
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for first,second in [("V0","V0"),(FUSION_RULE,"V0"),(FUSION_RULE,FUSION_RULE)]:
                current=Batch.__new__(Batch)
                current.root,current.study,current.label,current.tracker=root,"S","test",None
                current.paths,current.rules,current.tables={},{},{}
                for step,rule in [("07E",first),("07F",second)]:
                    folder=root/"studies"/"S"/f"{step}_{first}_{second}"
                    folder.mkdir(parents=True)
                    files.finish(root,folder,"S",f"~~~yaml\nFusion_Rule: {rule}\n~~~",
                                 {"report":folder/"report.md"})
                    if rule!=FUSION_RULE:
                        with self.assertRaisesRegex(ValueError,"Fusion_Rule"):
                            current.attach(step,folder/"inputs.tsv")
                        break
                    current.attach(step,folder/"inputs.tsv")

    def test_mixed_release_in_a_single_table(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)/"panels"/"P"/"05F_s"
            folder.mkdir(parents=True)
            data=folder/"data.tsv"
            files.save(data,"X",[[1]])
            files.finish(Path(tmp),folder,"P","test",{"report":folder/"report.md","items":data})
            path=folder/"inputs.tsv"
            path.write_text(path.read_text().replace(files.RELEASE,"5.0.0",1))
            with self.assertRaisesRegex(ValueError,"发布版本"):
                files.manifest(folder,"P")

    def test_summary_cannot_offer_windows(self):
        cfg=load_yaml(BASE/"tests/07B_summary.yaml")
        for step in ("07C","07D"):
            with self.assertRaisesRegex(ValueError,"完整分级"):
                post_sections(cfg["post_gwas"],cfg["gwas"],[step])

    def test_injection_and_scope(self):
        for name in ("tests/07B_bench.yaml","tests/07B_summary.yaml","tests/07B_trio.yaml"):
            cfg=load_yaml(BASE/name)
            single, s=post_sections(cfg["post_gwas"],cfg["gwas"],["07B"])
            batch, b=post_sections(cfg["post_gwas"],cfg["gwas"],POST)
            self.assertEqual(single,batch)
            self.assertEqual(single,["07B"])
            self.assertEqual(s,b)
            self.assertEqual(s["07B"]["Fusion_Rule"],"v1.3.1")
            self.assertEqual("05H" in post_parents("07B",s["07B"]), s["07B"]["grading"]=="legacy")
            cfg["post_gwas"]["consensus"]["Fusion_Rule"]="V0"
            with self.assertRaises(ValueError):
                post_sections(cfg["post_gwas"],cfg["gwas"],["07B"])

    def test_missing_exploration_is_not_summary(self):
        cfg=load_yaml(BASE/"tests/07B_bench.yaml")
        cfg["gwas"]["blupmrmlm"]["enabled"]=False
        with self.assertRaisesRegex(ValueError,"06N"):
            post_sections(cfg["post_gwas"],cfg["gwas"],["07B"])

    def test_old_upstream_read_only(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for step in ("02A","02E","03E","04D","05F","05G","05H","05I","05J","06A","06M","07A","07B"):
                folder=root/"studies"/"Demo"/(step+"_mock")
                folder.mkdir(parents=True)
                with patch.object(files,"RELEASE","5.0.0"):
                    files.finish(root,folder,"Demo","old",{"report":folder/"report.md"})
                before=(folder/"inputs.tsv").read_bytes()
                if step=="07B":
                    with self.assertRaises(ValueError):
                        files.manifest(folder,"Demo")
                else:
                    self.assertEqual(files.receive(root,folder,"Demo")["report"],folder/"report.md")
                self.assertEqual(before,(folder/"inputs.tsv").read_bytes())

    def test_rule_and_attachment_required(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for i,(version,attach) in enumerate([("old",True),(FUSION_RULE,False),(FUSION_RULE,True)]):
                folder=root/"studies"/"Demo"/f"07B_mock{i}"
                folder.mkdir(parents=True)
                items={"report":folder/"report.md"}
                for name,filename in CONSENSUS_FILES.items():
                    if name=="supplementary" and not attach:
                        continue
                    items[name]=folder/filename
                    files.save(items[name],extra.COLUMNS if name=="supplementary" else ["Trait_ID"],[])
                cfg=dict(CFG,grading="summary",Fusion_Rule=version,extensions=[])
                files.finish(root,folder,"Demo","~~~yaml\n"+yaml.safe_dump(cfg)+"~~~",items)
                if i<2:
                    with self.assertRaises((OSError,ValueError)):
                        files.manifest(folder,"Demo")
                else:
                    self.assertEqual(set(files.manifest(folder,"Demo")),set(items))
                    items["supplementary"].write_text("broken")
                    with self.assertRaises(ValueError):
                        files.manifest(folder,"Demo")
                with self.assertRaises(FileExistsError):
                    files.fresh(folder)


if __name__=="__main__":
    unittest.main()
