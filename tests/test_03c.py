"""03C 决策规则的纯模拟测试。仅使用临时表或内存中的虚构材料。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import unittest

import yaml

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE),str(BASE/"tests"),str(BASE/"03_genotype_qc"/"scripts")]
from importlib import import_module
select = import_module("03C_select")


def row(name,rec="REVIEW",miss=2,hq=80,shared=2,low=1):
    return dict(Sample_ID=name,VCF_Order="1",Subspecies="X",Core_Missing="0.02",Core_Het="0.01",
                Low_Background_Het="0.01",High_Quality_Called=str(hq),Shared_Missing="0.02",
                Review="",Recommendation=rec,Reason="SIMILAR_PRIORITY",Priority_Group="G001",
                Core_Missing_N=str(miss),Core_Sites="100",Low_Het_N=str(low),Low_Called="100",
                Shared_Missing_N=str(shared),Shared_Sites="100")


class Decisions(unittest.TestCase):
    def setUp(self):
        self.cfg = select.parameters(EXAMPLE)
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name)/"test.tsv"
        self.rows = {s:row(s) for s in ("z","b","a")}
        self.graph = {i:set(self.rows)-{i} for i in self.rows}

    def test_clique_rank_and_order(self):
        d,clusters = select.decide(self.rows,self.graph,self.cfg,{})
        self.assertEqual(list(d),["z","b","a"])
        self.assertEqual(clusters,[(["a","b","z"],"a")])
        self.assertEqual([r["Decision"] for r in d.values()],["HOLD","HOLD","KEEP"])
        self.assertTrue(all(r["Representative_ID"]=="a" for r in d.values()))
        rev = dict(reversed(list(self.rows.items())))
        self.assertEqual(select.decide(rev,self.graph,self.cfg,{}), (d,clusters))

    def test_all_ranking_fields(self):
        for key,number in [("Core_Missing_N","1"),("High_Quality_Called","99"),
                           ("Shared_Missing_N","1"),("Low_Het_N","0")]:
            with self.subTest(key=key):
                self.rows["z"]=row("z")
                self.rows["z"][key]=number
                self.assertEqual(select.decide(self.rows,self.graph,self.cfg,{})[1][0][1],"z")
        self.rows["a"].update(Shared_Sites="0",Shared_Missing_N="0")
        self.rows["z"]=row("z")
        self.assertEqual(select.decide(self.rows,self.graph,self.cfg,{})[1][0][1],"b")

    def test_nontransitive_chain(self):
        self.graph["z"].remove("a")
        self.graph["a"].remove("z")
        d,groups = select.decide(self.rows,self.graph,self.cfg,{})
        self.assertFalse(groups[0][1])
        self.assertTrue(all(r["Decision"]=="KEEP" and r["Decision_Reason"]=="CHAIN_REVIEW" for r in d.values()))
        self.cfg["similarity"]["incomplete_group_action"]="hold"
        d,_=select.decide(self.rows,self.graph,self.cfg,{})
        self.assertTrue(all(r["Decision"]=="HOLD" for r in d.values()))

    def test_hold_not_representative(self):
        self.rows["a"]=row("a","HOLD",miss=0)
        d,g=select.decide(self.rows,self.graph,self.cfg,{})
        self.assertEqual(g,[(["b","z"],"b")])
        self.assertEqual(d["a"]["Decision_Reason"],"QC_HOLD")

    def test_no_automatic_exclusion_by_warning(self):
        self.rows["a"]=row("a","WARN")
        d,g=select.decide(self.rows,{},self.cfg,{})
        self.assertFalse(g)
        self.assertTrue(all(r["Decision"]=="KEEP" for r in d.values()))
        self.cfg["quality"]["warning_action"]="hold"
        d,g=select.decide(self.rows,{},self.cfg,{})
        self.assertEqual(d["a"]["Decision"],"HOLD")

    def test_manual_keep_hold_exclude(self):
        self.path.write_text("Sample_ID\tDecision\tReason\nz\tEXCLUDE\tconfirmed\na\tKEEP\tdistinct\nb\tHOLD\tpending\n")
        manual=select.manual_choices(self.path,self.rows,self.cfg)
        d,g=select.decide(self.rows,self.graph,self.cfg,manual)
        self.assertFalse(g)
        self.assertEqual([r["Decision"] for r in d.values()],["EXCLUDE","HOLD","KEEP"])
        self.assertTrue(all(r["Decision_Source"]=="MANUAL" for r in d.values()))
        self.rows["a"]["Recommendation"]="HOLD"
        with self.assertRaisesRegex(ValueError,"绕过"):
            select.manual_choices(self.path,self.rows,self.cfg)

    def test_invalid_evidence(self):
        for body in ("","a\tKEEP\t","a\tKEEP\tok\na\tHOLD\tchanged","x\tKEEP\twrong",
                     "z\tEXCLUDE\t  ","z\tNORMAL\tnote"):
            self.path.write_text("Sample_ID\tDecision\tReason\n"+body+"\n")
            with self.subTest(body=body),self.assertRaises(ValueError):
                select.manual_choices(self.path,self.rows,self.cfg)

    def test_invalid_config(self):
        for group,key,value in [("quality","hold_on_03b_hold",False),("manual","require_reason",False),
                                ("similarity","required_scopes",[]),("similarity","required_scopes",["LD","LD"]),
                                ("similarity","required_scopes",["XX"]),("similarity","require_all_pairs",False),
                                ("similarity","representative_count",True),("representative","ranking",[]),
                                ("representative","ranking",[{"BAD":"asc"},{"Sample_ID":"asc"}])]:
            cfg=select.parameters(EXAMPLE)
            cfg[group][key]=value
            self.path.write_text(yaml.safe_dump({**select.policy.read_config(EXAMPLE),"selection":cfg}))
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):
                select.parameters(self.path)


if __name__=="__main__":
    unittest.main()
