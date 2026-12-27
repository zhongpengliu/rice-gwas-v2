"""四个入口的交接和拒绝用例。任何异常都必须具有明确原因。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
import yaml
from tests.fixtures import example, intake, call, records, config
from common.files import receive
from common.settings import load_yaml


class InputChecks(TestCase):
    def case(self,**kw):
        folder=TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=root=Path(folder.name).resolve()/"relocated example"
        self.panel=root/"panels/lines/02_inputs"
        self.src=root/"studies/measure/02_inputs"
        self.ref=root/"references/refA"
        self.ids,_=example(root,**kw)
        return root

    def test_whole_input(self):
        for n,k,kind,fmt,groups in [(11,2,"vcf","xlsx",3),(21,4,"bcf","tsv",0),(17,1,"csi","csv",1)]:
            with self.subTest(fmt=fmt):
                root=self.case(n=n,k=k,kind=kind,fmt=fmt,groups=groups,quality=False,m=9)
                done=intake(root)
                tables=receive(root,done,"measure")
                linked=list(records(tables["sample_map"]))
                self.assertEqual([x["Sample_ID"] for x in linked],self.ids+["PhenoOnly","MetaOnly"])
                self.assertEqual([x["Match_Status"] for x in linked[-3:]],
                                 ["GENOTYPE_ONLY","PHENOTYPE_ONLY","METADATA_ONLY"])
                self.assertEqual([int(x["Phenotype_Row"]) for x in linked[:-3]],list(range(n,1,-1)))
                self.assertEqual(sum(int(x["Records"]) for x in records(tables["chromosomes"])),k*9)
                self.assertEqual(len(list(records(tables["sequences"]))),k+1)
                raw={x["Sample_ID"]:x["Raw"] for x in records(tables["matrix"])}
                self.assertEqual([raw[s] for s in self.ids[:5]],["#DIV/0!","3NA4","NA","0","=1+2"])
                if fmt=="xlsx":
                    flags={r["Reason"] for r in records(tables["cell_notes"])}
                    self.assertTrue({"FORMULA_UNEVALUATED","EXCEL_ERROR_DECLARED","ZERO_KEEP"}<=flags)
                self.assertIn("DP 未声明",(self.panel/"02B_r1/report.md").read_text())
                before=tables["sample_map"].read_bytes()
                call("02_inputs","04",root,"measure","r1","--reference-run","r1","--panel-run","r1",
                     "--trait-run","r1",fail="已停止")
                self.assertEqual(before,tables["sample_map"].read_bytes())
                p=tables["matrix"]
                p.write_bytes(p.read_bytes().replace(b"3NA4",b"3NA5"))
                with self.assertRaisesRegex(ValueError,"已改变"):
                    receive(root,done,"measure","matrix")

    def test_fai_and_unsafe_names(self):
        root=self.case(n=15,m=5)
        f=self.ref/"genome.fa.fai"
        parts=f.read_text().splitlines()
        v=parts[0].split("\t")
        v[2]=str(int(v[2])+1)
        parts[0]="\t".join(v)
        f.write_text("\n".join(parts)+"\n")
        call("02_inputs","01",root,"refA","bad",fail="FASTA")
        self.assertFalse((self.ref/"02A_bad/inputs.tsv").exists())
        call("02_inputs","01",root,"refA","../invalid",fail="invalid")
        other=self.ref/"new"
        (self.ref/"02A_link").symlink_to(other)
        call("02_inputs","01",root,"refA","link",fail="软链接")
        p=self.panel.parent/"panel.yaml"
        p.write_text(p.read_text()+"\npanel_id: lines\n")
        with self.assertRaisesRegex(ValueError,"重复"):
            load_yaml(p)

    def test_alias_collision_bad_ref_and_broken_index(self):
        root=self.case(n=9,m=5,k=2)
        call("02_inputs","01",root,"refA","a")
        p=self.panel.parent/"panel.yaml"
        d=yaml.safe_load(p.read_text())
        d["aliases"]["ctg1"]="Alt_scaffold_02"
        config(p,d)
        call("02_inputs","02",root,"lines","bad","--reference-run","a",fail="唯一对应")
        d["aliases"]["ctg1"]="Alt_scaffold_01"
        config(p,d)
        fa=self.ref/"genome.fa"
        old=fa.read_bytes()
        fa.write_bytes(old.replace(b"ACGT",b"CCGT",1))
        call("02_inputs","02",root,"lines","stale","--reference-run","a",fail="已改变")
        call("02_inputs","01",root,"refA","b")
        call("02_inputs","02",root,"lines","badref","--reference-run","b",fail="REF")
        fa.write_bytes(old)
        index=self.panel/"raw/a.vcf.gz.tbi"
        index.write_bytes(b"incorrect index")
        call("02_inputs","02",root,"lines","index","--reference-run","a",fail="index")

    def test_duplicate_rows_and_headers(self):
        root=self.case(n=11,m=6,k=2)
        f=self.src/"raw/measure.tsv"
        original=f.read_text()
        f.write_text(original+original.splitlines()[1]+"\n")
        call("02_inputs","03",root,"measure","d",fail="重复")
        f.write_text(original.replace("Height","SizeA"))
        call("02_inputs","03",root,"measure","h",fail="表头")
        f.write_text(original)
        t=self.src/"traits.tsv"
        t.write_text(t.read_text().replace("Direction","Diretion"))
        call("02_inputs","03",root,"measure","typo",fail="表头")

    def test_no_shared_materials(self):
        root=self.case(n=9,m=5,k=2)
        path=self.src/"raw/measure.tsv"
        lines=path.read_text().splitlines()
        path.write_text("\n".join([lines[0],*("Other"+line for line in lines[1:])])+"\n")
        done=intake(root)
        self.assertIn("LIMITED",(done/"report.md").read_text())
        rows=list(records(done/"sample_map.tsv"))
        self.assertEqual(len(rows),19)
        self.assertNotIn("MATCH",[r["Match_Status"] for r in rows])

    def test_truncation(self):
        root=self.case(n=11,m=6,k=2)
        v=self.panel/"raw/a.vcf.gz"
        v.write_bytes(v.read_bytes()[:-28])
        call("02_inputs","01",root,"refA","a")
        call("02_inputs","02",root,"lines","bad","--reference-run","a",fail="truncat")
