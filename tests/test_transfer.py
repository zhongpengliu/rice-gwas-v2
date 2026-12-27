"""整批更换 ID、性状、路径与基因型格式。复用同一份 03/05，再检测不能复用的来源。"""
from pathlib import Path
import csv
import shutil
import tempfile
import unittest
from .fixtures import config,example,call,records,yaml

RID="Alt.assembly-03"
PID="test-set.4"
S1="field-A"
S2="field-B"


def new_inputs(root):
    ids=[f"B{i:04d}-r.1" for i in range(95)]
    ids[0:3]=["00007","7","NA"]
    example(root,n=95,k=4,m=75,fmt="csv",kind="csi",groups=4,seed=810,names_override=ids)
    panel=root/"panels"/PID
    ref=root/"references"/RID
    (root/"references/refA").rename(ref)
    (root/"panels/lines").rename(panel)
    for path,overrides in [(ref/"reference.yaml",dict(reference_id=RID,assembly="Assembly-B")),
                       (panel/"panel.yaml",dict(panel_id=PID,reference_id=RID))]:
        original=yaml.safe_load(path.read_text())
        config(path,dict(original,**overrides))
    (root/"studies/measure").rename(root/"studies"/S1)
    shutil.copytree(root/"studies"/S1,root/"studies"/S2)
    for study,column,k in [(S1,"新株高",1),(S2,"响应值",4)]:
        home=root/"studies"/study
        path=home/"study.yaml"
        fields=yaml.safe_load(path.read_text())
        fields.update(study_id=study,reference_id=RID,panel_id=PID,multi_min_observed=None)
        fields["phenotypes"]["id_column"]="材料号"
        config(path,fields)
        f=home/"02_inputs/raw/measure.csv"
        with f.open(newline="") as stream:
            rows=list(csv.reader(stream))
        with f.open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["材料号",column])
            for r in rows[1:]:
                writer.writerow([r[0],r[k]])
        table=home/"02_inputs/traits.tsv"
        top,*allrows=table.read_text().splitlines()
        decl=allrows[0].split("\t")
        decl[:4]=[column,study+".value",column,"Trait"+study]
        table.write_text(top+"\n"+"\t".join(decl)+"\n")
    return ids


def phenotype(root,s):
    call("02_inputs","03",root,s,"data")
    call("02_inputs","04",root,s,"matched","--reference-run","ref","--panel-run","gt","--trait-run","data")
    call("04_phenotype_qc","01",root,s,"num","--inputs-run","matched")
    call("04_phenotype_qc","02",root,s,"out","--observation-run","num")


class TestTransfer(unittest.TestCase):
    def test_change_every_id_and_reuse(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)/"next"
            ids=new_inputs(root)
            call("02_inputs","01",root,RID,"ref")
            call("02_inputs","02",root,PID,"gt","--reference-run","ref")
            call("03_genotype_qc","01",root,PID,"calls","--panel-run","gt")
            call("03_genotype_qc","02",root,PID,"pick","--calls-run","calls")
            call("03_genotype_qc","03",root,PID,"panel","--sample-run","pick","--hold-unresolved")
            call("05_population","01",root,PID,"pcs","--panel-run","panel")
            call("05_population","02",root,PID,"label","--structure-run","pcs","--skip-ancestry")
            call("05_population","03",root,PID,"copy","--structure-run","pcs","--ancestry-run","label","--standalone")
            panel=root/"panels"/PID
            snapshot={p:p.stat().st_mtime_ns for p in panel.rglob("*") if p.is_file()}
            for study in (S1,S2):
                phenotype(root,study)
                call("06_gwas","01",root,study,"start","--trait-run","out","--panel-run","copy")
                call("06_gwas","02",root,study,"fit","--input-run","start","--trait",study+".value")
                call("06_gwas","04",root,study,"loci","--association-run","fit")
                call("06_gwas","08",root,study,"release","--input-run","start","--region-run","loci")
                call("07_delivery","01",root,study,"result","--result-run","release","--simulation")
                call("07_delivery","02",root,study,"audit","--report-run","result")
                folder=root/"studies"/study
                rows=list(records(folder/"06_gwas/06A_start/phenotypes.tsv"))
                self.assertEqual([row["Sample_ID"] for row in rows],ids)
                self.assertEqual(list(rows[0]),["Sample_ID",study+".value"])
                self.assertEqual(rows[-1][study+".value"],"NA")
                if study==S1:
                    self.assertEqual(len(list(records(folder/"06_gwas/06D_loci/contrasts.tsv"))),6)
                self.assertEqual(next(records(folder/"07_delivery/07B_audit/checks.tsv"))["Result"],"PASS")
                self.assertEqual(snapshot,{p:p.stat().st_mtime_ns for p in panel.rglob("*") if p.is_file()})
            # 重新验收一个文件名、样本数、字节数相同，元数据已变化的虚拟面板。
            meta=panel/"02_inputs/samples.tsv"
            src=meta.read_text()
            meta.write_text(src.replace("Group1","GroupX"))
            self.assertEqual(meta.stat().st_size,len(src.encode()))
            call("02_inputs","02",root,PID,"changed","--reference-run","ref")
            call("02_inputs","04",root,S2,"other","--reference-run","ref","--panel-run","changed","--trait-run","data")
            call("04_phenotype_qc","01",root,S2,"new","--inputs-run","other")
            call("04_phenotype_qc","02",root,S2,"new","--observation-run","new")
            call("06_gwas","01",root,S2,"mismatch","--trait-run","new","--panel-run","copy",fail="来源不一致")
