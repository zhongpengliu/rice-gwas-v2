"""端到端与故障模拟。只在临时目录生成小面板，每个破坏性用例都操作独立的模拟副本。"""
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import csv
import gzip
import io
import random
import shutil
import sys
import unittest

import pysam
import yaml

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE),str(BASE/"tests"),str(BASE/"03_genotype_qc"/"scripts")]
from common import files
import test_genotype
from importlib import import_module
calls = import_module("03A_calls")
samples = import_module("03B_samples")
select = import_module("03C_select")
sites = import_module("03D_sites")
export = import_module("03E_export")

OWNER = "Batch_Z"


def synthetic(root,meta=True,drop_second=False,mixed=False):
    """参考编号逆序、VCF 别名、乱序元数据、相同原 SNP ID、低质量分型、非核心位点恢复。"""
    rng=random.Random(232)
    ids=["X_01","001","1","NA","A_B_C",*[f"b{i:03d}" for i in range(91)]]
    lines=[]
    for chrom,seq in (("lg01","ACGTACTTGACA"),("alt2","AAAAAA")):
        for pos,base in enumerate(seq,1):
            gt=[rng.choice(["0/0:14:45","1|1:12:33"]) for _ in ids]
            # 只有 13 个左右的核心位点，随机二进制有偶然重码风险。
            # 用 7 个有效位点编码 0..95，仅显式指定的一对共享完整模式。
            bit = pos-8 if chrom=="lg01" else pos+4
            if not drop_second and 0<=bit<7:
                gt=["1|1:12:33" if (i>>bit)&1 else "0/0:14:45" for i in range(len(ids))]
            gt[0]=gt[1]
            gt[-6:]=["0/0:2:30"]*6
            if chrom=="lg01":
                if pos==1:
                    gt[-10:]=["./.:.:."]*10
                if pos==2:
                    for j in range(9,30,3):
                        gt[j]="1/1:4:9"
                if pos==3:
                    gt=["0/0:10:24"]*len(ids)
                if pos==4:
                    gt=["0/0:10:30"]*len(ids)
                    gt[5]="1/1:10:30"
                if pos==5:
                    gt[24:36]=["1|0:10:30"]*12
                    if mixed:
                        # 该位点进入 Core 和 Shared，因组内杂合率过高不参与 LD 剪枝。
                        gt[0]="0/0:12:32"
                        gt[1]="1/1:12:32"
                if pos==6:
                    gt=["./.:.:."]*len(ids)
                if pos==7:
                    gt[0]="0/0:2:20"
                    gt[4]="1|0:3:10"
            elif drop_second:
                gt=["0/0:10:12"]*len(ids)
            lines.append(test_genotype.line(pos,base,"C" if base!="C" else "T",gt,name=chrom))
    def reverse_ref(path):
        make(path)
        (path/"map").write_text("scaf-A\t2\nalt2\t1\n")
    make=test_genotype.make_reference
    with patch.object(test_genotype,"make_reference",reverse_ref):
        panel=test_genotype.fixture(root,lines,ids,meta=meta,release="2.2.0")
    with patch.object(files,"RELEASE","2.3.0"):
        calls.run(root,OWNER,"masked","raw3",jobs=2,config=EXAMPLE)
    params=samples.parameters(EXAMPLE)
    params["identity"]["min_shared_snps"]=2
    config=root/"source.yaml"
    config.write_text(yaml.safe_dump({**samples.policy.read_config(EXAMPLE),**params}))
    with patch.object(files,"RELEASE","2.3.1"):
        samples.run(root,OWNER,"assessed","masked",config,1)
    return panel,ids


def resign(root,folder,key):
    # 模拟内容本身出错但已按这份错误内容登记的表，检查语义层是否也会拦截。
    path=folder/"inputs.tsv"
    rows=list(files.records(path))
    for r in rows:
        if r["Name"]==key:
            f=root/r["Path"]
            r.update(Bytes=str(f.stat().st_size),Content_ID=files.content(f))
    with path.open("w") as f:
        writer=csv.DictWriter(f,delimiter="\t",fieldnames=files.COLUMNS,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compressed(path):
    with gzip.open(path,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


class Interfaces(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        template=TemporaryDirectory()
        cls.addClassCleanup(template.cleanup)
        cls.template=Path(template.name).resolve()
        with redirect_stdout(io.StringIO()):
            panel,cls.ids=synthetic(cls.template)
            # 不保留模拟原件，后续只依赖已通过的 03A、03B。
            (panel/"calls.vcf.gz").rename(panel/"renamed.synthetic")
            select.run(cls.template,OWNER,"choice","assessed",config=EXAMPLE)
            sites.run(cls.template,OWNER,"filtered","choice",jobs=2,config=EXAMPLE)

    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name).resolve()/"copy"
        shutil.copytree(self.template,self.root)
        self.p=self.root/"panels"/OWNER
        self.a=self.p/"03A_masked"
        self.b=self.p/"03B_assessed"
        self.c=self.p/"03C_choice"
        self.d=self.p/"03D_filtered"
        self.e=self.p/"03E_panel"

    def apply(self):
        export.run(self.root,OWNER,"panel","filtered")
        return files.receive(self.root,self.e,OWNER)

    def test_cross_version_selection(self):
        labels=files.unique(files.records(self.c/"decisions.tsv"),"Sample_ID")
        self.assertEqual(list(labels),self.ids)
        self.assertEqual(labels["X_01"]["Representative_ID"],"001")
        self.assertEqual(labels["001"]["Decision"],"KEEP")
        self.assertTrue(all(labels[i]["Decision"]=="HOLD" for i in self.ids[-6:]))
        self.assertNotIn("untyped",labels)
        self.assertFalse(self.e.exists())
        self.assertEqual((self.c/"keep.txt").read_text().splitlines(),self.ids[1:-6])

    def test_recovered_site_and_group_thresholds(self):
        records=compressed(self.d/"sites.tsv.gz")
        self.assertEqual(len(records),18)
        self.assertEqual(records[0]["VCF_Chrom"],"alt2")
        bypos={int(r["POS"]):r for r in records if r["VCF_Chrom"]=="lg01"}
        self.assertEqual((bypos[1]["Status"],bypos[1]["Missing_N"]),("KEEP","4"))
        self.assertEqual(bypos[2]["Reason"],"GROUP_MISSING")
        self.assertEqual(bypos[2]["Missing_N"],"7")
        self.assertIn("LOW_MAF",bypos[3]["Reason"])
        self.assertIn("FEW_HOM",bypos[4]["Reason"])
        self.assertEqual(bypos[5]["Reason"],"HIGH_HET")
        self.assertIn("NO_CALLS",bypos[6]["Reason"])
        self.assertEqual(len(compressed(self.d/"keep_sites.tsv.gz")),13)
        sensitivity=list(files.records(self.d/"sensitivity.tsv"))
        off=next(r for r in sensitivity if r["Value"]=="OFF")
        self.assertEqual(off["Kept"],"14")

    def test_full_panel(self):
        paths=self.apply()
        self.assertEqual(len(list(self.e.iterdir())),8)
        with pysam.VariantFile(str(paths["vcf"])) as v:
            self.assertEqual(list(v.header.contigs),["alt2","lg01"])
            self.assertEqual(list(v.header.samples),self.ids[1:-6])
            r,=list(v.fetch("lg01",6,7))
            with pysam.FastaFile(str(self.root/"references/Ref/ref.fa")) as ref:
                self.assertEqual(r.ref,ref.fetch("scaf-A",6,7))
            self.assertEqual(r.id,"2:7:T:C")
            self.assertTrue(r.samples["A_B_C"].phased)
            self.assertEqual(r.samples["A_B_C"]["GT"],(1,0))
            self.assertEqual(r.samples["A_B_C"]["DP"],3)
            self.assertEqual(r.samples["A_B_C"]["GQ"],10)
            self.assertEqual(len(list(v.fetch("lg01",1,6))),0)
        checks=list(files.records(paths["checks"]))
        self.assertEqual(sum(int(r["Missing_N"]) for r in checks if r["Type"]=="SAMPLE"),4)
        self.assertEqual([r["Chrom_ID"] for r in checks[:2]],["1","2"])
        self.assertEqual(len(set(r.split()[1] for r in paths["bim"].read_text().splitlines())),13)
        self.assertFalse(any(p.name.startswith("04") for p in self.p.iterdir()))

    def test_no_overwrite(self):
        self.e.mkdir()
        (self.e/"user_data").write_text("existing")
        for func,run,src in [(select.run,"choice","assessed"),(sites.run,"filtered","choice"),
                             (export.run,"panel","filtered")]:
            with self.assertRaises(FileExistsError):
                func(self.root,OWNER,run,src)
        self.assertEqual((self.e/"user_data").read_text(),"existing")

    def test_manual_and_new_run(self):
        (self.p/"verified.tsv").write_text("Sample_ID\tDecision\tReason\nX_01\tKEEP\tdistinct\nNA\tEXCLUDE\tconfirmed\n")
        select.run(self.root,OWNER,"new","assessed",evidence="verified.tsv",config=EXAMPLE)
        rows=files.unique(files.records(self.p/"03C_new/decisions.tsv"),"Sample_ID")
        self.assertEqual(rows["X_01"]["Decision"],"KEEP")
        self.assertEqual(rows["NA"]["Decision"],"EXCLUDE")
        self.assertEqual(rows["NA"]["Decision_Source"],"MANUAL")
        self.assertNotIn("X_01",(self.c/"keep.txt").read_text().splitlines())
        self.assertFalse((self.p/"03D_new").exists())
        with self.assertRaises(ValueError):
            select.run(self.root,OWNER,"bad","assessed",evidence="../verified.tsv",config=EXAMPLE)

    def test_03c_reads_no_bcfs(self):
        (self.a/"calls").rename(self.a/"not_available")
        select.run(self.root,OWNER,"new","assessed",config=EXAMPLE)
        self.assertEqual((self.p/"03C_new/keep.txt").read_bytes(),(self.c/"keep.txt").read_bytes())
        with self.assertRaisesRegex(ValueError,"文件缺失"):
            sites.run(self.root,OWNER,"bad","new",config=EXAMPLE)

    def test_pairs_duplicated(self):
        path=self.b/"pairs.tsv.gz"
        with gzip.open(path,"rt") as f:
            lines=f.readlines()
        lines[2]=lines[1]
        with gzip.open(path,"wt") as f:
            f.writelines(lines)
        resign(self.root,self.b,"pairs")
        with self.assertRaisesRegex(ValueError,"配对缺失"):
            select.run(self.root,OWNER,"bad","assessed",config=EXAMPLE)

    def test_mismatched_keep(self):
        path=self.c/"keep.txt"
        path.write_text("\n".join(reversed(path.read_text().splitlines()))+"\n")
        resign(self.root,self.c,"keep")
        with self.assertRaisesRegex(ValueError,"错序"):
            sites.run(self.root,OWNER,"bad","choice",config=EXAMPLE)

    def test_changed_content(self):
        path=self.b/"review.tsv"
        path.write_text(path.read_text().replace("REVIEW","xxxxxx",1))
        with self.assertRaisesRegex(ValueError,"交接内容已改变"):
            select.run(self.root,OWNER,"bad","assessed",config=EXAMPLE)

    def test_invalid_source(self):
        table=self.b/"inputs.tsv"
        table.write_text(table.read_text().replace("2.3.1","2.3.0"))
        with self.assertRaisesRegex(ValueError,"发布版本"):
            select.run(self.root,OWNER,"bad","assessed",config=EXAMPLE)

    def test_malformed_site_list(self):
        path=self.d/"keep_sites.tsv.gz"
        with gzip.open(path,"rt") as f:
            lines=f.readlines()
        lines[1]=lines[1].replace("\tA\t","\tC\t")
        with gzip.open(path,"wt") as f:
            f.writelines(lines)
        resign(self.root,self.d,"keep_sites")
        with self.assertRaisesRegex(ValueError,"等位基因"):
            self.apply()
        self.assertFalse((self.e/"inputs.tsv").exists())

    def test_serial_parallel_same(self):
        sites.run(self.root,OWNER,"serial","choice",jobs=1,config=EXAMPLE)
        for name in ("sites.tsv.gz","keep_sites.tsv.gz"):
            self.assertEqual(compressed(self.p/"03D_serial"/name),compressed(self.d/name))
        for name in ("chromosomes.tsv","sensitivity.tsv"):
            self.assertEqual((self.p/"03D_serial"/name).read_bytes(),(self.d/name).read_bytes())

    def test_subprocess_failure(self):
        with patch.object(calls,"BCFTOOLS",Path("/bin/false")),self.assertRaises(ValueError):
            list(sites.blocks(self.a/"calls/Chr1.bcf",self.ids))

    def test_broken_bed(self):
        original=export.write_bed
        def faulty(out,*args):
            original(out,*args)
            with (out/"panel.bed").open("r+b") as bed:
                bed.seek(3)
                first=bed.read(1)[0]
                bed.seek(3)
                bed.write(bytes([first^1]))
        with patch.object(export,"write_bed",faulty),self.assertRaisesRegex(ValueError,"分型不符"):
            self.apply()
        self.assertFalse((self.e/"inputs.tsv").exists())


    def test_incomplete_priority_evidence(self):
        root=self.root/"mixed"
        panel,_=synthetic(root,mixed=True)
        edge=compressed(panel/"03B_assessed/pairs.tsv.gz")[0]
        self.assertEqual([edge[k+"_Evidence"] for k in ("LD","Core","Shared")],["PRIORITY","OK","OK"])
        select.run(root,OWNER,"mixed","assessed",config=EXAMPLE)
        self.assertEqual((panel/"03C_mixed/keep.txt").read_text().splitlines()[:2],["X_01","001"])

    def test_invalid_pair_evidence(self):
        path=self.b/"pairs.tsv.gz"
        with gzip.open(path,"rt") as f:
            lines=f.readlines()
        lines[1]=lines[1].replace("PRIORITY","OK",1)
        with gzip.open(path,"wt") as f:
            f.writelines(lines)
        resign(self.root,self.b,"pairs")
        with self.assertRaisesRegex(ValueError,"证据分级"):
            select.run(self.root,OWNER,"bad","assessed",config=EXAMPLE)

    def test_no_sites(self):
        cfg=sites.validate(sites.policy.parameters(EXAMPLE,"03D"))
        cfg["min_homozygotes"]=44
        cfg["min_maf"]=0.5
        cfg["max_heterozygosity"]=0
        cfg["max_missing"]=0
        param=self.root/"zero.yaml"
        cfg.pop("population_type")
        param.write_text(yaml.safe_dump({**sites.policy.read_config(EXAMPLE),"sites":cfg}))
        with self.assertRaisesRegex(ValueError,"没有合格 SNP"):
            sites.run(self.root,OWNER,"empty","choice",param)
        self.assertFalse((self.p/"03D_empty/inputs.tsv").exists())
        self.assertTrue((self.p/"03D_empty/sensitivity.tsv").is_file())

    def test_no_samples(self):
        evidence=self.p/"hold.tsv"
        evidence.write_text("Sample_ID\tDecision\tReason\n"+"".join(i+"\tHOLD\treview\n" for i in self.ids))
        with self.assertRaisesRegex(ValueError,"没有可保留"):
            select.run(self.root,OWNER,"none","assessed",evidence=evidence.name,config=EXAMPLE)
        self.assertFalse((self.p/"03C_none/inputs.tsv").exists())

    def test_other_panels_rejected(self):
        with self.assertRaises(ValueError):
            select.previous(self.root,"Another","03B",self.b/"inputs.tsv")
        with self.assertRaises(ValueError):
            select.previous(self.root,OWNER,"03A",self.b/"inputs.tsv")

    def test_broken_index(self):
        path=self.a/"calls/Chr1.bcf.csi"
        path.write_bytes(path.read_bytes()[:-1])
        with self.assertRaisesRegex(ValueError,"交接内容已改变"):
            self.apply()
        self.assertFalse((self.e/"inputs.tsv").exists())

    def test_no_sample_groups_and_empty_contig(self):
        root=self.root/"independent"
        panel,ids=synthetic(root,meta=False,drop_second=True)
        select.run(root,OWNER,"c","assessed",config=EXAMPLE)
        kept=(panel/"03C_c/keep.txt").read_text().splitlines()
        self.assertIn(ids[0],kept)
        self.assertIn(ids[1],kept)
        sites.run(root,OWNER,"d","c",jobs=1,config=EXAMPLE)
        self.assertTrue(all(r["Max_Group_Missing"]=="NA" for r in compressed(panel/"03D_d/sites.tsv.gz")))
        export.run(root,OWNER,"e","d")
        checks=list(files.records(panel/"03E_e/format_check.tsv"))
        self.assertEqual(checks[0]["Format_Status"],"NO_SITES")
        self.assertEqual(checks[0]["CSI_Probes"],"0")
        self.assertEqual(checks[1]["Format_Status"],"PASS")


class BlockPanel(unittest.TestCase):
    def test_single_group_many_blocks(self):
        """一条非标准名称染色体，序列横跨多个读块，独立从矩阵核对 03D 每条去留和 03E 逐格数据。"""
        import numpy as np
        from simulate_03B import build

        def vary(t):
            rng=np.random.default_rng(2325)
            t[:]=rng.integers(0,2,size=t.shape,dtype=np.int8)*2
            t[0,::11,:17]=1
            t[0,1::11,:16]=-1
            t[0,2::11,:]=0
            t[0,2::11,5:9]=2
            t[0,3::11,:9]=1
            t[0,4::11,:8]=-1
            t[0,5::11,:]=0
            t[0,5::11,2:11]=2
            t[:,:,8]=-1

        with TemporaryDirectory() as tmp:
            root=Path(tmp).resolve()
            ids,truth,p=build(root,120,1,21123,vary)
            (p/"samples.tsv").write_text("Sample_ID\tSubspecies\n"+"".join(i+"\tsingle\n" for i in ids[::-1]))
            test_genotype.reference.run(root,"Demo","a")
            test_genotype.genotype.run(root,"Synthetic","b","Demo@a")
            calls.run(root,"Synthetic","one","b",config=EXAMPLE)
            samples.run(root,"Synthetic","two","one",config=EXAMPLE)
            select.run(root,"Synthetic","three","two",config=EXAMPLE)
            keep=(p/"03C_three/keep.txt").read_text().splitlines()
            self.assertEqual(keep,[i for j,i in enumerate(ids) if j!=8])
            sites.run(root,"Synthetic","four","three",jobs=2,config=EXAMPLE)
            export.run(root,"Synthetic","five","four")
            matrix=np.delete(truth[0],8,axis=1)
            n=matrix.shape[1]
            ref,het,alt=[(matrix==k).sum(axis=1) for k in (0,1,2)]
            called=ref+het+alt
            passed=((n-called)*10<=n)&(np.minimum(ref,alt)>=3)&(het*10<=called)
            passed&=(np.minimum(2*ref+het,2*alt+het)*10>=called)
            pos=(np.flatnonzero(passed)+1).tolist()
            self.assertEqual([int(r["POS"]) for r in compressed(p/"03D_four/keep_sites.tsv.gz")],pos)
            with pysam.VariantFile(str(p/"03E_five/panel.vcf.gz")) as f:
                for r,j in zip(f,pos,strict=True):
                    self.assertEqual(r.pos,j)
                    cells=str(r).strip().split("\t")[9:]
                    obs=[{"0/0":0,"1|0":1,"0/1":1,"1/1":2,"./.":-1}[x[:3]] for x in cells]
                    self.assertEqual(obs,matrix[j-1].tolist())
            print("PASS 单群跨块",len(keep),len(pos),len(keep)*len(pos))


if __name__=="__main__":
    unittest.main()
