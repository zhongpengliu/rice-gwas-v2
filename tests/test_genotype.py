"""03A 模拟验收。所有输入在临时目录内合成，不读取用户面板或表型。"""
from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam
import pysam.bcftools
import yaml

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE), str(BASE/"tests"), str(BASE/"03_genotype_qc"/"scripts")]
from test_inputs import config, make_reference, reference, genotype
from native import launch
from common import files
from common.files import receive, records
from importlib import import_module
calls = import_module("03A_calls")

IDS = ["001", "S_04_7", "3", "NA", "T5"]
GOOD = "0/1:5:18"
FMT = "GT:DP:GQ"


def line(pos, ref, alt, values, *, name="lg01", filt="PASS", fmt=FMT, info="."):
    return "\t".join([name,str(pos),"id_"+str(pos),ref,alt,"40",filt,info,fmt,*values])


def example():
    return [
        line(1,"A","T",["0|1:3:10","1/1:2:60","0/0:10:9","1/0:2:9","1|0:4:50"],info="AC=5;AN=10"),
        line(2,"C","T",[GOOD]*5,filt="."),
        line(3,"G","A,T",[GOOD]*5),
        line(4,"T","A",[GOOD]*5,filt="Low"),
        line(5,"AC","A",[GOOD]*5),
        line(7,"T","A",["./.:.:.","0/.:2:31",".|1:4:28","1/1:.:36","1/0:5:."]),
        line(8,"T","C",["0/0:3"]*5,fmt="GT:DP"),
        line(12,"A","G",[".", "0/0:4:10","1/0:5:40","1/1:4:28","./.:5:."]),
        line(3,"A","T",["."]*5,name="alt2",fmt="GT"),
        line(6,"A","C",[GOOD]*5,name="alt2"),
        line(2,"A","C",[GOOD]*5,name="extra"),
    ]


def fixture(root, lines, ids=IDS, kind="tbi", meta=True, large=False, no_header="", release=None):
    ref, panel = root/"references/Ref", root/"panels/Batch_Z"
    make_reference(ref)
    panel.mkdir(parents=True)
    ext = ".bcf" if kind == "bcf" else ".vcf.gz"
    path = panel/("calls"+ext)
    config(panel/"panel.yaml", genotype=path.name, aliases={"lg01":"scaf-A"})
    if meta:
        rows = [f"{s}\tg{i%3}" for i,s in enumerate(reversed(ids))]
        (panel/"samples.tsv").write_text("Sample_ID\tSubspecies\n"+"\n".join(rows)+"\nuntyped\tgroup4\n")
    header = ["##fileformat=VCFv4.2","##contig=<ID=lg01,length=12>","##contig=<ID=alt2,length=6>",
              "##contig=<ID=extra,length=5>",'##FILTER=<ID=Low,Description="reject">',
              '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
              '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">']
    for key in ["DP","GQ"]:
        if key != no_header:
            header.append(f'##FORMAT=<ID={key},Number=1,Type=Integer,Description="{key}">')
    if large:
        header.extend("##comment="+str(i)+"_"+"x"*180 for i in range(2200))
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(ids))
    raw = panel/"source.vcf"
    raw.write_text("\n".join(header+lines)+"\n")
    if kind == "bcf":
        pysam.bcftools.view("-Ob","-o",str(path),str(raw),catch_stdout=False)
        pysam.bcftools.index("-c",str(path),catch_stdout=False)
    else:
        pysam.tabix_compress(str(raw),str(path))
        pysam.tabix_index(str(path),preset="vcf",csi=kind=="csi")
    with patch.object(files,"RELEASE",release or files.RELEASE):
        reference.run(root,"Ref","ref5")
        genotype.run(root,"Batch_Z","raw3","Ref@ref5")
    return panel


class GenotypeTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.panel = self.root/"panels/Batch_Z"
        self.out = self.panel/"03A_mask1"

    def run_step(self, **options):
        options.setdefault("config", EXAMPLE)
        calls.run(self.root,"Batch_Z","mask1","raw3",**options)

    def reject(self, exception=ValueError, **options):
        with self.assertRaises(exception):
            self.run_step(**options)
        self.assertFalse((self.out/"inputs.tsv").exists())

    def stats(self):
        return {r["VCF_Chrom"]:r for r in records(self.out/"calls.tsv")}

    def read(self, index=1):
        file = self.out/"calls"/f"Chr{index}.bcf"
        with pysam.VariantFile(str(file)) as v:
            return list(v.header.samples), list(v.fetch())

    def test_legacy_handoff_phase_and_counts(self):
        fixture(self.root,example(),release="2.2.0")
        self.run_step(jobs=2)
        stats = self.stats()
        self.assertEqual(stats["extra"]["Status"],"NON_TARGET")
        self.assertEqual(stats["lg01"]["Reference_Chrom"],"scaf-A")
        self.assertEqual(stats["lg01"]["Records"],"8")
        self.assertEqual([int(stats["lg01"][k]) for k in calls.COUNTERS[:15]],
                         [8, 2, 1, 1, 4, 2, 3, 2, 7, 1, 1, 1, 5, 1, 6])
        self.assertEqual(stats["alt2"]["Original_Missing"],"5")
        ids, sites = self.read()
        self.assertEqual(ids,IDS)
        self.assertEqual([r.pos for r in sites],[1,7,8,12])
        expected = [["0|1","./.","./.","./.","1|0"],["./."]*5,["./."]*5,
                    ["./.","0/0","1/0","1/1","./."]]
        for site,truth in zip(sites,expected,strict=True):
            cells = str(site).rstrip().split("\t")[9:]
            self.assertEqual([s.split(":")[0] for s in cells],truth)
            self.assertEqual(list(site.info),[])
            self.assertEqual(list(site.filter),["PASS"])
        self.assertEqual(sites[0].samples[IDS[1]]["DP"],2)
        self.assertEqual(sites[0].samples[IDS[2]]["GQ"],9)
        version = {r["Release"] for r in records(self.out/"inputs.tsv")}
        self.assertEqual(version,{files.RELEASE})
        self.assertEqual(len(receive(self.root,self.out,"Batch_Z")),9)
        self.assertFalse(list(self.panel.glob("03B*")))
        self.assertIn("Ref@ref5",(self.out/"report.md").read_text())

    def test_bcf_no_metadata_and_different_cutoffs(self):
        fixture(self.root,example(),kind="bcf",meta=False)
        cfg = calls.parameters(EXAMPLE)
        cfg["calls"].update(min_dp=2,min_gq=9,filter_pass_only=False)
        config(self.root/"test.yaml",**{**calls.policy.read_config(EXAMPLE),**cfg})
        self.run_step(config=self.root/"test.yaml")
        _, rows = self.read()
        self.assertEqual([r.pos for r in rows],[1,2,7,8,12])
        self.assertEqual(list(rows[1].filter),[])
        self.assertEqual([x["GT"] for x in rows[0].samples.values()],[(0,1),(1,1),(0,0),(1,0),(1,0)])
        self.assertEqual(self.stats()["lg01"]["Called"],"13")

    def test_csi_large_header_odd_sample_count_and_empty_chromosome(self):
        ids = [f"plant_{j:03d}" for j in range(37)]
        fixture(self.root,[line(1,"A","G",[GOOD]*37)],ids,kind="csi",large=True)
        self.run_step(jobs=3)
        self.assertEqual(self.read()[0],ids)
        self.assertEqual(self.stats()["lg01"]["Probes"],"1")
        self.assertEqual(self.stats()["alt2"]["Status"],"NO_RECORDS")
        self.assertFalse((self.out/"calls/Chr2.bcf").exists())

    def test_long_bcf_header_first_record(self):
        # 生成一个跨多个 BGZF 块的样本表头，回归旧版首条记录定位问题。
        rand = random.Random(230)
        ids = [f"s{j}_{rand.getrandbits(256):064x}" for j in range(3073)]
        fixture(self.root,[line(1,"A","T",[GOOD]*len(ids)),line(9,"G","C",[GOOD]*len(ids))],
                ids,meta=False)
        self.run_step()
        with pysam.VariantFile(str(self.out/"calls/Chr1.bcf")) as stream:
            self.assertGreater(stream.tell() >> 16,0)
            self.assertEqual(list(stream.header.samples),ids)
            first, = stream.fetch("lg01",0,1)
            self.assertEqual(first.pos,1)
            self.assertEqual(first.samples[ids[-1]]["GT"],(0,1))

    def test_no_eligible_on_one_chromosome(self):
        fixture(self.root,[line(2,"C","G",[GOOD]),line(1,"A","TA",[GOOD],name="alt2")],ids=["X"])
        self.run_step()
        self.assertEqual(self.stats()["alt2"]["Status"],"NO_ELIGIBLE_SNP")
        self.assertEqual(len(list((self.out/"calls").iterdir())),2)

    def test_reject_all_filtered(self):
        fixture(self.root,[line(2,"C","G",[GOOD]*5,filt="Low")])
        self.reject()

    def test_no_quality_definition(self):
        fixture(self.root,[line(2,"C","G",["1/1:3"]*5,fmt="GT:DP")],no_header="GQ")
        self.reject()

    def test_no_quality_values(self):
        fixture(self.root,[line(2,"C","G",["1/1:3:."]*5)])
        self.reject()

    def test_quality_missing_takes_precedence_over_low_value(self):
        fixture(self.root,[line(1,"A","G",[GOOD,"0/0:1:.","1/0:.:1","0/1:.:.","0/1:0:0"])])
        self.run_step()
        row = self.stats()["lg01"]
        self.assertEqual([int(row[k]) for k in calls.CATEGORIES],[0,0,3,0,0,1,1])
        self.assertEqual((row["Missing_DP"],row["Missing_GQ"]),("2","2"))

    def test_entirely_missing(self):
        fixture(self.root,[line(1,"A","G",["./.:.:."]*5)])
        self.reject()

    def test_refuse_duplicate_position(self):
        fixture(self.root,[line(1,"A","T",[GOOD]*5),line(1,"A","G",[GOOD]*5)])
        self.reject(subprocess.CalledProcessError)

    def test_bad_ploidy(self):
        fixture(self.root,[line(1,"A","T",["1:3:10",GOOD])],ids=["Z0","Z1"])
        self.reject(subprocess.CalledProcessError)

    def test_negative_depth(self):
        fixture(self.root,[line(1,"A","T",["1/1:-1:15"]*5)])
        self.reject(subprocess.CalledProcessError)

    def test_illegal_allele(self):
        fixture(self.root,[line(1,"A","T",["0/2:10:14"]*5)])
        self.reject(subprocess.CalledProcessError)

    def test_no_overwrite(self):
        fixture(self.root,example())
        self.out.mkdir()
        (self.out/"old").write_text("keep")
        self.reject(FileExistsError)
        self.assertEqual((self.out/"old").read_text(),"keep")

    def test_wrong_input_run(self):
        fixture(self.root,example())
        (self.panel/"02B_raw3").rename(self.panel/"02B_other")
        with self.assertRaisesRegex(ValueError,"文件缺失或为空.*02B_raw3/inputs.tsv"):
            self.run_step()
        self.assertFalse((self.out/"inputs.tsv").exists())

    def test_reference_change(self):
        fixture(self.root,example())
        ref = self.root/"references/Ref/ref.fa"
        ref.write_bytes(ref.read_bytes().replace(b"ACGTAC",b"TCGTAC",1))
        self.reject()

    def test_changed_order_even_with_new_registration(self):
        fixture(self.root,example())
        batch = self.panel/"02B_raw3"
        path = batch/"samples.tsv"
        before = files.content(path)
        text = path.read_text()
        path.write_text(text.replace("001\t1","001\t2").replace("S_04_7\t2","S_04_7\t1"))
        table = batch/"inputs.tsv"
        table.write_text(table.read_text().replace(before,files.content(path)))
        self.reject()

    def test_job_errors_do_not_publish(self):
        fixture(self.root,example())
        with patch.object(calls, "BCFTOOLS", Path("/bin/false")):
            self.reject(subprocess.CalledProcessError)
        self.assertTrue((self.out/"calls/Chr1.bcf").is_file())
        self.assertFalse((self.out/"report.md").exists())

    def test_reader_detects_corruption(self):
        fixture(self.root,example())
        self.run_step()
        _, rows = self.read()
        source = rows[0]
        altered = source.copy()
        altered.samples[IDS[0]]["GT"] = (1,1)
        with self.assertRaisesRegex(ValueError, "回读不一致"):
            calls.check_record(source,altered,IDS,dict(min_dp=3,min_gq=10))
        path = self.out/"calls/Chr1.bcf"
        data = path.read_bytes()
        path.write_bytes(data[:len(data)//2]+bytes([data[len(data)//2]^1])+data[len(data)//2+1:])
        with self.assertRaisesRegex(ValueError, "交接内容已改变"):
            receive(self.root,self.out,"Batch_Z")

    def test_same_size_changes(self):
        fixture(self.root,example())
        path = self.panel/"02B_raw3/samples.tsv"
        path.write_bytes(path.read_bytes().replace(b"001",b"101"))
        self.reject()

    def test_replaced_index(self):
        fixture(self.root,example())
        idx = self.panel/"calls.vcf.gz.tbi"
        data = idx.read_bytes()
        idx.write_bytes(data[:-1]+bytes([data[-1]^1]))
        self.reject()

    def test_changed_during_processing(self):
        fixture(self.root,example())
        write = calls.write_calls
        def interrupted(*args):
            result = write(*args)
            os.utime(self.panel/"calls.vcf.gz.tbi",(1000000000,1000000000))
            return result
        with patch.object(calls,"write_calls",interrupted):
            with self.assertRaisesRegex(ValueError, "运行过程中"):
                self.run_step()
        self.assertFalse((self.out/"inputs.tsv").exists())

    def test_unrelated_release(self):
        fixture(self.root,example(),release="2.1.0")
        self.reject()

    def test_mixed_release(self):
        fixture(self.root,example())
        table = self.panel/"02B_raw3/inputs.tsv"
        table.write_text(table.read_text().replace(files.RELEASE,"2.2.0",1))
        self.reject()

    def test_strict_parameters(self):
        original = (EXAMPLE).read_text()
        for term,wrong in [("min_dp: 3","min_dp: -1"),("min_gq: 10","min_gq: 10.0"),
                           ("min_dp: 3","min_dp: true"),("min_gq: 10","min_gq: 10\n    min_gq: 11"),
                           ("true  #","1  #"),("missing_quality: mask","missing_quality: keep"),
                           ("min_dp","min_depth"),("selfing_diploid","triploid")]:
            with self.subTest(wrong=wrong):
                cfg = self.root/"trial.yaml"
                cfg.write_text(original.replace(term,wrong))
                with self.assertRaises(ValueError):
                    calls.parameters(cfg)
        self.reject(jobs=0)


class SimulatedCommandTest(unittest.TestCase):
    def test_twelve_chromosomes_all_cells(self):
        """使用新生成的短序列和虚构编号，完整经过 Pixi、02A、02B、03A。"""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            ref = root/"references/SimRef"
            panel = root/"panels/Synthetic"
            ref.mkdir(parents=True)
            panel.mkdir(parents=True)
            cfg = root/"synthetic.yaml"
            config(cfg,data_root=str(root),reference="SimRef",panel="Synthetic",run="new",
                   runs={"02A":"y","02B":"r6"}, genotype_qc=calls.policy.read_config(EXAMPLE))
            n, size = 946, 128
            ids = [f"sim_{j:05d}" for j in range(n-1,-1,-1)]
            names = [f"lg_{j:02d}" for j in range(1,13)]
            aliases = {name:"scaffold"+name[2:] for name in names}
            config(ref/"reference.yaml",assembly="Artificial",fasta="sim.fa",
                   chromosome_map="mapping.tsv",nuclear_chromosomes=len(names))
            (ref/"mapping.tsv").write_text("".join(f"{x}\t{i}\n" for i,x in enumerate(aliases.values(),1)))
            (ref/"sim.fa").write_text("".join(f">{x}\n{'ACGT'*(size//4)}\n" for x in aliases.values()))
            pysam.faidx(str(ref/"sim.fa"))
            config(panel/"panel.yaml",genotype="sim.vcf.gz",aliases=aliases)
            # 左侧为原始 GT:AD:DP:GQ:PL，右侧为手写的 GT:DP:GQ 期望值。
            cases = [
                ("0/0:3,0:3:10:0,10,40","0/0:3:10"), ("1/1:0,17:17:55:91,55,0","1/1:17:55"),
                ("1|0:5,6:11:19:20,0,19","1|0:11:19"), ("0/1:2,4:6:40:40,0,55","0/1:6:40"),
                ("0/0:2,0:2:18:0,18,31","./.:2:18"), ("0/1:4,3:7:9:9,0,30","./.:7:9"),
                ("1/1:0,1:1:3:5,3,0","./.:1:3"), ("0/.:3,0:3:21:.","./.:3:21"),
                ("./.:.:.:.:.","./.:.:."), ("1/0:.:.:33:.","./.:.:33"),
                ("0|1:3,4:7:.:.","./.:7:."), ("0/1:.:0:0:.","./.:0:0"),
                ("1/0:128,129:257:99:.","1/0:257:99"),
            ]
            # 每行起始分型不同，编号调序、错位一行或错误复用染色体均会影响结果。
            def cells(i,j,k):
                return [cases[(i*5+j*3+p)%len(cases)][k] for p in range(n)]

            raw = panel/"sim.vcf"
            with raw.open("x") as stream:
                print("##fileformat=VCFv4.2",file=stream)
                for x in names:
                    print(f"##contig=<ID={x},length={size}>",file=stream)
                for tag,num in [("GT","1"),("AD","R"),("DP","1"),("GQ","1"),("PL","G")]:
                    kind = "String" if tag=="GT" else "Integer"
                    print(f'##FORMAT=<ID={tag},Number={num},Type={kind},Description="{tag}">',file=stream)
                print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=stream)
                for i,name in enumerate(names,1):
                    for j in range(size):
                        print(name,j+1,".","ACGT"[j%4],"TGCA"[j%4],".","PASS",".","GT:AD:DP:GQ:PL",
                              *cells(i,j,0),sep="\t",file=stream)
            pysam.tabix_compress(str(raw),str(panel/"sim.vcf.gz"))
            pysam.tabix_index(str(panel/"sim.vcf.gz"),preset="vcf")
            index = panel/"sim.vcf.gz.tbi"
            os.utime(index,(1000000000,1000000000))
            before = index.stat().st_mtime_ns
            commands = ("input_reference","input_panel","qc_calls")
            for command in commands:
                result = launch(cfg,command)
                self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                self.assertNotIn("cannot determine contig names",result.stderr)
                if command=="qc_calls":
                    self.assertEqual(result.stderr.count("The index file is older"),1,result.stderr)
            out = panel/"03A_new"
            self.assertEqual(before,index.stat().st_mtime_ns)
            self.assertIn("REVIEW 原索引时间",(out/"report.md").read_text())
            tally = 0
            for i,name in enumerate(names,1):
                with pysam.VariantFile(str(out/"calls"/f"Chr{i}.bcf")) as stream:
                    self.assertEqual(list(stream.header.samples),ids)
                    for j,snp in zip(range(size),stream.fetch(name),strict=True):
                        self.assertEqual((snp.contig,snp.pos,snp.ref,snp.alts),
                                         (name,j+1,"ACGT"[j%4],("TGCA"[j%4],)))
                        self.assertEqual(str(snp).rstrip().split("\t")[9:],cells(i,j,1))
                        tally += n
            self.assertEqual(tally,n*size*len(names))
            self.assertEqual(sum(int(r["Probes"]) for r in records(out/"calls.tsv")),3*len(names))
            self.assertEqual(len(list((out/"calls").iterdir())),2*len(names))
            self.assertFalse(list(panel.glob("03B*")))
            self.assertFalse((root/"studies").exists())
            retry = launch(cfg,commands[-1])
            self.assertNotEqual(retry.returncode,0)
            self.assertIn("输出已经存在",retry.stderr)
            self.assertNotIn("Traceback",retry.stderr)
            print(f"模拟面板 {n} × {len(names)*size}，{tally:,} 格 GT/DP/GQ 差异 0",file=sys.stderr)


if __name__ == "__main__":
    with redirect_stdout(io.StringIO()):
        unittest.main(verbosity=2)
