"""03B 模拟验收。只在独立临时目录生成输入，不扫描正式面板。"""
from contextlib import redirect_stdout
from itertools import combinations
from pathlib import Path
from unittest.mock import patch
import csv
import gzip
import io
import random
import subprocess
import sys
import tempfile
import unittest

import numpy as np

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE/"tests"),str(BASE/"03_genotype_qc"/"scripts"),str(BASE)]
from test_genotype import calls, config, files, fixture, line
from importlib import import_module
qc = import_module("03B_samples")
from simulate_03B import build



def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def synthetic(n=61, identical=False):
    ids = ["s_1_x","001","NA",*(f"p_{i}" for i in range(n-3))]
    variant = []
    rng = random.Random(231)
    for name, seq in [("lg01","ACGTACTTGACA"),("alt2","AAAAAA")]:
        for pos, ref in enumerate(seq,1):
            g = [rng.choice(["0/0","1/1"])+":10:30" for _ in ids]
            if identical:
                g[1] = g[0]
                g[2] = "0/1:10:30" if pos%2 else "1|0:10:30"
                g[-1] = "0/0:2:15" if pos%2 else "./.:.:."
            variant.append(line(pos,ref,"A" if ref!="A" else "C",g,name=name))
    return ids,variant


class Calculations(unittest.TestCase):
    def setUp(self):
        self.cfg = qc.parameters(EXAMPLE)

    def test_integer_boundaries(self):
        for limit in (0.05,0.10,0.20,0.30,0.40,0.80,0.995,0.999):
            count = round(limit*10000)
            self.assertFalse(qc.above(count,10000,limit))
            self.assertTrue(qc.at_least(count,10000,limit))
            self.assertTrue(qc.above(count+1,10000,limit))
            self.assertFalse(qc.at_least(count-1,10000,limit))

    def test_long_decimal_and_boundaries(self):
        p=0.3333333333333333
        counts=np.array([0,1,100000,200000],dtype=np.int64)
        ns=np.array([3,3,300000,300000],dtype=np.int64)
        self.assertEqual(qc.above(counts,ns,p).tolist(),[False,True,True,True])
        self.assertEqual(qc.at_least(counts,ns,0.50).tolist(),[False,False,False,True])

    def test_connected_priority_is_not_transitive(self):
        rows=[{"Sample_ID":x} for x in "EDCBA"]
        hits=[[("REVIEW","D")],[("REVIEW","E")],[("PRIORITY","B")],
              [("PRIORITY","A"),("PRIORITY","C")],[("PRIORITY","B")]]
        qc.priority_groups(rows,hits)
        self.assertEqual([r["Priority_Group"] for r in rows],["","","G001","G001","G001"])
        self.assertEqual(hits[2],[("PRIORITY","B")])

    def test_no_coverage_and_rare(self):
        p = self.cfg["identity"]
        for both,err,cov,sites,code in [
                (0,0,0,0,"INSUFFICIENT"),(9999,0,2,10000,"INSUFFICIENT"),
                (10000,0,2,12501,"INSUFFICIENT"),(10000,0,1,12500,"INSUFFICIENT"),
                (10000,10,2,12500,"PRIORITY"),(10000,11,2,12500,"REVIEW"),
                (10000,50,2,12500,"REVIEW"),(10000,51,2,12500,"OK")]:
            self.assertEqual(qc.evidence(both,err,cov,sites,2,p),code)
        with self.assertRaises(ValueError):
            qc.evidence(10,11,2,10,2,p)

    def test_site_masks(self):
        x = np.zeros((9,60),dtype=np.int8)
        x[:,30:] = 2
        x[0,:6] = -1            # 总缺失恰好 10%，组内 30%
        x[1,:7] = -1
        x[2,:] = 0
        x[2,:3] = 2             # MAF 恰好 5%
        x[3,:] = x[2]
        x[3,2] = 1
        x[4,:] = -1
        x[5,[0,20,40]] = 1     # 杂合恰好 5%
        x[6,[0,1,20,40]] = 1
        x[7,:4] = -1
        x[8,:] = 1             # 全杂合，没有可区分的剂量
        groups = {k:list(range(20*k,20*k+20)) for k in range(3)}
        core, shared, low, marker = qc.site_sets(x,groups,self.cfg)
        self.assertEqual(np.flatnonzero(core).tolist(),[0,2,5,6,7,8])
        self.assertEqual(np.flatnonzero(shared).tolist(),[2,5,6,7,8])
        self.assertEqual(np.flatnonzero(low).tolist(),[0,2,5,7])
        self.assertEqual(np.flatnonzero(marker).tolist(),[2,5,6])
        self.assertFalse(qc.site_sets(x,{},self.cfg)[1].any())

    def test_group_size_and_mad(self):
        meta=[{"Subspecies":g} for g in ["a"]*21+["b"]*20+["c"]*19+[""]*25]
        groups=qc.groups_of(meta,20)
        self.assertEqual(set(groups),{"a","b"})
        t={"Core_Het_N":np.array([1]*10+[2]+[3]*10+[0]*20),"Core_Called":np.full(41,100)}
        limits=qc.group_limits(groups,t,self.cfg["samples"])
        self.assertAlmostEqual(limits["a"][1],0.02+3*1.4826*0.01)
        self.assertEqual(limits["b"],("MAD_ZERO",None))
        t["Core_Called"][:2]=0
        self.assertEqual(qc.group_limits(groups,t,self.cfg["samples"])["a"],("FEW_CALLS",None))

    def test_bed_encoding_and_padding(self):
        lookup={0:3,-1:1,1:2,2:0}
        for n in range(1,14):
            g=np.random.default_rng(n).integers(-1,3,(9,n),dtype=np.int8)
            packed=qc.bed_bytes(g)
            width=(n+3)//4
            for i, row in enumerate(g):
                for j, dose in enumerate(row):
                    self.assertEqual((packed[i*width+j//4]>>(2*(j%4)))&3,lookup[dose])

    def test_all_pairs_against_unpacked_matrix(self):
        rng=np.random.default_rng(12)
        mat=rng.integers(-1,3,(117,37),dtype=np.int8)
        ld,shared = rng.random((2,len(mat)))>0.4
        profiles=[(qc.bits(x>=0),qc.bits(x==1),qc.bits(x==2)) for x in mat.T]
        for pair,values in zip(combinations(range(37),2),qc.pair_counts(profiles,qc.bits(ld),qc.bits(shared)),strict=True):
            x,y=mat[:,pair].T
            valid=(x>=0)&(y>=0)
            expected=[]
            for mask in (ld,True,shared):
                expected.extend([int((valid&mask).sum()),int((valid&mask&(x!=y)).sum())])
            self.assertEqual(values,tuple(expected))

    def test_group_status_singleton_and_zero(self):
        rows=[{"Subspecies":"a"}]*10
        self.assertFalse(qc.groups_of(rows,20))
        self.assertEqual(len(qc.groups_of(rows,10)),1)
        self.assertEqual(qc.ratio(0,0),"NA")
        self.assertEqual(qc.ratio(0,1),"0")


class SampleTest(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name).resolve()
        self.panel=self.root/"panels/Batch_Z"
        self.a=self.panel/"03A_mask"
        self.b=self.panel/"03B_metrics"
        self.cfg=qc.parameters(EXAMPLE)
        self.cfg["identity"]["min_shared_snps"]=2

    def prepare(self,n=61,identical=False,meta=True,raw=None):
        ids,variants=synthetic(n,identical)
        fixture(self.root,variants if raw is None else raw,ids,meta=meta,release="2.2.0")
        with patch.object(files,"RELEASE","2.3.0"):
            calls.run(self.root,"Batch_Z","mask","raw3",config=EXAMPLE)
        return ids

    def launch(self,run="metrics",source="mask",jobs=1):
        path=self.root/(run+".yaml")
        config(path,**{**qc.policy.read_config(EXAMPLE),**self.cfg})
        qc.run(self.root,"Batch_Z",run,source,config=path,jobs=jobs)

    def reject(self,pattern,**opts):
        with self.assertRaisesRegex((ValueError,KeyError,OSError),pattern):
            self.launch(**opts)
        self.assertFalse((self.b/"inputs.tsv").exists())
        self.assertFalse(list(self.panel.glob("03C*")))

    def register_change(self,role):
        table=self.a/"inputs.tsv"
        rows=read(table)
        for r in rows:
            if r["Name"]==role:
                path=self.root/r["Path"]
                r.update(Bytes=str(path.stat().st_size),Content_ID=files.content(path))
        with table.open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    def test_realistic_legacy_metadata_and_parallel(self):
        ids=self.prepare(61,identical=True)
        self.launch(jobs=2)
        rows=read(self.b/"samples.tsv")
        self.assertEqual([r["Sample_ID"] for r in rows],ids)
        self.assertEqual(rows[0]["Subspecies"],"g0")
        self.assertEqual(rows[0]["Nearest_ID"],ids[1])
        self.assertEqual(rows[0]["Concordance"],"1")
        self.assertEqual(rows[0]["Recommendation"],"REVIEW")
        self.assertEqual(rows[2]["Core_Het"],"1")
        self.assertEqual(rows[2]["High_Quality_Low_Het"],"1")
        self.assertIn("CORE_HET",rows[2]["Reason"])
        self.assertIn("LOW_BACKGROUND_HET",rows[2]["Reason"])
        self.assertEqual(rows[-1]["Core_Het"],"NA")
        self.assertEqual(rows[-1]["Mean_DP"],"NA")
        self.assertEqual(rows[-1]["Mean_Missing_DP"],"2")
        self.assertEqual(rows[-1]["Comparable_N"],"0")
        self.assertEqual(rows[-1]["Recommendation"],"HOLD")
        self.assertEqual({r["Release"] for r in read(self.b/"inputs.tsv")},{files.RELEASE})
        self.assertIn("sample_qc",files.receive(self.root,self.b,"Batch_Z"))
        self.assertEqual({p.name for p in self.b.iterdir()},
                         {"samples.tsv","pairs.tsv.gz","report.md","inputs.tsv","review.tsv"})
        self.assertFalse(list(self.panel.glob("03C*")))
        self.launch(run="serial")
        for name in ["samples.tsv","review.tsv","pairs.tsv.gz"]:
            def payload(folder):
                p=folder/name
                return gzip.decompress(p.read_bytes()) if name.endswith(".gz") else p.read_bytes()
            self.assertEqual(payload(self.b),payload(self.panel/"03B_serial"))

    def test_empty_review(self):
        ids=self.prepare(23)
        self.cfg["samples"]["min_group_samples"]=5
        self.launch()
        self.assertTrue(all(r["Recommendation"]=="PASS" for r in read(self.b/"samples.tsv")))
        self.assertEqual(read(self.b/"review.tsv"),[])
        self.assertEqual(len(read(self.b/"samples.tsv")),len(ids))

    def test_missing_meta_and_no_comparable(self):
        self.prepare(37,meta=False)
        self.cfg["identity"]["min_shared_snps"]=10000
        self.launch()
        for r in read(self.b/"samples.tsv"):
            self.assertEqual((r["Shared_Missing"],r["Group_Het_Limit"],r["Nearest_ID"]),("NA","NA",""))
            self.assertEqual(r["Recommendation"],"HOLD")
            self.assertIn("NO_GROUP",r["Reason"])
            self.assertIn("NO_COMPARABLE",r["Reason"])
        self.assertIn("未做亚群",(self.b/"report.md").read_text())

    def test_one_material_no_pairs(self):
        fixture(self.root,[line(1,"A","C",["1|0:12:50"])],["only_one"],meta=False)
        calls.run(self.root,"Batch_Z","mask","raw3",config=EXAMPLE)
        self.launch()
        self.assertEqual(read(self.b/"samples.tsv")[0]["Recommendation"],"HOLD")
        with gzip.open(self.b/"pairs.tsv.gz","rt") as f:
            self.assertEqual(len(f.readlines()),1)

    def test_zero_core_and_one_empty_chromosome(self):
        self.prepare(13,raw=[line(1,"A","T",["0/0:4:18"]*13)])
        self.reject("核心位点为零")

    def test_insufficient_ld_uses_full_core(self):
        n=37
        values=["1|0:10:30"]*n
        self.prepare(n,raw=[line(1,"A","T",values),line(2,"C","T",values)])
        self.launch()
        rows=read(self.b/"samples.tsv")
        self.assertEqual(rows[0]["Nearest_Scope"],"Core")
        self.assertEqual(rows[0]["LD_Comparable"],"0")
        self.assertIn("LIMITED_IDENTITY",rows[0]["Reason"])
        self.assertIn("NO_LOW_CALLS",rows[0]["Reason"])
        self.assertIn("NO_RECORDS",(self.b/"report.md").read_text())

    def test_single_identity_marker_no_pruning(self):
        n=37
        self.prepare(n,raw=[line(2,"C","G",["0/0:5:11"]*20+["1/1:4:15"]*17)])
        self.launch()
        with gzip.open(self.b/"pairs.tsv.gz","rt") as f:
            row=next(csv.DictReader(f,delimiter="\t"))
        self.assertEqual((row["LD_Sites"],row["Core_Both"],row["Status"]),("1","1","INSUFFICIENT"))

    def test_full_chromosome_and_low_coverage(self):
        n=61
        ids,raw=synthetic(n)
        for i,row in enumerate(raw):
            terms=row.split("\t")
            if terms[0]=="alt2":
                terms[9]="./.:.:."
            raw[i]="\t".join(terms)
        self.prepare(n,raw=raw)
        self.cfg["samples"]["min_chr_sites"]=6
        self.launch()
        first=read(self.b/"samples.tsv")[0]
        self.assertEqual((first["Max_Chr"],first["Missing_Chr_Count"]),("alt2","1"))
        self.assertIn("CHR_NO_CALLS",first["Reason"])
        events=read(self.b/"review.tsv")
        self.assertTrue(any(r["Reason"]=="CHR_NO_CALLS" and r["Level"]=="HOLD" for r in events))

    def test_many_blocks_ld_and_group_exclusion(self):
        # 跨越 4096 行块，剔除单态位点后会出现不满一字节的块尾。
        def vary(t):
            t[:,:4,:]=-1
            t[:,45:86,:]=t[:,44:45,:]
            t[:,1009,:]=0
            t[:,1046,::3]=1
            for pos in (4033,4096,4170):
                t[:,pos,12:36:3]=-1   # 仅一个群体缺失超过 20%
        n, width=101,4303
        ids,truth,panel=build(self.root,n,2,width,vary)
        self.panel=panel
        self.b=panel/"03B_check"
        from test_inputs import reference, genotype
        reference.run(self.root,"Demo","a")
        genotype.run(self.root,"Synthetic","b","Demo@a")
        calls.run(self.root,"Synthetic","mask","b",jobs=2,config=EXAMPLE)
        path=self.root/"test.yaml"
        config(path,**{**qc.policy.read_config(EXAMPLE),**self.cfg})
        qc.run(self.root,"Synthetic","check","mask",config=path,jobs=2)

        core=np.ones(width,dtype=bool)
        core[:4]=False
        core[1009]=False
        shared=core.copy()
        shared[[4033,4096,4170]]=False
        eligible=shared.copy()
        eligible[1046]=False
        # 不借用业务 BED 编码。按已知身份位点另写 VCF，独立调用 PLINK 复算剪枝。
        pruned=[]
        for chrom,mat in enumerate(truth):
            vcf=self.root/f"truth{chrom}.vcf"
            with vcf.open("x") as f:
                print("##fileformat=VCFv4.2",file=f)
                print("##contig=<ID=1,length=5000>",file=f)
                print('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',file=f)
                print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=f)
                for k in np.flatnonzero(eligible):
                    g=[["0/0","0/1","1/1","./."][v] for v in mat[k]]
                    print(1,k+1,k+1,"A","T",".","PASS",".","GT",*g,sep="\t",file=f)
            prefix=self.root/f"independent{chrom}"
            subprocess.run([qc.PLINK,"--vcf",vcf,"--double-id","--indep-pairwise","50","10","0.2",
                            "--threads","1","--memory","256","--out",prefix],check=True,stdout=subprocess.DEVNULL)
            kept=[int(x)-1 for x in prefix.with_suffix(".prune.in").read_text().split()]
            self.assertLess(len(kept),eligible.sum())
            pruned.append(mat[kept])
        independent={"Core":truth[:,core,:].reshape(-1,n),"Shared":truth[:,shared,:].reshape(-1,n),
                     "LD":np.vstack(pruned)}
        counts={}
        for scope,m in independent.items():
            both=(m>=0).astype(np.float32)
            count=both.T@both
            diff=count.copy()
            for g in range(3):
                indicators=(m==g).astype(np.float32)
                diff-=indicators.T@indicators
            counts[scope]=count,diff
        with gzip.open(self.b/"pairs.tsv.gz","rt") as f:
            for (i,j),r in zip(combinations(range(n),2),csv.DictReader(f,delimiter="\t"),strict=True):
                for scope,m in independent.items():
                    self.assertEqual(int(r[scope+"_Sites"]),len(m))
                    self.assertEqual(int(r[scope+"_Both"]),counts[scope][0][i,j])
                    self.assertEqual(int(r[scope+"_Different"]),counts[scope][1][i,j])
        for row in read(self.b/"samples.tsv"):
            self.assertEqual(int(row["Low_Sites"]),2*(int(core.sum())-1))

    def test_jobs_and_config_rejected(self):
        self.reject("jobs",jobs=0)
        for key,value in [("max_missing",True),("min_maf",0.6),("extra",0.02),("max_missing",float("nan"))]:
            with self.subTest(key=key):
                cfg=qc.parameters(EXAMPLE)
                cfg["core"][key]=value
                config(self.root/"bad.yaml",**{**qc.policy.read_config(EXAMPLE),**cfg})
                with self.assertRaises(ValueError):
                    qc.parameters(self.root/"bad.yaml")
        self.cfg["identity"]["ld_step"]=51
        self.reject("窗口")
        self.assertFalse(self.b.exists())

    def test_two_distinct_samples_below_minimum(self):
        fixture(self.root,[line(1,"A","C",["1/1:11:40","0/0:11:40"]),
                           line(2,"C","T",["1/1:11:40","0/0:11:40"])],["00_a","0_b"])
        calls.run(self.root,"Batch_Z","mask","raw3",config=EXAMPLE)
        self.cfg["identity"]["min_shared_snps"]=10000
        self.launch()
        rows=read(self.b/"samples.tsv")
        self.assertEqual(len(rows),2)
        self.assertTrue(all(r["Group_Status"]=="SMALL_GROUP" for r in rows))
        with gzip.open(self.b/"pairs.tsv.gz","rt") as f:
            one,=csv.DictReader(f,delimiter="\t")
        self.assertEqual(one["Core_Both"],"2")
        self.assertEqual(one["Core_Concordance"],"NA")
        self.assertEqual(one["Core_Evidence"],"INSUFFICIENT")

    def test_source_missing_does_not_reserve_batch(self):
        self.prepare()
        self.reject("03A_wrong",source="wrong")
        self.assertFalse(self.b.exists())
        self.launch()
        self.assertTrue((self.b/"inputs.tsv").exists())

    def test_cli_rejects_incomplete_and_invalid_configuration(self):
        self.prepare()
        self.cfg["samples"]["warning_missing"]=0.2
        self.reject("warning_missing")
        self.cfg["samples"]["warning_missing"]=0.1
        self.cfg["identity"]["priority_concordance"]=0.9
        self.reject("一致率")
        del self.cfg["identity"]["priority_concordance"]
        self.reject("缺少")
        self.assertFalse(self.b.exists())

    def test_no_accidental_use_of_raw_or_phenotype(self):
        self.prepare(101)
        raw=self.panel/"calls.vcf.gz"
        raw.rename(self.panel/"inaccessible-synthetic.vcf.gz")
        self.launch()
        self.assertEqual(len(read(self.b/"samples.tsv")),101)
        self.assertFalse((self.root/"studies").exists())

    def test_sample_order_rejected_even_if_tables_are_consistent(self):
        self.prepare()
        b=self.panel/"02B_raw3"
        path=b/"samples.tsv"
        old=files.content(path)
        path.write_text(path.read_text().replace("s_1_x","x_1_s"))
        table=b/"inputs.tsv"
        table.write_text(table.read_text().replace(old,files.content(path)))
        self.register_change("samples")
        self.register_change("panel_table")
        self.reject("样本或序列顺序")

    def test_unknown_run(self):
        self.reject("03A_absent",source="absent")

    def test_change_of_config(self):
        self.prepare()
        self.cfg["calls"]["min_dp"]=4
        self.reject("与配置 calls 不符")

    def test_no_replace(self):
        self.prepare()
        self.b.mkdir()
        (self.b/"note").write_text("untouched")
        self.reject("输出已经存在")
        self.assertEqual((self.b/"note").read_text(),"untouched")

    def test_mixed_handoff(self):
        self.prepare()
        p=self.a/"inputs.tsv"
        p.write_text(p.read_text().replace("2.3.0","2.3.1",1))
        self.reject("发布版本不一致")

    def test_unknown_release(self):
        self.prepare()
        p=self.a/"inputs.tsv"
        p.write_text(p.read_text().replace("2.3.0","2.1.0"))
        self.reject("发布版本不一致")

    def test_broken_bcf(self):
        self.prepare()
        path=self.a/"calls/Chr1.bcf"
        path.write_bytes(path.read_bytes()[:-1]+b"X")
        self.reject("交接内容已改变")

    def test_replaced_index(self):
        self.prepare()
        folder=self.a/"calls"
        (folder/"Chr1.bcf.csi").write_bytes((folder/"Chr2.bcf.csi").read_bytes())
        self.register_change("csi_1")
        self.reject("CSI")

    def test_source_samples_changed_and_reregistered(self):
        self.prepare()
        path=self.panel/"02B_raw3/samples.tsv"
        path.write_text(path.read_text().replace("s_1_x","other"))
        self.register_change("samples")
        self.reject("登记不一致")

    def test_invalid_counts_despite_new_manifest(self):
        self.prepare()
        p=self.a/"calls.tsv"
        table=read(p)
        table[0]["Called"]=str(int(table[0]["Called"])-1)
        with p.open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(table[0]),delimiter="\t")
            w.writeheader()
            w.writerows(table)
        self.register_change("calls")
        self.reject("计数不守恒")

    def test_plink_error_propagates(self):
        self.prepare()
        # 直接验证 PLINK 返回码，不靠子进程继承 mock。
        with patch.object(qc,"PLINK",Path("/bin/false")):
            with self.assertRaisesRegex(ValueError,"PLINK 退出码"):
                qc.prune(self.root,np.arange(4),4,3,[0]*3,self.cfg["identity"])

    def test_midrun_change(self):
        self.prepare()
        original=qc.write_pairs
        def modified(*args):
            result=original(*args)
            path=self.a/"calls.tsv"
            path.write_text(path.read_text()+"\n")
            return result
        with patch.object(qc,"write_pairs",modified):
            self.reject("运行过程中")


if __name__=="__main__":
    with redirect_stdout(io.StringIO()):
        unittest.main(verbosity=2)

