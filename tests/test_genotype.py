"""03 的验收用已知真值和独立 PLINK 程序。核对细胞、覆盖、决定和边界。"""
from importlib import import_module
import tempfile
import unittest
from .fixtures import example,intake,call,records,Path,SRC,np,pysam
from common.bed import samples,read,markers,decode
from common.genotype import parameters

mod="03_genotype_qc"
panel=import_module(mod+".03_panel")
mask=import_module(mod+".01_calls").mask


def prepare(root):
    intake(root)
    call(mod,"01",root,"lines","r1","--panel-run","r1")
    call(mod,"02",root,"lines","r1","--calls-run","r1")
    return root/"panels/lines"/mod


def build(root):
    base=prepare(root)
    call(mod,"03",root,"lines","r1","--sample-run","r1","--hold-unresolved")
    return base/"03C_r1"


class TestQC(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.cfg=parameters(SRC/"config/genotype.yaml")

    def test_full_dosages(self):
        ids,truth=example(self.root,n=41,k=3,m=95,exceptions=True)
        c=build(self.root)
        a,b=c.parent/"03A_r1",c.parent/"03B_r1"
        for chrom,row in enumerate(records(a/"calls.tsv"),1):
            self.assertEqual([row[k] for k in ("low_dp","low_gq","no_DP","half")],["1"]*4)
            with pysam.VariantFile(str(a/f"chr{chrom}.bcf")) as vcf:
                row=next(vcf.fetch(str(chrom),0,1))
                self.assertTrue(all(row.samples[i]["GT"]==(None,None) for i in range(3,7)))
                self.assertEqual(sum(row.samples[7]["GT"]),truth[(chrom-1)*95][7])
        pair,=records(b/"pairs.tsv")
        self.assertEqual([pair[k] for k in ("ID1","ID2","Concordance","Level")],["001","1","1.0","PRIORITY"])
        rows=list(records(b/"samples.tsv"))
        self.assertEqual([r["Proposed"] for r in rows[:4]],["REVIEW","REVIEW","HOLD","HOLD"])
        self.assertIn("CORE_HET",rows[2]["Reasons"])
        self.assertIn("INSUFFICIENT_OVERLAP",rows[3]["Reasons"])
        self.assertEqual(sum(int(r["Comparable"]) for r in rows),40*39)
        self.assertEqual(samples(c/"main"),ids[4:])
        packed,n=read(c/"main")
        expected=[]
        for chrom,key,pos,ref,alt in markers(c/"main"):
            d=truth[(int(chrom)-1)*95+(pos-1)//120][4:].copy()
            if pos==1:
                d[:3]=-1
            expected.append(d)
        np.testing.assert_array_equal(decode(packed,n),expected)
        self.assertEqual(sum(sum(map(int,list(r.values())[1:])) for r in records(c/"site_counts.tsv")),285)
        call(mod,"03",self.root,"lines","r1","--sample-run","r1","--hold-unresolved",fail="已经存在")
        self.assertFalse((self.root/"panels/lines/05_population").exists())

    def test_external_decision(self):
        ids,_=example(self.root,n=55,k=2,m=100,exceptions=True)
        base=prepare(self.root)
        header,*data=(base/"03B_r1/review.tsv").read_text().splitlines()
        self.assertEqual(len(data),4)
        approved=[line[:-2]+"\t"+decision+"\tchecked" for line,decision in
                  zip(data,["KEEP","EXCLUDE","HOLD","HOLD"],strict=True)]
        source="\n".join([header,*approved])+"\n"
        choices=self.root/"decision.tsv"
        choices.write_text(source.replace("\tr1\t","\tother\t"))
        args=["--sample-run","r1","--decisions","decision.tsv"]
        call(mod,"03",self.root,"lines","stale",*args,fail="复核表证据版本")
        self.assertFalse((base/"03C_stale/inputs.tsv").exists())
        choices.write_text(source)
        call(mod,"03",self.root,"lines","approved",*args)
        self.assertEqual(samples(base/"03C_approved/main"),[ids[0],*ids[4:]])

    def test_no_labels_no_quality(self):
        ids,_=example(self.root,n=56,k=2,m=115,kind="bcf",quality=False,groups=0)
        c=build(self.root)
        self.assertEqual(samples(c/"main"),ids)
        b=c.parent/"03B_r1"
        self.assertEqual(len((b/"pairs.tsv").read_text().splitlines()),1)
        self.assertEqual(len((b/"review.tsv").read_text().splitlines()),1)
        self.assertEqual(next(records(c.parent/"03A_r1/calls.tsv"))["no_GQ"],str(115*56))

    def test_too_little_overlap(self):
        example(self.root,n=42,k=1,m=36)
        base=prepare(self.root)
        self.assertTrue(all("INSUFFICIENT_OVERLAP" in r["Reasons"] for r in records(base/"03B_r1/samples.tsv")))
        call(mod,"03",self.root,"lines","r1","--sample-run","r1","--hold-unresolved",fail="不足两份")

    def test_cutoffs(self):
        rules=self.cfg["calls"]
        self.assertEqual(mask((1,0),3,10,rules),((1,0),"called"))
        self.assertEqual(mask((1,0),None,9,rules)[1],"low_gq")
        self.assertRaises(ValueError,mask,(1,),10,45,rules)
        test=lambda x,g=():panel.classify(np.array(x),g,self.cfg["sites"])
        self.assertEqual(test([2]*5+[0]*95),"MAIN")
        self.assertEqual(test([2]*5+[0]*85+[-1]*10),"MAIN")
        self.assertEqual(test([2]*5+[0]*84+[-1]*11),"MISSING")
        self.assertEqual(test([2]*5+[0]*85+[-1]*10,[np.arange(50,100)]),"MAIN")
        self.assertEqual(test([2]*5+[0]*85+[-1]*10,[np.arange(51,100)]),"GROUP_MISSING")
        self.assertEqual(test([2]*10+[0]*990),"LOW")
        self.assertEqual(test([2]*9+[0]*491),"LOW_MAC")
        self.assertEqual(test([2]*9+[0]*991),"RARE")
        self.assertEqual(test([2]*2+[0]*18),"HOMOZYGOTES")
        self.assertEqual(test([2]*5+[0]*84+[1]*11),"HET")
