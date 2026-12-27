"""已知定量效应、条件校正、错序、分片、边界和不同性状角色的验收。"""
from importlib import import_module
import tempfile
import unittest
from .fixtures import example,call,records,Path,np
from .test_genotype import build
from .test_phenotype import traits
from .test_population import population
from common.gemma import audit_p,check_fields
from common.regions import bounds,merge,clusters
from common.windows import windows,clearance

MOD="06_gwas"


def design(root,version,tid=None,role="PRIMARY",**opts):
    return call(MOD,"01",root,"measure",version,"--panel-run","r1","--trait-run","r1","--role",role,
                *(["--trait",tid] if tid else []),**opts)


def primary(root,tag="h",tid="H",batch="a",extra=(),**opts):
    return call(MOD,"02",root,"measure",tag,"--input-run",batch,"--trait",tid,*extra,**opts)


def base_study(root,**kwargs):
    ids,truth=example(root,**kwargs)
    build(root)
    traits(root)
    population(root,ancestry=False,ld=False,standalone=True)
    return root/"studies/measure"/MOD


def regions(root,tag="h",tid="H",batch="a",plot=False):
    primary(root,tag,tid,batch)
    call(MOD,"04",root,"measure",tag,"--association-run",tag)
    call(MOD,"05",root,"measure",tag,"--region-run",tag)
    call(MOD,"06",root,"measure",tag,"--region-run",tag,"--ld-plots","1" if plot else "0")


class TestAssociation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.root=Path(cls.tmp.name)
        cls.out=base_study(cls.root,n=83,k=3,m=120)
        design(cls.root,"a","H")
        regions(cls.root,plot=True)

    def test_allele_direction_signal_and_ld(self):
        b,d,e,f=[self.out/("06"+step+"_h") for step in "BDEF"]
        rows=list(records(b/"statistics.tsv"))
        self.assertEqual(len(rows),360)
        self.assertTrue(all(r["Status"]=="OK" for r in rows))
        key="1:7201:A:G"
        peak=min(rows,key=lambda r:float(r["P"]))
        self.assertEqual(peak["Marker"],key)
        self.assertAlmostEqual(float(peak["Beta"]),2.5,delta=.35)
        locus,=records(d/"regions.tsv")
        self.assertEqual(locus["Lead"],key)
        self.assertEqual(locus["End"],str((120+2)*120))
        self.assertEqual((d/"regions.bed").read_text().split()[1:3],["0","14640"])
        self.assertEqual(len(list(records(d/"contrasts.tsv"))),3)
        cond,=records(e/"conditional.tsv")
        self.assertEqual((cond["Valid"],cond["Study_Hits"]),("119","0"))
        self.assertNotIn(key,{r["Marker"] for r in records(e/"L1/statistics.tsv")})
        best=max(records(f/"pip.tsv"),key=lambda r:float(r["PIP"]))
        self.assertEqual(best["Marker"],key)
        self.assertTrue(float(best["PIP"])>.95)
        self.assertTrue((f/"L1_W1/local.svg").stat().st_size>1000)

    def test_shards(self):
        for c in ("1","2","3"):
            primary(self.root,"chr"+c,extra=["--chromosome",c])
        primary(self.root,"partial",extra=["--parts","chr1","chr3"],fail="缺少染色体")
        primary(self.root,"duplicate",extra=["--parts","chr1","chr1","chr3"],fail="重复染色体")
        primary(self.root,"merged",extra=["--parts","chr3","chr1","chr2"])
        for key in ("statistics.tsv","summary.tsv","filtered.tsv"):
            self.assertEqual((self.out/"06B_merged"/key).read_bytes(),(self.out/"06B_h"/key).read_bytes())

    def test_role_and_empty(self):
        plan=list(records(self.out/"06A_a/plan.tsv"))
        self.assertEqual([r["Use"] for r in plan],["RUN","NOT_SELECTED"])
        self.assertEqual(plan[0]["Family_Size"],"2")
        self.assertAlmostEqual(float(plan[0]["Study_Threshold"]),.05/720)
        design(self.root,"wrong","L",fail="角色不符")
        design(self.root,"sens","L","SENSITIVITY")
        regions(self.root,"null","L","sens")
        self.assertEqual(list(records(self.out/"06D_null/regions.tsv")),[])
        self.assertEqual(list(records(self.out/"06F_null/pip.tsv")),[])
        self.assertEqual(list(records(self.out/"06E_null/conditional.tsv")),[])

    def test_marker_and_probability_errors(self):
        self.assertIsNone(check_fields(dict(beta=1,se=1,p_wald="nan")))
        self.assertIsNone(check_fields(dict(beta=1,se=0,p_wald=.8)))
        self.assertRaises(ValueError,audit_p,[(2.,.1,.5)],78)
        self.assertRaises(ValueError,bounds,0,100,12)
        self.assertEqual(bounds(11,2,12),(9,12))
        hits=[dict(Chrom_ID="1",Position="9",Marker="A"),dict(Chrom_ID="1",Position="2",Marker="B")]
        combined=merge(hits,{"1":10},dict(seed_pad_bp=3,merge_gap_bp=1))
        self.assertEqual(combined[0][:3],["1",1,10])
        names,edges=clusters(hits,[np.array([2,0,-1,1]),np.array([0,2,0,1])],.3)
        self.assertEqual(len(set(names)),1)
        self.assertEqual(edges[0][2],3)

    def test_windows_and_failed_fit(self):
        chunks=[(j,"s"+str(j),1+j*5,"A","T") for j in range(21)]
        windows0=list(windows(chunks,1,101,25,4))
        self.assertEqual({r[1] for _,_,g in windows0 for r in g},{r[1] for r in chunks})
        self.assertTrue(all(1<=a<=b<=101 and b-a<25 and len(g)<=4 for a,b,g in windows0))
        self.assertGreater(clearance(1,31,20,1,100),clearance(16,35,20,1,100))
        from unittest.mock import patch
        fine=import_module(MOD+".06_finemap")
        x=np.eye(4)
        model=fine.build_model(x,np.ones((4,1)),np.arange(4.),1.,1.)
        fake=dict(PIP=np.full((4,1),.25),converged=False,diagnostics={})
        with patch.object(fine,"fit_profile",return_value=fake):
            result=fine.estimate(model,x,dict(effects=1,meansq=1.,coverage=.95,purity=.5))
        self.assertEqual(result[1],"NONCONVERGED")


class TestChangePanel(unittest.TestCase):
    def test_bcfs_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            out=base_study(root,n=81,k=2,m=96,seed=903,groups=0,kind="bcf",exceptions=True)
            design(root,"a","H")
            regions(root)
            values=list(records(out/"06B_h/statistics.tsv"))
            self.assertTrue(any(int(r["N_Missing"])>0 for r in values))
            self.assertEqual(list(records(out/"06D_h/contrasts.tsv")),[])
            self.assertEqual(next(records(out/"06D_h/regions.tsv"))["Lead"],"1:5761:A:G")
