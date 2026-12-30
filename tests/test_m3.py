"""M3 单元验收。只用内存、临时目录和 Pixi 已提供的数值软件。"""
from collections import Counter
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as Obj
from unittest.mock import patch
import gzip
import sys
import unittest

import numpy as np
import pysam
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp,softmax
import susieinf

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"06_gwas/scripts"),str(BASE/"07_post_gwas/scripts")]
from common.settings import load_yaml
from common.post import DEFAULTS,post_options,post_parents,post_sections
from common.interfaces import validate_interfaces
from post_data import read_stats
import model_evidence as evidence
import region_logic as region
import regional_checks as checks
import fine_model as fine
from matched_ld import build_model,z_ld_ratio
import variance_profile as profile
magma = import_module("07A_magma")
consensus = import_module("07B_consensus")
finemap = import_module("07C_finemap")
B,C = DEFAULTS["07B"],DEFAULTS["07C"]


class Inputs(unittest.TestCase):
    def setUp(self):
        self.gwas = load_yaml(BASE/"tests/project.example")["gwas"]

    def test_separate_branches(self):
        self.assertEqual(set(post_parents("07A",{})),{"02E","03E","06A","06B"})
        self.assertNotIn("07A",post_parents("07B",{}))
        self.assertEqual(set(post_parents("07C",{})),{"07B","06B","06A","05B","05C","03E","02B"})
        self.assertIn("05H",post_parents("07B",{}))
        self.assertNotIn("05H",post_parents("07B",{"grading":"summary"}))

    def test_main_model_not_full_evidence(self):
        with self.assertRaisesRegex(ValueError,"完整分级"):
            post_sections({},self.gwas,["07B"])
        with self.assertRaisesRegex(ValueError,"07C"):
            post_sections({"consensus":{"grading":"summary"}},self.gwas,["07C"])
        selected,cfg = post_sections({"consensus":{"grading":"summary"}},self.gwas,["07B"])
        self.assertEqual(selected,["07B"])
        self.assertEqual(cfg["07B"]["extensions"],[])

    def test_only_requested_and_explicit_extensions(self):
        for item in self.gwas.values():
            if "enabled" in item:
                item["enabled"]=True
        post = {"magma":{"enabled":False},"consensus":{"enabled":True}}
        selected,cfg = post_sections(post,self.gwas,["07A","07B","07C"])
        self.assertEqual(selected,["07B"])
        self.assertIn("06P",post_parents("07B",cfg["07B"]))
        self.gwas["bpea"]["enabled"]=False
        selected,cfg = post_sections(post,self.gwas,["07C"])
        self.assertEqual(selected,["07C"])
        self.assertNotIn("06P",post_parents("07B",cfg["07B"]))
        self.assertEqual(post_sections(post,self.gwas,["07A"])[0],["07A"])

    def test_limits_and_unknown_keys(self):
        self.assertEqual(post_options({}),DEFAULTS)
        for name,key,value in (("consensus","max_snps",8001),("consensus","max_window_bp",500001),
              ("finemap","min_maf",.6),("finemap","coverage",1),("finemap","effects",False),
              ("consensus","direct_r2",0),("magma","upstream_bp",-1),("magma","enable",True)):
            with self.subTest(name=name,key=key),self.assertRaises(ValueError):
                validate_interfaces({}, {name:{key:value}})

    def test_bad_variant_schema(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"table.gz"
            with gzip.open(path,"wt") as f:
                f.write("Trait_ID\tN\tCHR\tN\n")
            with self.assertRaisesRegex(ValueError,"表头"):
                list(read_stats(path))

    def test_gene_strands(self):
        self.assertEqual(magma.extend(5000,6000,"+",12000,2000,1000),(3000,7000))
        self.assertEqual(magma.extend(5000,6000,"-",12000,2000,1000),(4000,8000))
        self.assertEqual(magma.extend(1,9900,"-",10000,2000,1000),(1,10000))
        for params in [(1,4,"."),(0,2,"+"),(20,19,"-"),(25,51,"+")]:
            with self.assertRaises(ValueError):
                magma.extend(*params,50,2,1)

    def test_global_bh_ties(self):
        q = magma.bh(dict(d=.4,c=.02,b=.02,a=.001))
        np.testing.assert_allclose([q[k] for k in "abcd"],[.004,.08/3,.08/3,.4])
        self.assertEqual(magma.bh({}),{})
        for val in (0,-1,1.01,float("nan")):
            with self.assertRaises(ValueError):
                magma.bh({"id":val})

    def test_no_markers_no_magma(self):
        with TemporaryDirectory() as tmp,patch.object(magma,"run_tool") as tool:
            self.assertEqual(magma.chromosome((Path(tmp),"2",[["g",2,3,4,5,"-",6,9]],[1,2],None,50)),{})
            tool.assert_not_called()


def h(pos,step="06B",p=1e-6,c="1"):
    return dict(step=step,key=f"{c}:{pos}:A:G",pos=pos,c=c,p=p,beta=1.,lod=None,qc="PASS")


class Evidence(unittest.TestCase):
    def test_strict_cutoffs(self):
        for val,take,passed in [(.01,False,False),(.009,True,False),(.0005,True,False),(.00049,True,True)]:
            self.assertEqual(evidence.eligible("06B",{"P":str(val)},.0005,.001,100),(take,passed))
        self.assertEqual(evidence.eligible("06M",{"P":".0005"},.0005,.001,100),(False,False))
        self.assertEqual(evidence.eligible("06H",{"P":".0008"},.0005,.001,100),(True,True))
        self.assertEqual(evidence.eligible("06H",{"P":".001"},.0005,.001,100),(False,False))

    def test_mlmm_selected_and_pass(self):
        for selected,want in (("0",False),("1",True)):
            self.assertEqual(evidence.eligible("06I",dict(P="1e-422",Selected=selected),.01,.02,50),(want,want))
        self.assertEqual(evidence.logp("1e-422"),-422.)
        with self.assertRaisesRegex(ValueError,"入选"):
            evidence.eligible("06I",dict(P="1e-21",Selected="NA"),.01,.02,50)

    def test_denominators(self):
        row=dict(Trait_ID="y",Not_In_Model_Panel=20,Filtered_In_Trait=5,Tested=75,Valid=73,Invalid=2)
        self.assertEqual(evidence.totals(row,100)["Tested"],75)
        for col in ["Tested","Invalid","Filtered_In_Trait","Not_In_Model_Panel"]:
            with self.assertRaises(ValueError):
                evidence.totals({**row,col:0},100)

    def test_rmvp_pre_and_post_collinear(self):
        summary=dict(Collinear=2,Model_Collinear=1,Trait_ID="t")
        counts=Counter(OK=70,MODEL_COLLINEAR=3,MAF=1)
        totals=dict(Not_In_Panel=0,Filtered=3,Valid=70)
        evidence.check_accounting("06M",summary,counts,totals)
        with self.assertRaises(ValueError):
            evidence.check_accounting("06M",{**summary,"Collinear":0},counts,totals)

    def test_no_common_leads(self):
        out=[]
        evidence.replication(out,"x","06H","BLINK",dict(N=72,Status="OK"),{"a":{}},{},{})
        rows = [dict(zip(evidence.COMPARISON,r,strict=True)) for r in out]
        self.assertEqual(rows[0]["Lead_Status"],"NOT_IN_PANEL")
        self.assertEqual(rows[1]["Comparable"],0)
        self.assertEqual(rows[1]["Replication_Rate"],"NA")

    def test_primary_lead_mismatch(self):
        lead=dict(Chrom_ID="1",Position="2",Beta="-1",Scope="TRAIT",P=".01",Start=1,End=4,VCF_Chrom="LG01")
        cols = {**lead,"Status":"OK","CHR":"1","POS":"2"}
        d=Obj(names={"1":"LG01"},limits={"1":100})
        evidence.check_leads(d,"t",{"key":lead},{"key":(cols,True)})
        with self.assertRaisesRegex(ValueError,"06C"):
            evidence.check_leads(d,"t",{"key":lead},{"key":({**cols,"Beta":"1"},True)})

    def test_duplicate_votes(self):
        hits=[h(1),h(2),h(3,"06M"),h(2,"06M"),h(1,"sxx"),h(1,"06O"),h(2,"06P")]
        self.assertEqual(region.counts(hits,.0001,.0002),(1,1,1,1))
        self.assertEqual(region.counts([h(1,p=.0001)],.0001,.0002),(1,0,1,0))

    def test_unavailable_interaction_not_zero(self):
        q=dict(c="1",start=1,end=120)
        self.assertEqual(consensus.epi_region(q,dict(status="NOT_CONVERGED"))[1:3],["NA","NA"])
        info=dict(status="OK",pairs=[],warning="No")
        self.assertEqual(consensus.epi_region(q,info)[1:3],[0,0])
        info["pairs"]=[([("1",20),("2",4)],True,True),([("1",80),("1",50)],False,True)]
        self.assertEqual(consensus.epi_region(q,info)[1:3],[1,1])


class Linkage(unittest.TestCase):
    def setUp(self):
        self.a,self.b = h(21),h(62,"06M")
        self.x = np.tile([0,0,2,2],8)
        self.y = np.tile([2,0,0,2],8)
        self.obs = np.ones(len(self.x),bool)
        self.cfg = {**B,"seed_bp":10,"merge_gap_bp":20}
        self.calls = {self.a["key"]:self.x,self.b["key"]:self.y}

    def test_common_genotypes_only(self):
        x = np.array([0,2,1,0,-1,1,2,2])
        y = np.array([1,0,2,-1,2,1,1,2])
        n,r = region.r2(x,y)
        self.assertEqual(n,6)
        self.assertAlmostEqual(r,np.corrcoef(x[[0,1,2,5,6,7]],y[[0,1,2,5,6,7]])[0,1]**2)
        self.assertIsNone(region.r2(x,np.zeros_like(y))[1])

    def test_minor_hom_both_sets(self):
        x = np.array([0,0,0,2,2,2,1,-1])
        mask=np.ones(len(x),bool)
        self.assertEqual(region.gt_check(x,mask,3),("PASS",[3,.125,3,.125]))
        mask[0]=False
        self.assertEqual(region.gt_check(x,mask,3)[0],"LOW_HOM_OBSERVED")
        self.assertEqual(region.gt_check(x,mask,4)[0],"LOW_HOM_PANEL")

    def test_two_distinct_models_seed(self):
        same = h(30,p=.0005)
        self.assertFalse(region.is_seed(same,[same,h(31)],10,.0001))
        self.assertTrue(region.is_seed(same,[same,h(40,"06L")],10,.0001))
        self.assertFalse(region.is_seed(same,[same,h(41,"06L")],10,.0001))
        self.assertFalse(region.is_seed(same,[same,h(30,"06L",c="2")],10,.0001))

    def test_merge_gap_and_bpea(self):
        self.assertEqual(region.physical([self.a,self.b],[],200,self.cfg),[[11,72]])
        self.assertEqual(region.physical([self.a,h(63)],[],200,self.cfg),[[11,31],[53,73]])
        self.assertEqual(region.physical([self.a],[(30,50),(49,80)],200,self.cfg),[[11,50]])

    def test_low_ld_pair_and_protected_cut(self):
        parts,note,values = region.split([11,72],[self.a,self.b],self.calls,self.obs,[],self.cfg)
        self.assertEqual((parts,note,values),([(11,31),(52,72)],"SPLIT_LOW_LD",[0,0]))
        parts,note,_ = region.split([11,72],[self.a,self.b],self.calls,self.obs,[(20,70)],self.cfg)
        self.assertEqual((parts,note),([(11,72)],"REVIEW_BPEA"))

    def test_observed_disagrees_or_missing(self):
        for mask,why in [(self.x==self.y,"REVIEW_LD_DISAGREEMENT"),(self.x==2,"REVIEW_MISSING_LD")]:
            pieces,note,_=region.split([11,72],[self.a,self.b],self.calls,mask,[],self.cfg)
            self.assertEqual((len(pieces),note),(1,why))

    def test_distant_bridge_prevents_cut(self):
        other=h(110)
        self.calls[other["key"]]=self.x
        pieces,note,_ = region.split([11,120],[self.a,self.b,other],self.calls,self.obs,[],self.cfg)
        self.assertEqual((len(pieces),note),(1,"KEEP_LINKED"))

    def test_direct_not_transitive(self):
        a,b = self.a,self.b
        anchor=h(42)
        group = dict(rep=a,leads={"06B":a,"06M":b},counts=(1,1,1,1),signal="SINGLE")
        edges = {(a["key"],anchor["key"]):.8,(anchor["key"],b["key"]):.7}
        regions=[dict(c="1",id=i,rep=r,rejected=False) for i,r in enumerate([a,anchor,b])]
        for value,expected in ((.59,"Tier 2"),(.60,"Tier 1"),(None,"NOT_GRADED")):
            edges[a["key"],b["key"]]=value
            self.assertEqual(len(set(region.clusters(regions,edges,.60).values())),1)
            self.assertEqual(consensus.grade(group,edges,"PASS",.0001,.0002,self.cfg)[-1],expected)

    def test_same_vote_per_model(self):
        best,leads = region.representative([self.a,h(62,p=.01),self.b],self.calls,.6,.0001,.0002)
        self.assertEqual(len(leads),2)
        self.assertEqual(best["key"],self.a["key"])

    def test_tier_equations(self):
        for counts,label in [((1,1,1,1),1),((3,3,3,0),1),((2,0,2,1),2),((2,0,2,0),3),
                            ((1,0,0,1),3),((0,0,0,2),3),((1,0,1,0),3),((0,0,0,1),3)]:
            self.assertEqual(region.tier(counts),"Tier "+str(label))

    def test_cross_chromosome_table(self):
        q = dict(id="q",rep=self.a,c="1")
        def run(regions,values):
            return consensus.cross_check("t",q,regions,{},values,self.calls,self.obs,self.cfg,[])
        self.assertEqual(run([q],{}),"LD_NOT_TESTED")
        other=h(22,c="2")
        self.calls[other["key"]]=self.y
        w = dict(id="w",rep=other,c="2",counts=(1,1,1,0),rejected=False)
        for r,label in [(.25,"WARN_INTERCHR_LD"),(.249,"PASS"),(None,"LD_PARTIAL_MISSING")]:
            self.assertEqual(run([q,w],{(self.a["key"],other["key"]):r}),label)

    def test_plink_empty_missing_and_failure(self):
        with TemporaryDirectory() as tmp:
            d=Obj(out=Path(tmp),bed=Path(tmp)/"x.bed",chr=["1"],task=Obj(jobs=1))
            calls={"a":self.x,"b":self.y,"c":self.x}
            for lines,msg in (("","LD_CALC_FAILED"),("a b 0\n","LD_PARTIAL_MISSING"),
                              ("b a 0\na b 0\n","重复"),("a c 0\n","不一致")):
                def mock(env,cmd,path,stdout):
                    (path/"ld.ld").write_text("SNP_A SNP_B R2\n"+lines)
                with patch.object(region,"run_tool",mock),self.assertRaisesRegex(ValueError,msg):
                    region.plink_ld(d,set(calls),calls)
            with patch.object(region,"run_tool",side_effect=RuntimeError("PLINK")),self.assertRaises(RuntimeError):
                region.plink_ld(d,set(calls),calls)

    def test_window_exact_and_overflow(self):
        self.assertEqual(list(region.tiles([1,500000],1,500000,500000,8000)),[(1,500000,2)])
        self.assertEqual(list(region.tiles([1,500001],1,500001,500000,8000)),[(1,500000,1),(500001,500001,1)])
        self.assertEqual(list(region.tiles(range(1,8002),1,8001,500000,8000)),[(1,8000,8000),(8001,8001,1)])
        self.assertEqual(list(region.tiles([],1,600000,500000,8000)),[])
        with self.assertRaises(ValueError):
            list(region.tiles([1,2,2],1,10,10,2))


class FineMapping(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(9017)
        self.n = n = 60
        x = rng.normal(size=(n,13))
        self.k = x@x.T/13
        self.cov = np.column_stack((np.ones(n),rng.normal(size=n)))
        self.g = rng.binomial(2,.45,(n,7)).astype(float)
        self.y = .6*self.g[:,2] + rng.normal(size=n)
        self.model = build_model(self.k,self.cov,self.y,.8,1.)
        self.keys = [f"1:{i+1}:A:G" for i in range(self.g.shape[1])]

    def test_gls_projection(self):
        x,z,kept=self.model.scores(self.g)
        w = np.linalg.inv(np.eye(self.n)+.8*self.k)
        c = self.cov
        p = w-w@c@np.linalg.inv(c.T@w@c)@c.T@w
        a = self.g.T@p@self.g
        norm = np.sqrt(np.diag(a))
        ld = a/np.outer(norm,norm)
        ref = np.sqrt(self.n)*(self.g.T@p@self.y)/(norm*np.sqrt(self.y@p@self.y))
        self.assertTrue(kept.all())
        np.testing.assert_allclose(x.T@x/self.n,ld,atol=1e-12,rtol=1e-12)
        np.testing.assert_allclose(z,ref,atol=1e-12,rtol=1e-12)
        self.assertLessEqual(z_ld_ratio(x,z,1.),1.)
        xx,zz,_ = self.model.scores(np.tile(self.g,(1,12)))
        self.assertLessEqual(z_ld_ratio(xx,zz,1.),1.)

    def test_permuting_all_inputs(self):
        ix=np.random.default_rng(2026).permutation(self.n)
        alt=build_model(self.k[np.ix_(ix,ix)],self.cov[ix],self.y[ix],.8,1.)
        x,z,_ = self.model.scores(self.g)
        a,b,_ = alt.scores(self.g[ix])
        np.testing.assert_allclose(x.T@x,a.T@a,atol=1e-11)
        np.testing.assert_allclose(z,b,atol=1e-12)

    def test_invalid_null_model(self):
        for k,c,y,v in [(self.k,self.cov,self.y,-.1),(-3*np.eye(self.n),self.cov,self.y,1.),
                         (self.k,np.ones_like(self.cov),self.y,0.),(self.k,self.cov,np.ones(self.n),.5)]:
            with self.assertRaises(ValueError):
                build_model(k,c,y,v,1.)

    def test_maf_and_missing(self):
        g = np.full((6,self.n),-1,dtype=int)
        g[0,:50]=0
        g[0,1]=1  # 1/(2*50)=0.01
        g[1,:51]=0
        g[1,4]=1
        g[2,:]=1
        g[3,:]=self.g[:,3]
        g[4,:]=self.g[:,4]
        valid=np.array([1,1,1,1,0,1],bool)
        x,z,ix,maf,count=fine.prepare_window(g,valid,.01,self.model)
        self.assertEqual(count,[1,2,1,0,2])
        self.assertEqual(list(ix),[0,3])
        self.assertEqual(maf[0],.01)
        fill = np.where(g[0]<0,.02,g[0])
        expected=self.model.scores(np.column_stack((fill,g[3])))[1]
        np.testing.assert_allclose(z,expected,atol=1e-11)

    def test_collinearity_after_whitening(self):
        x,z,keep = self.model.scores(np.column_stack((self.g[:,0],self.cov[:,1])))
        self.assertEqual(keep.tolist(),[True,False])
        self.assertEqual(x.shape,(self.n,1))

    def test_single_effect_closed_form(self):
        # 独立重算第 1 轮单效应后验。标准化下每个 x'x=n，积分似然仅依赖 z 和先验方差。
        x,z,_=self.model.scores(self.g)
        n=self.n
        def logbf(v):
            return -.5*np.log1p(v*n)+v*n*z*z/(2*(1+v*n))
        prior = minimize_scalar(lambda v:-logsumexp(logbf(v)),bounds=(0,1),method="bounded").x
        actual = profile.fit_profile(susieinf.susie,z,x.T@x/n,n,1,1.,limit=1)
        np.testing.assert_allclose(actual["PIP"][:,0],softmax(logbf(prior)),atol=2e-9,rtol=2e-9)
        self.assertFalse(fine.converged(actual))

    def test_pip_and_set_for_orthogonal_predictors(self):
        n = 128
        x = np.linalg.qr(np.random.default_rng(231).normal(size=(n,7)))[0]*np.sqrt(n)
        z = np.array([.08,.01,4.1,0.,-.2,.4,.02])
        stats,pip,sets,_=fine.solve(x,z,self.keys,{**C,"effects":1})
        self.assertIsNotNone(pip)
        var = stats[6] + n*stats[7]
        def logbf(v):
            return -.5*np.log1p(n*v/var)+n*v*z*z/(2*var*(var+n*v))
        best = minimize_scalar(lambda v:-logsumexp(logbf(v)),bounds=(0,1),method="bounded").x
        truth = softmax(logbf(best))
        np.testing.assert_allclose(pip,truth,atol=2e-7,rtol=2e-7)
        order = np.argsort(-truth)
        size = 1+np.searchsorted(np.cumsum(truth[order]),C["coverage"])
        self.assertEqual(set(sets[0][1]),set(order[:size]))

    def test_no_score_when_unconverged(self):
        x,z,_=self.model.scores(self.g)
        short = profile.fit_profile(susieinf.susie,z,x.T@x/self.n,self.n,5,1.,limit=1)
        with patch.object(fine,"fit_profile",return_value=short):
            stats,pip,sets,ties = fine.solve(x,z,self.keys,C)
            self.assertEqual((stats[1],pip,sets,ties),(1,None,[],[]))

    def test_projected_score_and_iteration_limits(self):
        d = dict(iterations=8,stable_sweeps=3,pip_delta=0,scaled_variance_delta=0,max_projected_score=2e-5)
        self.assertTrue(fine.converged(dict(converged=True,diagnostics=d)))
        for field,value in [("max_projected_score",2.01e-5),("stable_sweeps",2),("iterations",301),
                            ("pip_delta",1e-7),("scaled_variance_delta",1e-7)]:
            self.assertFalse(fine.converged(dict(converged=True,diagnostics={**d,field:value})))

    def test_wrong_z_or_non_psd(self):
        x,z,_=self.model.scores(self.g)
        with self.assertRaisesRegex(ValueError,"配套"):
            fine.solve(x,z*100,self.keys,C)
        with self.assertRaisesRegex(ValueError,"负特征值"):
            profile.fit_profile(susieinf.susie,[0,0],np.array([[1.,1.1],[1.1,1.]]),50,1,1.)

    def test_tied_boundary(self):
        p=np.array([[.90],[.05],[.05]])
        x=np.stack((self.g[:,0],self.g[:,1],self.g[:,1]),axis=1)
        ids=["1:1:A:G","1:2:A:G","1:11:A:G"]
        cs=profile.stable_sets(p,[[0,2]],x,ids,.95)
        self.assertEqual(cs,[[0,1]])
        ties=profile.boundary_ties(p,cs,ids,.95)
        self.assertEqual((ties[0]["inside"],ties[0]["outside"]),([ids[1]],[ids[2]]))
        cs2=profile.stable_sets(p,[[0,2]],self.g[:,:3],ids,.95)
        self.assertEqual(cs2,[[0,2]])

    def test_no_valid_variants_or_null(self):
        r=dict.fromkeys(fine.BASE.split(),"a")
        r.update(lo=0,hi=2)
        d=Obj(n=self.n,main={"t":dict(Null_Vg=1.,Null_Ve=1.)})
        idx=Obj(bed=np.zeros((2,(self.n+3)//4),np.uint8))
        for model,reason in [(None,"NO_VALID_NULL"),(self.model,"TOO_FEW_SNPS")]:
            rows={0:([],"NA"),1:([],"NA")}
            summary,pips,cs=fine.window(d,"t",r,idx,rows,np.ones(self.n,bool),model,C)
            self.assertEqual(len(summary),len(fine.SUMMARY.split())-1)
            self.assertEqual((summary[-2:],pips,cs),([reason,0],[],[]))


class Depth(unittest.TestCase):
    def setUp(self):
        self.folder = TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.d = Obj(ids=["x","y","z"],n=3,names={"1":"LG_08"},limits={"1":1000})
        self.q = dict(CHR="1",Rep_BP="501",Rep_SNP="1:501:A:G",Region_ID="a")
        self.g = np.array([0,2,-1])
        self.obs = np.ones(3,bool)

    def source(self,fields="GT:DP",values="0/0:0\t0/0:19\t1/1:."):
        path = Path(self.folder.name)/"mini.vcf"
        path.write_text("##fileformat=VCFv4.2\n##contig=<ID=LG_08,length=1000>\n"
                       '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">\n'
                       '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="dp">\n'
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tz\tx\ty\n"
                       "LG_08\t501\t.\tA\tG\t.\tPASS\t.\t"+fields+"\t"+values+"\n")
        return pysam.VariantFile(pysam.tabix_index(str(path),preset="vcf"))

    def test_depth_lookup_id_and_zero(self):
        with self.source() as vcf:
            rec=checks.depth_check(vcf,self.d,"t",self.q,self.g,self.obs,100)
            info=dict(zip(checks.DEPTH.split(),rec,strict=True))
            self.assertEqual(info["Depth_Status"],"PARTIAL_DP")
            self.assertEqual((info["N_DP"],info["Median_DP"],info["Median_DP_Missing"]),(2,9.5,0.))
            self.assertEqual(info["Median_DP_ALT"],"NA")

    def test_no_dp_not_a_broken_file(self):
        with self.source("GT","0/0\t1/1\t1/1") as vcf:
            self.assertEqual(checks.depth_check(vcf,self.d,"t",self.q,self.g,self.obs,100)[-1],"NO_DP")
            with self.assertRaisesRegex(ValueError,"未找到"):
                checks.depth_check(vcf,self.d,"t",{**self.q,"Rep_SNP":"1:501:A:C"},self.g,self.obs,100)

    def test_corrupt_vcf(self):
        path = Path(self.folder.name)/"bad.vcf.gz"
        path.write_bytes(b"\x1f\x8b\x08")
        with self.assertRaises((ValueError,OSError)):
            pysam.VariantFile(str(path))

    def test_complete_trigger_is_strictly_greater(self):
        for missing in (1,2):
            x = np.zeros(10,dtype=int)
            x[:missing]=-1
            q={**self.q,"Evidence_Tier":"Tier 1","Missing":missing/10,"Missing_Pheno":missing/10,"Signal_Count":1}
            idx = Obj(calls=lambda keys:{keys[0]:x}, index=lambda key:0)
            with patch.object(checks,"refit",return_value=(10-missing,["1","1",".4","OK"])) as refit, \
                 patch.object(checks,"depth_check",return_value=[]):
                _,complete,_=checks.diagnostics(None,"t",{"a":q},idx,{0:([],None,1,.05)},np.ones(10,bool),None,C)
                self.assertEqual(refit.call_count,int(missing>1))
                self.assertEqual(complete[0][4],10-missing)


class AdditionalGuards(unittest.TestCase):
    def test_unrelated_boundary_cannot_protect_split(self):
        a,b=h(21),h(62)
        calls={a["key"]:np.tile([2,0,0,2],6),b["key"]:np.tile([0,0,2,2],6)}
        parts,note,_=region.split([11,72],[a,b],calls,np.ones(24,bool),[(40,41)],{**B,"seed_bp":10})
        self.assertEqual((len(parts),note),(2,"SPLIT_LOW_LD"))

    def test_no_plot_without_usable_markers(self):
        idx=Obj(bed=np.zeros((2,5),np.uint8))
        q=dict(CHR="1",VCF_Chrom="LG1",Window_ID="w",Start=1,End=20,lo=0,hi=2)
        meta={i:(("1","id",i+1),"OK") for i in range(2)}
        with patch.object(checks,"run_tool") as tool:
            self.assertEqual(checks.ld_plot(Obj(n=20),"t",q,idx,np.ones(20,bool),meta,C,{}),"TOO_FEW_SNPS")
            tool.assert_not_called()

    def test_malformed_svg(self):
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"result.svg"
            path.write_text("<svg><text>ok</text></svg>")
            checks.verify_svg(path)
            path.write_text("<html/>")
            with self.assertRaises(ValueError):
                checks.verify_svg(path)
            path.write_text("<svg><text>")
            with self.assertRaises(checks.expat.ExpatError):
                checks.verify_svg(path)

    def test_bim_ref_alt_and_order(self):
        from study_data import marker_rows,read_covariates
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"bad.bim"
            path.write_text("1 1:101:A:G 0 101 A G\n")
            with self.assertRaises(ValueError):
                list(marker_rows(path))
            path.write_text("2 2:101:A:G 0 101 G A\n1 1:201:A:G 0 201 G A\n")
            with self.assertRaises(ValueError):
                list(marker_rows(path))
            path.write_text("Sample_ID\tIntercept\n1\t1\n001\t1\n")
            with self.assertRaisesRegex(ValueError,"顺序"):
                read_covariates(path,["001","1"])

    def test_window_all_tiles_must_be_present(self):
        with TemporaryDirectory() as tmp:
            folder=Path(tmp)
            (folder/"report.md").write_text("# 07B test\n~~~yaml\ngrading: legacy\nmax_window_bp: 10\nmax_snps: 3\n~~~")
            q=dict(Trait_ID="t",Region_ID="q",CHR="1",VCF_Chrom="LG1",Start=1,End=20,Rep_BP=2,
                   Rep_SNP="1:2:A:C",Evidence_Tier="Tier 1")
            row={**q,"Window_ID":"w","Region_Start":1,"Region_End":20,"Cut_Left":0,"Cut_Right":1,
                 "SNPs":1,"End":10}
            for name,item in (("regions.tsv",q),("windows.tsv",row)):
                (folder/name).write_text("\t".join(item)+"\n"+"\t".join(map(str,item.values()))+"\n")
            task=Obj(read=lambda step,key,name:folder/name)
            d=Obj(task=task,traits=["t"],names={"1":"LG1"},limits={"1":21})
            idx=Obj(positions={"1":[2,12]},offset={"1":0})
            with self.assertRaisesRegex(ValueError,"窗口存在缺口"):
                fine.load_windows(d,idx)
