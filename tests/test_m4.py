"""M4 的规则验收。只用内存和临时合成文件，不读项目默认数据。"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as Obj
from unittest.mock import patch
import sys
import unittest

import numpy as np
import pysam
from scipy.stats import ttest_ind

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"06_gwas/scripts"),str(BASE/"07_post_gwas/scripts")]
from common.post import DEFAULTS,post_options,post_parents,post_sections
from common.interfaces import validate_interfaces
from common.candidate_tables import index,key,WINDOW,write_rows,read_gz
from common.batches import read_batches
import gene_evidence as genes
import hap_sites as sites
import hap_model as model
D,E,F,G=(import_module(s) for s in ("07D_functional","07E_prioritize","07F_haplotype","07G_correction"))
cfg=DEFAULTS["07F"]


class Rules(unittest.TestCase):
    def test_parents(self):
        self.assertEqual(set(post_parents("07D",{})),{"02E","03E","07B"})
        self.assertIn("06K",post_parents("07E",{}))
        self.assertNotIn("06K",post_parents("07E",{"source_model":"gemma"}))
        self.assertIn("06B",post_parents("07E",{"source_model":"gemma"}))
        self.assertNotIn("05D",post_parents("07F",{}))
        self.assertIn("05D",post_parents("07F",{"use_ancestry":True}))
        self.assertEqual(set(post_parents("07G",{})),{"06A","07E","07F"})

    def test_explicit_sources_exclude_current(self):
        spec={"batch_id":"s1","06A":"t1","07E":"c1","07F":"h1"}
        cfg={"correction":dict(enabled=True,source_runs=[spec]),"consensus":dict(enabled=True)}
        self.assertEqual(post_parents("07G",cfg["correction"]),{})
        self.assertEqual(post_sections(cfg,None,["07A","07B","07G"])[0],["07G"])

    def test_source_schema(self):
        spec={"batch_id":"s1","06A":"t1","07E":"c1","07F":"h1"}
        for item in ("old",{} ,dict(spec,batch_id="s2"),dict(spec,wrong="foo"),dict(spec,batch_id="../")):
            with self.subTest(entry=item),self.assertRaises(ValueError):
                validate_interfaces(post_gwas={"correction":{"source_runs":[spec,item]}})

    def test_reject_loose_config(self):
        for step,name,value in [("functional","ricepilaf",1),("prioritize","source_model","best"),
                ("prioritize","top_n",0),("prioritize","pip_min",1.01),("haplotype","min_groups",1),
                ("haplotype","site_max_missing",-1),("haplotype","site_max_het",float("nan"))]:
            with self.subTest(option=name),self.assertRaises(ValueError):
                post_options({step:{name:value}})

    def test_unique_keys(self):
        r=dict(Trait_ID="s",Region_ID="r",Gene_ID="g")
        self.assertEqual(len(index([r,dict(r,Trait_ID="t")])),2)
        with self.assertRaises(ValueError):
            index([r,r])
        with self.assertRaises(ValueError):
            index([dict(r,Gene_ID="")])

    def test_compressed_table(self):
        with TemporaryDirectory() as folder:
            p=Path(folder)/"a.tsv.gz"
            write_rows(p,["k"],[dict(k="x")])
            self.assertEqual(list(read_gz(p)),[dict(k="x")])
            with self.assertRaises(FileExistsError):
                write_rows(p,["k"],[])


class Annotation(unittest.TestCase):
    def test_annotation_modes(self):
        status=dict(snpeff="SOURCE_MATCH",ricepilaf="COMPATIBLE_4D",ricepilaf_scoring="REGISTERED")
        self.assertEqual(D.functional_mode(status,None),"COMPATIBLE_4D")
        self.assertEqual(D.functional_mode(status,False),"DISABLED_3D")
        self.assertEqual(D.functional_mode(dict(status,ricepilaf="DISABLED_3D"),None),"DISABLED_3D")
        for data in [dict(status,snpeff="DISABLED"),dict(status,ricepilaf="UNVERIFIED"),
                     dict(status,ricepilaf_scoring="NOT_REGISTERED")]:
            with self.assertRaises(ValueError):
                D.functional_mode(data,True)

    def test_aliases(self):
        seq=[dict(Chrom_ID="17",Reference_Chrom="LG_A"),dict(Chrom_ID="2",Reference_Chrom="LG_R")]
        self.assertEqual(D.names_by_chrom(seq,{"Ref09":"LG_A"}),{"17":"Ref09","2":"LG_R"})
        with self.assertRaises(ValueError):
            D.names_by_chrom(seq,{"A":"LG_A","B":"LG_A"})

    def test_allele_and_order(self):
        item=("9:1:C:G","9","altseq",1,"C","G")
        fields=["G","missense_variant","MODERATE","Demo","ID","transcript","TX"]+[""]*9
        line="ref\t1\t9:1:C:G\tC\tG\t.\tPASS\tANN="+"|".join(fields)
        self.assertEqual(list(D.consequences(line,item,"ref"))[0][6:9],["ID","Demo","TX"])
        for bad in (line.replace("\t1\t","\t2\t"),line.replace("ANN=G","ANN=A"),
                    line.replace("ANN=","XX="),line.replace("\tC\tG\t","\tG\tC\t"),
                    line+"ERROR_CHROMOSOME_NOT_FOUND",line+"WARNING_REF_DOES_NOT_MATCH_GENOME"):
            with self.assertRaises(ValueError):
                list(D.consequences(bad,item,"ref"))

    def test_empty_expected_and_empty_unexpected(self):
        self.assertEqual(D.score_rows({},[]),[])
        with self.assertRaises(ValueError):
            D.score_rows({},["g"])
        with self.assertRaises(ValueError):
            D.score_rows(dict(g=[1,0,-2,3]),["g"])

    def test_score_ties(self):
        data={"g2":[2,3,4,1],"g1":[2,1,4,3]}
        self.assertEqual([r[:2] for r in D.score_rows(data,data)], [("g1",10),("g2",10)])

    def test_mapping_and_te(self):
        with TemporaryDirectory() as folder:
            p=Path(folder)
            (p/"gff3").write_text("".join(f"x\td\tgene\t1\t2\t.\t+\t.\tID={g};Note={note}\n"
                    for g,note in [("gene:x","abc"),("y","retrotransposon"),("z","p")]))
            (p/"gene_map").write_text("Gene_ID\tAlternate_ID\ngene:x\tx1\ny\tA\nz\tA\nz\tB\n")
            (p/"compatibility").write_text("Resource\tStatus\nknown_genes\tUNVERIFIED\n")
            t=Obj(tables={"02E":["gene_map"]},read=lambda step,name:p/name)
            te,alias,known,report=genes.gene_annotations(t,["gene:x","y","z"])
            self.assertTrue(te["y"])
            self.assertEqual(alias["x"],alias["x1"])
            self.assertNotIn("A",alias)
            self.assertNotIn("B",alias)
            self.assertIsNone(known)
            self.assertEqual(sum(r[2]=="AMBIGUOUS" for r in report),2)


class Priorities(unittest.TestCase):
    def setUp(self):
        self.windows=[dict(Trait_ID="a",Region_ID="b",Window_ID="b_W0"+str(i),Start=l,End=h,
                           Cut_Left=i!=1,Cut_Right=i!=2) for i,l,h in [(1,1,100),(2,101,200)]]
        self.summary={key(w,WINDOW):{"Score_Eligible":"1"} for w in self.windows}
        self.pips={k:{95 if i==0 else 103:(.03 if i==0 else .96,False)}
                   for i,k in enumerate(self.summary)}

    def local(self):
        return genes.localized(75,110,self.windows,self.summary,self.pips,.1)

    def test_geometric_selection_not_maximum(self):
        w,status,pip,cs,d,note=self.local()
        self.assertEqual((w,pip,d),("b_W01",.03,0))
        self.assertIn("DISCORDANT",note)

    def test_geometric_tie_break(self):
        self.assertEqual(genes.choose_window(95,106,self.windows[::-1])["Window_ID"],"b_W01")
        self.assertEqual(genes.choose_window(97,124,self.windows)["Window_ID"],"b_W02")

    def test_no_artificial_cut_at_outer_edge(self):
        first=dict(self.windows[0],Start=90)
        self.assertIs(genes.choose_window(1,124,[first,self.windows[1]]),first)

    def test_nonconvergence_and_missing_marker(self):
        self.summary["a","b","b_W01"]["Score_Eligible"]="0"
        self.assertEqual(self.local()[0:2],("b_W02","PARTIAL_UNCONVERGED"))
        self.assertEqual(genes.localized(101,102,[self.windows[1]],self.summary,self.pips,.1)[1],"NO_SNPS")
        self.summary["a","b","b_W02"]["Score_Eligible"]="0"
        self.assertEqual(self.local()[1:5],("NO_CONVERGED_WINDOW","NA","NA","NA"))

    def test_cs_or_pip_boundary(self):
        for stats in ((.1,False),(.009,True)):
            self.pips["a","b","b_W01"]={95:stats}
            self.assertEqual(self.local()[4],1)

    def test_ties_and_non_te_only(self):
        rows=[dict(Gene_ID=g,Is_TE="YES" if g=="te" else "NO",Score=1,Max_PIP=.10,
                   MAGMA_P="NA",RicePilaf_Score="NA") for g in ("c","te","b","a")]
        _,chosen,ties=genes.select(rows,2)
        self.assertEqual([r["Gene_ID"] for r in chosen],["a","b"])
        self.assertEqual([r["Selected"] for r in ties],[1,1,0])

    def test_evidence_limits(self):
        q=dict(Trait_ID="a",Region_ID="b",Start=1,End=200,Evidence_Tier="Tier 1",Rep_SNP="s",
               InterChr_LD_Status="NA",Independent_Validation_Status="PENDING")
        g=dict(Window_Start=75,Window_End=110,Gene_ID="g",CHR="1")
        from decimal import Decimal
        def points(p,p_snp):
            m=dict(P=p,BH_Trait="NA",Status="OK")
            return E.gene_row(DEFAULTS["07E"],q,g,self.windows,m,{"s":("1",92)},{"s":Decimal(p_snp)},
                              self.summary,self.pips,{("a","b","g"):(3,-10,"w")},False,"NA",None,"4D")
        r=points(".001",".01")
        self.assertEqual([r[k] for k in ("Dim2","Dim3","Dim4")],[0,0,1])
        r=points(".00099",".00999")
        self.assertEqual(r["Score"],3)


class SiteRules(unittest.TestCase):
    def status(self,values):
        return sites.vet(np.array(values),cfg)[1]

    def test_order_of_reasons(self):
        self.assertEqual(self.status([-1]*20),"ALL_MISSING")
        self.assertEqual(self.status([-1]*20+[2]),"MONOMORPHIC")
        self.assertEqual(self.status([-1]*3+[1]*17),"HIGH_MISSING")
        self.assertEqual(self.status([1]*20),"HIGH_HET")

    def test_boundary_and_denominator(self):
        for values in [[-1]*2+[0]*17+[2],[1]*2+[0]*17+[2],[2]+[0]*99]:
            self.assertEqual(self.status(values),"PASS")
        self.assertEqual(self.status([-1]*2+[1]*2+[0]*16),"HIGH_HET")  # 2/18，分母为有分型者
        self.assertEqual(self.status([-1]+[2]*8+[0]),"PASS")

    def test_invalid(self):
        for values in ([],[0,1,3],[2,-2]):
            with self.assertRaises(ValueError):
                self.status(values)

    def test_full_and_partial_missing(self):
        x=np.array([[-1,-1],[2,-1],[1,0],[0,2],[2,0],[0,2]])
        labels,seq=sites.classify(x)
        self.assertEqual(labels.tolist(),["Untyped","Partial_Missing","Heterozygous",
                                          "Hap_001","Hap_002","Hap_001"])
        self.assertEqual(seq,{"Hap_001":"02","Hap_002":"20"})
        self.assertEqual(sites.classify(x[::-1])[0][::-1].tolist(),labels.tolist())

    def test_no_complete(self):
        x=np.zeros((10,10),int)
        np.fill_diagonal(x,1)
        self.assertTrue(all(self.status(site)=="PASS" for site in x.T))
        self.assertEqual(sites.classify(x)[1],{})

    def test_promoter_clipping(self):
        for strand,want in [("+",(1,8)),("-",(18,20))]:
            self.assertEqual(sites.region(dict(Start="9",End=17,Strand=strand),20,21)["PromoterFallback"],want)

    def test_real_bcf_and_raw_depth(self):
        # 同一掩蔽 GT，在 DP 完整、全缺、无定义的 VCF 上均保持正式分组。
        with TemporaryDirectory() as folder:
            root=Path(folder)
            ids=[f"s{i}" for i in range(20)]
            def write(name,positions,dp):
                path=root/(name+".vcf")
                with path.open("x") as f:
                    print("##fileformat=VCFv4.2\n##contig=<ID=cn,length=200>",file=f)
                    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',file=f)
                    if dp is not None:
                        print('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',file=f)
                    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",*ids,sep="\t",file=f)
                    for p in positions:
                        gt=["./." if p==20 else "0/0" if i%2 else "1/1" for i in range(20)]
                        fmt="GT"
                        if dp is not None:
                            fmt="GT:DP"
                            gt=[f"{g}:{dp}" for g in gt]
                        print("cn",p,".","C","A",60,"PASS",".",fmt,*gt,sep="\t",file=f)
                gz=pysam.tabix_index(str(path),preset="vcf",keep_original=True)
                stream=pysam.VariantFile(gz)
                self.addCleanup(stream.close)
                return stream
            source=write("masked",[10,20,40],13)
            bcf=root/"masked.bcf"
            with pysam.VariantFile(str(bcf),"wb",header=source.header) as dest:
                for marker in source:
                    dest.write(marker)
            import pysam.bcftools as bcftools
            bcftools.index(str(bcf),catch_stdout=False)
            stream=pysam.VariantFile(bcf)
            self.addCleanup(stream.close)
            r=Obj(task=Obj(cfg=cfg),ids=ids,names={"6":"cn"},length={"6":200},masked=lambda c:stream,
                  panel=write("main",[10,40],15))
            def query(pos,strand="+"):
                return sites.Reader.gene(r,dict(CHR="6",Start=pos,End=pos+1,Strand=strand),12)
            y=np.sin(np.arange(20))+np.arange(20)%2
            q,k=np.ones((20,1)),np.eye(20)
            matched=[]
            for i,(dp,status) in enumerate([(12,"OK"),(".","NO_OBSERVED_DP"),(None,"FORMAT_DP_ABSENT")]):
                r.raw=write("raw"+str(i),[10,20,40],dp)
                g=query(10)
                self.assertEqual(g.status,"OK")
                use,main=F.main_test(y,q,k,g,cfg)
                self.assertEqual(main.status,"OK")
                self.assertEqual(F.diagnostics(y,q,k,g,np.ones(20),cfg)[0],status)
                matched.append((int(use.sum()),main.p))
                self.assertEqual(query(20).status,"NO_ELIGIBLE_SITE")
                self.assertEqual(query(20).scope,"GeneBody")
                self.assertEqual(query(13).scope,"PromoterFallback")
                self.assertEqual(query(32,"-").status,"OK")
                self.assertEqual(query(100).status,"NO_VARIANTS")
            self.assertEqual(len(set(matched)),1)
            r.raw=write("mismatch",[20,40],None)
            with self.assertRaisesRegex(ValueError,"身份不一致"):
                query(10)
            r.raw=write("changed",[10,20,40],11)
            r.panel=write("badpanel",[10,20,40],11)
            r.masked=lambda c:write("changedvariant",[10,40],15)
            with self.assertRaisesRegex(ValueError,"03E"):
                query(20)


class Inference(unittest.TestCase):
    def setUp(self):
        self.n=24
        x=np.arange(self.n)
        self.y=np.cos(x/2)+x%2
        self.k=np.eye(self.n)
        self.q=np.ones((self.n,1))
        self.h=(x%2).reshape(-1,1).astype(float)
        self.labels=np.array(["Hap_a","Hap_b"]*12,dtype=object)

    def test_identity_k_equals_pooled_t(self):
        r=model.test_contrast(self.y,self.q,self.h,self.k)
        self.assertEqual(r.status,"OK")
        self.assertAlmostEqual(r.p,ttest_ind(self.y[::2],self.y[1::2]).pvalue,13)

    def test_constant_pc(self):
        a=model.test_contrast(self.y,self.q,self.h,self.k)
        b=model.test_contrast(self.y,np.column_stack([self.q,self.q]),self.h,self.k)
        self.assertAlmostEqual(a.p,b.p,12)
        self.assertEqual(b.df,1)

    def test_exact_and_partial_alias(self):
        q=np.column_stack((self.q,self.h))
        self.assertEqual(model.test_contrast(self.y,q,self.h,self.k).status,"NOT_ESTIMABLE")
        extra=np.column_stack((self.h,np.arange(self.n)%3))
        self.assertEqual(model.test_contrast(self.y,q,extra,self.k).status,"PARTIAL_ALIAS")

    def test_zero_residual(self):
        self.assertEqual(model.test_contrast(self.h[:,0],self.q,self.h,self.k).status,"ZERO_RESIDUAL_VARIANCE")

    def test_invalid_k(self):
        k=self.k.copy()
        k[0,0]=-2
        self.assertEqual(model.test_contrast(self.y,self.q,self.h,k).status,"INVALID_KINSHIP")
        k[0,0]=float("nan")
        self.assertEqual(model.test_contrast(self.y,self.q,self.h,k).status,"NONFINITE_INPUT")

    def test_common_groups_missing_phenotype(self):
        labels=np.array(["Hap_a"]*10+["Hap_b"]*5+["Hap_c"]*4+["Untyped"]*5)
        g=Obj(labels=labels,status="OK")
        mask,main=F.main_test(self.y,self.q,self.k,g,cfg)
        self.assertEqual((int(mask.sum()),main.status),(15,"OK"))
        self.y[13]=np.nan
        mask,main=F.main_test(self.y,self.q,self.k,g,cfg)
        self.assertEqual((int(mask.sum()),main.status),(10,"TOO_FEW_GROUPS"))

    def test_untyped_never_formal(self):
        self.labels[:6]="Untyped"
        depth=(np.ones((3,self.n)),np.ones((3,self.n))*10,True)
        g=Obj(labels=self.labels,status="OK",depth=depth)
        mask,main=F.main_test(self.y,self.q,self.k,g,cfg)
        state,other,warn,*_=F.diagnostics(self.y,self.q,self.k,g,np.ones(self.n),cfg)
        self.assertEqual((main.status,other.status,state),("OK","OK","OK"))
        self.assertIn("UNTYPED_RATE",warn)
        self.assertFalse(mask[:6].any())

    def test_missing_dp_cannot_reject_main(self):
        states=[]
        for n,has in [(2,True),(0,True),(0,False)]:
            counts=np.full((3,self.n),n)
            values=np.full((3,self.n),10. if n else np.nan)
            g=Obj(labels=self.labels,status="OK",depth=(counts,values,has),scope="GeneBody",audit=[],
                  sequences={"Hap_a":"0","Hap_b":"2"})
            d=Obj(y={"s":self.y},ids=list(map(str,range(self.n))),n=self.n,cov=self.q)
            row,depth,_=F.analyse(("s","r","g"),d,self.k,g,np.array(["g"]*self.n),np.ones(self.n),cfg)
            r=dict(zip(F.TEST.split(),row,strict=True))
            states.append((r["N_QK"],r["Haplotype_Test_Status"],r["QK_Net_Contrast_P"]))
            self.assertEqual(depth[0][-1],"OK" if n else "NO_OBSERVED_DP" if has else "FORMAT_DP_ABSENT")
        self.assertEqual(len(set(states)),1)
        self.assertEqual(states[0][:2],(self.n,"OK"))

    def test_inestimable_keeps_dp(self):
        g=Obj(labels=self.labels,status="OK",depth=(np.ones((3,self.n)),np.ones((3,self.n))*10,True))
        _,r=F.main_test(self.y,np.column_stack((self.q,self.h)),self.k,g,cfg)
        self.assertEqual(r.status,"NOT_ESTIMABLE")
        self.assertEqual(F.diagnostics(self.y,self.q,self.k,g,np.ones(self.n),cfg)[0],"OK")

    def test_common_subset_and_both_directions(self):
        a=self.labels.copy()
        a[:3]="Untyped"
        b=self.labels.copy()
        b[5:8]="Partial_Missing"
        peak=self.h[:,0].copy()
        peak[-1]=np.nan
        rows=list(model.pairs(self.y,self.q,self.k,dict(x=a,y=b),peak,cfg))
        self.assertEqual(len(rows),12)
        for x,y,mode,with_peak,n,df,p,state in rows:
            self.assertEqual(n,17 if with_peak else 18)
            if mode=="given_other":
                self.assertEqual((state,p),("NOT_ESTIMABLE","NA"))


class Correction(unittest.TestCase):
    def batch(self,tag,selection,values):
        tests={}
        for t,ps in values.items():
            for i,p in enumerate(ps):
                tests[t,"R",str(i)]=dict(QK_Net_Contrast_P=p,High_QK_P="1e-99")
        return Obj(label=tag,covered=set(selection),selected=set(selection),family={"s1","s2","zero"},
                   tests=tests,candidates={key:{} for key in tests},definition=lambda:1,
                   paths={step:Path(f"{step}_{tag}/inputs.tsv") for step in ("06A","07E","07F")})

    def test_hand_calculation(self):
        values=dict(low=.01,high=.04,missing=None)
        self.assertEqual(G.bh(values,2),dict(low=.02,high=.04,missing="NA"))
        self.assertEqual(G.bh(values,3),dict(low=.03,high=.06,missing="NA"))

    def test_avoid_double_correction(self):
        a=self.batch("a",["s1","zero"],{"s1":[".01",".04","NA"]})
        b=self.batch("b",["s2"],{"s2":[".02"]})
        rows,coverage=G.correct([a,b])
        for r,expected in zip(rows,[.04,.04*4/3,"NA",.04],strict=True):
            if expected=="NA":
                self.assertEqual(r["BH_Planned"],"NA")
            else:
                self.assertAlmostEqual(r["BH_Planned"],expected,15)
        self.assertEqual([r["M_Trait"] for r in rows],[2,2,2,1])
        self.assertEqual([r["M_Batch"] for r in rows],[3,3,3,1])
        self.assertEqual(coverage[-1][2:4],["ZERO_CANDIDATES",0])
        self.assertEqual((rows,coverage),G.correct([b,a]))

    def test_ties_and_invalid(self):
        self.assertEqual(G.bh({"one":.8,"two":.8,"three":None},3),dict(one=1.,two=1.,three="NA"))
        for v in (-1,0,1.1,float("nan")):
            with self.assertRaises(ValueError):
                G.bh({"x":v},1)
        with self.assertRaises(ValueError):
            G.bh({"x":.1},0)

    def test_partial_plan(self):
        rows,coverage=G.correct([self.batch("a",["s1"],{"s1":[".02"]})])
        self.assertEqual((rows[0]["M_Planned"],rows[0]["BH_Planned"]),("NA","NA"))
        self.assertEqual(coverage[-1][2],"MISSING_BATCH")

    def test_zero_candidates(self):
        rows,coverage=G.correct([self.batch("a",["s1","s2","zero"],{})])
        self.assertEqual(rows,[])
        self.assertTrue(all(row[-1]==0 and row[2]=="ZERO_CANDIDATES" for row in coverage))

    def test_zero_candidate_overlap_is_not_allowed(self):
        a=self.batch("a",["s1","zero"],{})
        b=self.batch("b",["s2","zero"],{})
        with patch("common.batches.Batch",side_effect=[a,b]),self.assertRaisesRegex(ValueError,"重复性状"):
            read_batches(None,None,[{"batch_id":"a"},{"batch_id":"b"}])

    def test_mixed_definitions(self):
        a=self.batch("a",["s1"],{})
        b=self.batch("b",["s2"],{})
        b.definition=lambda:2
        with patch("common.batches.Batch",side_effect=[a,b]),self.assertRaisesRegex(ValueError,"规则不一致"):
            read_batches(None,None,[{"batch_id":"a"},{"batch_id":"b"}])


if __name__=="__main__":
    unittest.main()
