"""05 检查跨程序顺序、亲缘矩阵、可移动性和失效检测。"""
import gzip
from importlib import import_module
import shutil
import tempfile
import unittest
from .fixtures import Path,SRC,example,call,records,np,config,yaml
from .test_genotype import build
from common.files import receive
from common.bed import decode,read,samples
from common.population import kinship,covariates

mod="05_population"
release=import_module(mod+".03_release")


def population(root,*additional,ancestry=True,standalone=False,ld=True):
    call(mod,"01",root,"lines","r1","--panel-run","r1",*additional)
    call(mod,"02",root,"lines","r1","--structure-run","r1",*([] if ancestry else ["--skip-ancestry"]))
    call(mod,"03",root,"lines","r1","--structure-run","r1","--ancestry-run","r1",
         *(["--standalone"] if standalone else []),*([] if ld else ["--skip-ld"]))
    return root/"panels/lines"/mod/"05C_r1"


class TestPopulation(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home=Path(temp.name)
        self.root=self.home/"first"

    def test_independent_release(self):
        ids,_=example(self.root,n=83,k=3,m=120)
        build(self.root)
        c=population(self.root,standalone=True)
        root=self.home/"another"
        new=root/c.relative_to(self.root)
        shutil.copytree(c,new)
        files=receive(root,new,"lines")
        self.assertTrue(all(p.is_relative_to(new) for p in files.values()))
        prefix=files["bed"].with_suffix("")
        self.assertEqual(samples(prefix),ids)
        x=decode(*read(prefix)).astype(float)
        self.assertFalse(np.any(x<0))
        x-=x.mean(axis=1,keepdims=True)
        x/=x.std(axis=1,keepdims=True)
        np.testing.assert_allclose(kinship(files["kinship"],len(ids)),x.T@x/len(x),atol=1e-8)
        self.assertEqual(covariates(files["covariates"],ids,4).shape,(len(ids),5))
        self.assertRaises(ValueError,covariates,files["covariates"],ids[::-1],4)
        scores=list(records(files["cv"]))
        self.assertEqual([r["K"] for r in scores],["2","3","4","5","6"])
        self.assertEqual([float(r["CV_Error"]) for r in scores if r["Selected"]=="1"],
                         [min(float(r["CV_Error"]) for r in scores)])
        self.assertEqual({r["Comparison_Group"] for r in records(files["panel"])},{"Group0","Group1","Group2"})
        pairs=sum(int(r["Pairs"]) for r in records(files["ld"]))
        self.assertEqual(pairs,3*120*119//2)
        # 独立交付副本原地换一个同长字节，不碰原批次。
        with files["bed"].open("r+b") as f:
            f.seek(3)
            value=f.read(1)[0]
            f.seek(3)
            f.write(bytes([value^1]))
        with self.assertRaisesRegex(ValueError,"交接内容已改变"):
            receive(root,new,"lines","bed")
        receive(self.root,c,"lines","bed")

    def test_unlabeled_fallback(self):
        example(self.root,n=73,k=2,m=83,groups=0,kind="bcf")
        build(self.root)
        cfg=yaml.safe_load((SRC/"config/genotype.yaml").read_text())
        cfg["population"].update(k_values=[2,3],pca_use=2,sparse_max_snps=90)
        config(self.root/"overrides.yaml",cfg)
        c=population(self.root,"--config",str(self.root/"overrides.yaml"),ld=False)
        files=receive(self.root,c,"lines")
        self.assertEqual(len(read(files["sparse_bed"].with_suffix(""))[0]),90)
        self.assertEqual(next(records(files["ld_summary"]))["State"],"NOT_REQUESTED")
        for r in records(files["panel"]):
            self.assertEqual(r["Group_Source"],"Ancestry")
            self.assertEqual(r["Comparison_Group"],r["Ancestry"] if r["Ancestry"]!="MIXED" else "")
            self.assertEqual(r["Subspecies"],"")
            self.assertNotIn("PC3",r)

    def test_explicit_skip(self):
        example(self.root,n=63,k=2,m=83,groups=0,exceptions=True)
        build(self.root)
        c=population(self.root,ancestry=False,ld=False)
        files=receive(self.root,c,"lines")
        self.assertEqual(list(records(files["cv"])),[])
        self.assertEqual({r["Group_Source"] for r in records(files["panel"])},{"UNAVAILABLE"})
        call(mod,"01",self.root,"lines","new","--panel-run","r1")
        call(mod,"03",self.root,"lines","cross","--structure-run","new","--ancestry-run","r1",
             "--skip-ld",fail="不是同一批")

    def test_ld_integrity(self):
        path=self.root.with_suffix(".gz")
        for line in ("20\t0.1\tNA\t0.4\tNA\t2","2\tNaN\tNA\t0.2\tNA\t2","50\t0.1\tNA\t0.2\tNA\t0"):
            with gzip.open(path,"wt") as f:
                f.write("#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n"+line+"\n")
            self.assertRaises(ValueError,release.decay,path,500)
