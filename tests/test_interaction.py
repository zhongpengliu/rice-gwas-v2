"""用结构不同的两套独立模拟数据检查 GMAT、候选分母和未收敛隔离。"""
import json
import tempfile
import unittest
from .fixtures import Path,np,call,example,records
from .test_genotype import build,prepare
from .test_phenotype import traits
from .test_population import population


def family(root):
    # 平衡重复模拟的独立残差支持方差分量估计。只在模拟数据中明确保留这些已知重复。
    rng=np.random.default_rng(2026)
    n,m=192,512
    x=rng.choice([-1,1],(n,m))
    groups=rng.choice([-1,1],(32,m)).repeat(6,axis=0)
    x=np.where(rng.random((n,m))<.60,groups,x)
    x[1::6]=x[::6]
    y=x@rng.normal(size=m)/np.sqrt(m)+1.7*x[:,5]*x[:,351]+rng.normal(size=n)
    example(root,n=n,m=m//2,k=2,groups=0,design=(x+1,y))
    base=prepare(root)
    header,*lines=(base/"03B_r1/review.tsv").read_text().splitlines()
    checked=[r[:-2]+"\tKEEP\tIndependent simulated residuals" for r in lines]
    (root/"choices.tsv").write_text("\n".join([header,*checked])+"\n")
    call("03_genotype_qc","03",root,"lines","r1","--sample-run","r1","--decisions","choices.tsv")


def interaction(root):
    traits(root)
    population(root,ancestry=False,ld=False)
    call("06_gwas","01",root,"measure","a","--trait-run","r1","--panel-run","r1","--trait","H")
    call("06_gwas","02",root,"measure","h","--input-run","a","--trait","H")
    call("06_gwas","03",root,"measure","i","--association-run","h","--model","remmax")
    call("06_gwas","04",root,"measure","d","--association-run","h")
    call("06_gwas","08",root,"measure","batch","--input-run","a","--region-run","d","--secondary-run","i")
    d=root/"studies/measure/06_gwas/06C_i"
    return json.loads((d/"interaction.json").read_text()),list(records(d/"interaction.tsv"))


class TestInteraction(unittest.TestCase):
    def test_components(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            family(root)
            audit,rows=interaction(root)
            self.assertEqual(audit["variance_fit"],"CONVERGED")
            m=audit["n_snps_30k"]
            self.assertEqual(audit["M_pairs"],m*(m-1)//2)
            self.assertTrue(all(r["SIG_BONF"] in ("Yes","No") for r in rows))
            self.assertTrue(any({r["SNP1"],r["SNP2"]}=={"1:601:A:G","2:11401:A:G"} for r in rows))

    def test_nonconvergence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            example(root,n=183,k=3,m=240,seed=808)
            build(root)
            audit,rows=interaction(root)
            self.assertEqual(audit["variance_fit"],"NOT_CONVERGED")
            self.assertIsNone(audit["n_sig_bonf"])
            self.assertIsNone(audit["n_sig_bh_fdr"])
            self.assertTrue(rows)
            self.assertTrue(all(r["SIG_BONF"]==r["SIG_BH_FDR"]=="NA" for r in rows))
