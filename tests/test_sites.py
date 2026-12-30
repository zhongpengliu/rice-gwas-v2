"""03D 的二倍体计数、边界和亚群测试，不依赖任何真实材料。"""
from fractions import Fraction
from pathlib import Path
import sys
import unittest

import numpy as np

BASE = Path(__file__).resolve().parents[1]
EXAMPLE = BASE/"tests/project.example"
sys.path[:0] = [str(BASE),str(BASE/"03_genotype_qc"/"scripts")]
from importlib import import_module
sites = import_module("03D_sites")



class SiteRules(unittest.TestCase):
    def setUp(self):
        self.cfg = sites.validate(sites.policy.parameters(EXAMPLE,"03D"))
        self.groups = {"P":list(range(20)), "Q":list(range(20,100))}

    def flags(self,gt):
        data = sites.statistics(np.array([gt],dtype=np.int8),self.groups)
        return {k for k,v in zip(sites.FAIL,sites.failures(data,self.cfg)) if v[0]}

    def test_alleles_and_phasing(self):
        self.assertEqual(sites.gt_matrix([b"0/00|11|01/1./."],5).tolist(),[[0,1,1,2,-1]])
        for v in (b"0/.",b"1/2",b".|1",b"1:1"):
            with self.subTest(v=v),self.assertRaises(ValueError):
                sites.gt_matrix([v],1)

    def test_aggregate_missing_boundary(self):
        gt = [0,2]*45+[-1]*10
        self.assertEqual(self.flags(gt),set())
        gt[-11]=-1
        self.assertEqual(self.flags(gt),{"MISSING"})

    def test_group_missing_boundary(self):
        gt = [-1]*4+[0,2]*48
        self.assertEqual(self.flags(gt),set())
        gt[4]=-1
        self.assertEqual(self.flags(gt),{"GROUP_MISSING"})
        self.cfg["max_group_missing"]=None
        self.assertFalse(self.flags(gt))

    def test_maf_and_minor_homozygote(self):
        self.assertFalse(self.flags([2]*95+[0]*5))
        self.assertEqual(self.flags([2]*96+[0]*4),{"LOW_MAF"})
        self.assertEqual(self.flags([0]*92+[1]*6+[2]*2),{"FEW_HOM"})
        self.assertFalse(self.flags([0]*91+[1]*6+[2]*3))

    def test_high_het(self):
        self.assertFalse(self.flags([1]*10+[2,0]*45))
        self.assertEqual(self.flags([1]*11+[2]*44+[0]*45),{"HIGH_HET"})

    def test_all_missing_and_monomorphic(self):
        self.assertEqual(self.flags([-1]*100),{"MISSING","GROUP_MISSING","NO_CALLS","FEW_HOM"})
        self.assertEqual(self.flags([0]*100),{"LOW_MAF","FEW_HOM"})

    def test_small_and_missing_groups(self):
        groups,skipped=sites.subgroups([dict(Subspecies=g) for g in ["","X","A","X","B","A"]],2)
        self.assertEqual(groups,{"X":[1,3],"A":[2,5]})
        self.assertEqual(skipped,{"":1,"B":1})
        self.groups={}
        self.assertNotIn("GROUP_MISSING",self.flags([-1]*9+[0]*41+[2]*50))

    def test_scalar_truth_with_overlaps(self):
        rng=np.random.default_rng(144)
        gt=rng.choice([-1,0,1,2],size=(2500,100),p=[0.093,0.71,0.085,0.112])
        data=sites.statistics(gt,self.groups)
        actual=np.array(sites.failures(data,self.cfg)).T.tolist()
        for line,observed in zip(gt.tolist(),actual,strict=True):
            m,a,b,c=[line.count(j) for j in (-1,0,1,2)]
            denom=a+b+c
            bad=any(Fraction([line[k] for k in group].count(-1),len(group))>Fraction(1,5)
                    for group in self.groups.values())
            expected=[not denom,m>10,bad,Fraction(2*min(a,c)+b,2*denom)<Fraction(1,20),
                      min(a,c)<3,Fraction(b,denom)>Fraction(1,10)]
            self.assertEqual(observed,expected)

    def test_bad_config(self):
        for key,v in [("min_maf",0),("min_maf",0.51),("max_missing",True),
                      ("min_group_samples",0),("min_homozygotes",-1),("bad",0.1)]:
            with self.subTest(k=key,v=v),self.assertRaises(ValueError):
                sites.validate({**self.cfg,key:v})
        self.cfg["sensitivity"]["max_missing"]=[0.1,0.1]
        with self.assertRaises(ValueError):
            sites.validate(self.cfg)


if __name__=="__main__":
    unittest.main()
