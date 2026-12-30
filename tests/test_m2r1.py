"""M2r1 单元边界。只用内存数据和临时文件，不接触任何外部面板。"""
from importlib import import_module
import json
import logging
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import null_space

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE), str(BASE/"06_gwas/scripts")]
from common.association import REMMAX_DEFAULTS, association_sections
from common.settings import load_yaml
from simulate_remmax import make
from farmcpu_audit import scans, FarmAudit
from study_data import check_response
from models.remmax_calls import complete
from models import remmax_variance as variance
aa = import_module("06O_remmax")


def loop(i, seq, count):
    return (f"Current loop: {i} out of maximum of 10 \nseqQTN: \n{seq} \n"
            f"number of covariates in current loop is: \n{count} \nscanning... \n")


class FarmChecks(unittest.TestCase):
    def test_stop_after_scan(self):
        text = loop(1,"NULL",2) + "Current loop: 2 out of maximum of 10 \nTop snps have little effect, set seqQTN to NULL!\n"
        self.assertEqual(scans(text,2,50),[[]])

    def test_malformed_log(self):
        for item in (loop(1,"12",3),loop(1,"1 1",4),loop(2,"NULL",2),loop(1,"3",2),
                     loop(1,"?",3),loop(1,"NULL",2)+"scanning...\n",loop(1,"1",3)[:-16]):
            self.assertFalse(scans(item,2,10))

    def diagnostic(self, mode):
        # 首位点已过滤，日志里的 1 映回实际第 2 行。最后 1 个样本未入模。
        n = 65
        q = np.arange(n)%2
        pc = np.arange(n)//2%2
        near = q.copy()
        near[3] = 1-near[3]
        same = q.copy()
        same[-1] = 2
        x = np.stack([np.zeros(n), q, same, 2-q, near, q+pc])
        with TemporaryDirectory() as work:
            path = Path(work)/"r.log"
            path.write_text(loop(1,"NULL",1)+loop(2,"1",2) if mode!="unverified" else "")
            a = FarmAudit("T",path,np.array([1,0,0,0,0,0]),np.arange(n)<n-1,
                          np.c_[np.ones(n),pc],x,"OK")
            index = {"identical":2,"complement":3,"near":4,"span":5,"self":1}.get(mode,2)
            code = a.explain(index,"marker","NA","NA","0" if mode=="floor" else "NA",mode=="floor")
            if a.keys:
                a.keys[1] = "pseudo"
            _,loops,rows = a.report([None]*11+[1])
            return code,loops,rows[0]

    def test_filtered_reindex(self):
        code,loops,row = self.diagnostic("identical")
        self.assertEqual((code,loops[-1][5],row[5],row[6]),("MODEL_COLLINEAR","pseudo","IDENTICAL","pseudo"))

    def test_complement(self):
        self.assertEqual(self.diagnostic("complement")[2][5],"COMPLEMENT")

    def test_linear_combination(self):
        self.assertEqual(self.diagnostic("span")[2][5],"IN_DESIGN_SPAN")

    def test_near_ld(self):
        self.assertEqual(self.diagnostic("near")[0],"INVALID_STAT")

    def test_selected_marker_not_own_proxy(self):
        self.assertEqual(self.diagnostic("self")[2][5],"SELECTED_QTN")

    def test_unknown_not_collinear(self):
        self.assertEqual(self.diagnostic("unverified")[2][5],"UNVERIFIED_LOOP")

    def test_floor(self):
        self.assertEqual(self.diagnostic("floor")[0],"INTERNAL_FLOOR")


class Calls(unittest.TestCase):
    def setUp(self):
        self.g = np.array([[0,1,-1,2,0,-1,2],[0,-1,1,1,0,1,2],[-1,2,0,0,-1,0,2]],dtype="i1")
        self.ids = np.array(["z","NA","01","1","F","X","01.2"])
        self.keys = np.array(["2:3:A:G","6:4:T:C","7:8:G:T"])

    def test_units_do_not_change_rank(self):
        pc = np.linspace(0.,1.,39)
        covariates = np.c_[np.ones(len(pc)),pc]
        for scale in (1e-32,1e-6,1.,1e32):
            self.assertEqual(check_response(scale*pc**2,covariates,30),"OK")
            self.assertEqual(check_response(scale*pc,covariates,30),"CONSTANT_OR_CONFOUNDED")
            self.assertEqual(check_response(np.full(39,scale),covariates,30),"CONSTANT_OR_CONFOUNDED")

    def test_permutation_and_blocks(self):
        rows,cols = np.array([1,0,2]),np.array([3,4,2,1,5,0,6])
        for mode in ["frequency","mode"]:
            x = complete(self.g,self.ids,self.keys,mode,22)
            swapped = complete(self.g[rows][:,cols],self.ids[cols],self.keys[rows],mode,22)
            np.testing.assert_array_equal(x[rows][:,cols],swapped)
            np.testing.assert_array_equal(x[:1],complete(self.g[:1],self.ids,self.keys[:1],mode,22))
            self.assertTrue((x>=0).all())
            self.assertTrue((x[self.g>=0]==self.g[self.g>=0]).all())
        self.assertEqual(x[0,2],0)
        self.assertEqual(x[1,1],1)

    def test_invalid_fill(self):
        for row in ([-1]*7,[0]*6+[-1],[0]*6+[3]):
            with self.assertRaises(ValueError):
                complete(np.array([row]),self.ids,self.keys[:1],"frequency",22)

    def test_frequency_draws_only_observed(self):
        x = np.array([[0,2]+[-1]*100])
        y = complete(x,np.arange(102),["v"],"frequency",5)
        self.assertEqual(set(y.ravel()),{0,2})

    def test_options(self):
        cfg = load_yaml(BASE/"tests/project.example")["gwas"]
        cfg["remmax"] = {"enabled":False}
        self.assertEqual(association_sections(cfg,["06O"])["06O"],REMMAX_DEFAULTS)
        for key,val in [("max_iter",True),("max_iter",0),("max_iter",201),("seed",-1),("seed",2**32),
                        ("imputation","legacy"),("imputation","random"),("force_converge",True)]:
            with self.assertRaises(ValueError):
                association_sections({**cfg,"remmax":{key:val}},["06O"])


class StrictFit(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(333)
        x = rng.normal(size=(23,40))
        k = x @ x.T / 40
        self.matrices = [k,k*k]
        self.y = rng.normal(size=len(k))

    def test_likelihood_and_gradient(self):
        # 独立构造与截距正交的对比空间，由有限差分检查梯度。
        q = null_space(np.ones((1,len(self.y))))
        v = np.array([.3,1.,.7])
        mats = [*self.matrices,np.eye(len(self.y))]
        def value(v):
            r = q.T@sum(a*b for a,b in zip(v,mats))@q
            z = q.T@self.y
            return .5*(np.linalg.slogdet(r)[1]+np.log(len(z)+1)+z@np.linalg.solve(r,z))
        actual, grad = variance.objective(v,self.y,mats)
        self.assertAlmostEqual(value(v),actual,places=10)
        diff = [(value(v+h)-value(v-h))/2e-5 for h in np.eye(3)*1e-5]
        np.testing.assert_allclose(grad,diff,rtol=1e-7,atol=1e-7)

    def test_nonidentifiable(self):
        v = np.eye(len(self.y))
        attempts,vc = variance.estimate(None,[v,v],self.y,500)
        self.assertIsNone(vc)
        self.assertEqual(attempts[-1]["Status"],"NOT_IDENTIFIABLE")

    def test_trace_strict(self):
        t = variance.Trace()
        def msg(s):
            t.emit(logging.makeLogRecord(dict(msg=s)))
        for line in ("###Round: 1###","Norm of gradient vector for last iteration: 1e-9",
                     "Norm of update vector: 1e-10","Updated variances: 1 2 3"):
            msg(line)
        vc = np.array([1.,2.,3.])
        self.assertEqual(t.verdict(vc,200),"UNVERIFIED")
        msg("Variances converged.")
        self.assertEqual(t.verdict(vc,200),"CONVERGED")
        for value in ([0.,2.,3.],[np.nan,2.,3.],[1.,1.,3.],[np.inf,2.,3.]):
            self.assertEqual(t.verdict(value,200),"UNVERIFIED")
        for g,c in [(1e-6,1e-10),(1e-10,1e-8),(np.nan,1e-12),(1e-12,np.inf)]:
            t.gradient,t.update = g,c
            self.assertEqual(t.verdict(vc,200),"UNVERIFIED")
        t.gradient,t.update = .03,.001
        t.labels = [False]
        self.assertEqual(t.verdict(vc,200),"UNVERIFIED")
        self.assertEqual(t.verdict(vc,1),"NOT_CONVERGED")
        msg("Variances converged.")
        self.assertEqual(t.verdict(vc,1),"UNVERIFIED")

    def test_retry_is_bounded_and_not_driven_by_hits(self):
        # 构造控制流，不作为真实求解器收敛的证据。
        trace = variance.Trace()
        trace.rounds = [1]
        result = np.array([.5,.2,.3])
        failed = ("NOT_CONVERGED",np.ones(3),trace)
        success = ("CONVERGED",result,trace)
        for limit, diagnostic, expected in [(200,"INTERIOR_EVIDENCE",1),(500,"INTERIOR_EVIDENCE",2),
                                             (1000,"BOUNDARY_EVIDENCE",1),(2000,"INCONCLUSIVE",2)]:
            with patch.object(variance,"native_fit",side_effect=[failed,success]) as fit, \
                 patch.object(variance,"diagnose",return_value=(diagnostic,"NA",0)):
                rows,vc = variance.estimate(None,self.matrices,self.y,limit)
                self.assertEqual(fit.call_count,expected)
                self.assertEqual(len(rows),expected)
                self.assertLessEqual(sum(r["Max_Iterations"] for r in rows),limit)
                self.assertIs(vc,result if expected==2 else None)

    def test_unverified_is_not_retried(self):
        with patch.object(variance,"native_fit",return_value=("UNVERIFIED",np.ones(3),variance.Trace())) as fit:
            _,vc = variance.estimate(None,self.matrices,self.y,500)
            self.assertIsNone(vc)
            self.assertEqual(fit.call_count,1)

    def test_bad_statistics_never_enter_bh(self):
        values = {(1,2):(1,1,2,.1,1e-11),(2,3):(1,1,2,.1,0),(3,4):(1,0,2,.1,1e-18),
                  (5,6):(1,1,2,.1,np.nan),(7,8):(1,1,-4,.1,.01)}
        q,strict,bh,_ = aa.adjust(values,100000,.05,"CONVERGED")
        self.assertEqual(set(q),{(1,2)})
        self.assertEqual(strict,bh)
        self.assertAlmostEqual(q[1,2],1e-6)
        for state in ("NOT_CONVERGED","UNVERIFIED","NOT_IDENTIFIABLE"):
            self.assertEqual(aa.adjust(values,100000,.05,state),({},set(),set(),["NA"]*5))


class DeliveryChecks(unittest.TestCase):
    """以受控的工具返回值检查 06O 的最终交付边界。"""

    def exercise(self, case, markers=448):
        def fake(env, cmd, work, log):
            if case=="exit":
                raise RuntimeError("模拟外部程序中断")
            if case=="corrupt":
                return
            ok = case not in ("unverified","leaked")
            item = {"Attempt":1,"Status":"CONVERGED" if ok else "UNVERIFIED",
                    "A":.1,"AA":.2,"E":1.,"Gradient":5e-10,"Relative_Update":2e-10}
            (work/"fit.json").write_text(json.dumps([item]))
            if case=="unverified":
                return
            np.savetxt(work/"epiAA.var.txt",[.1,.2,1.])
            header = "snp_0 snp_1 eff var chi p_app p"
            raw = [] if case=="empty" else ["0 1 1 0 1 1e-8 0.1"]
            if case=="mixed":
                raw.append("0 2 1 .25 4 1e-6 .0455")
            (work/"epiAA").write_text("\n".join([header,*raw])+"\n")
            (work/"epiAA.anno").write_text(header+"\n")

        with TemporaryDirectory() as tmp,patch.object(aa,"execute",side_effect=fake) as run:
            d,_,_ = make(Path(tmp),31,markers,97,0,1.,"none")
            summary,hub,rows,logs,fits,_ = aa.scan((d,"Sim"))
            if case=="insufficient":
                run.assert_not_called()
            else:
                run.assert_called_once()
            if case in ("mixed","invalid"):
                assert len(logs["invalid_Sim"].read_text().splitlines())==2
            return dict(zip(aa.SUMMARY,summary,strict=True)),hub,rows,fits

    def test_insufficient_pairs_no_fit(self):
        s,hub,rows,_ = self.exercise("insufficient",447)
        self.assertEqual(s["Status"],"INSUFFICIENT_PAIRS")
        self.assertEqual(s["M_pairs"],447*446//2)
        self.assertEqual(s["Strict_Hits"],"NA")
        self.assertFalse(rows)

    def test_no_exact_hit_is_zero(self):
        s,hub,rows,_ = self.exercise("empty")
        self.assertEqual((s["Status"],s["Strict_Hits"],s["BH_Hits"]),("OK",0,0))
        self.assertEqual(hub[-2],"No")
        self.assertFalse(rows)

    def test_unverified_is_not_zero(self):
        s,hub,rows,_ = self.exercise("unverified")
        self.assertEqual((s["Status"],s["Approx_Pairs"],s["Strict_Hits"]),("UNVERIFIED","NA","NA"))
        self.assertEqual(hub[1:-1],["NA"]*5)
        self.assertFalse(rows)

    def test_all_invalid_is_not_zero(self):
        s,hub,rows,_ = self.exercise("invalid")
        self.assertEqual((s["Status"],s["Invalid"],s["Strict_Hits"]),("NO_VALID_TEST",1,"NA"))
        self.assertEqual(hub[1:-1],["NA"]*5)
        self.assertFalse(rows)

    def test_mixed_pairs_isolated(self):
        s,hub,rows,_ = self.exercise("mixed")
        self.assertEqual((s["Status"],s["Invalid"],s["Approx_Pairs"],len(rows)),("OK",1,2,1))
        r = dict(zip(aa.PAIR_COLUMNS.split(),rows[0],strict=True))
        self.assertEqual((r["SNP1"],r["SNP2"],r["Status"],r["BH_FDR_FullSet"]),("m0","m2","OK",1.))

    def test_unverified_with_results_stops(self):
        with self.assertRaisesRegex(ValueError,"未通过方差验收"):
            self.exercise("leaked")

    def test_solver_exit_propagates(self):
        with self.assertRaises(RuntimeError):
            self.exercise("exit")
        with self.assertRaises(FileNotFoundError):
            self.exercise("corrupt")
