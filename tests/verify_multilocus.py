"""模拟验收用。读 VCF 剂量，按最终协变量或 extBIC 模型独立求解，不调用 GAPIT。"""
from decimal import Decimal
import math
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import betaln,hyp2f1
from scipy.stats import t

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent),str(HERE)]
from verify_emmax_models import Simulation
from common.files import records


def log_tail(values,df):
    # 双侧 t 检验。极端尾部直接计算正则不完全 beta 函数的对数，不把 P 截成零。
    v = np.atleast_1d(values)
    with np.errstate(divide="ignore"):
        result = np.log10(2*t.sf(abs(v),df))
    far = result < -280
    a = df/2
    x = df/(df+v[far]**2)
    if far.any():
        result[far] = (a*np.log(x)-math.log(a)-betaln(a,.5)+np.log(hyp2f1(a,.5,a+1,x)))/math.log(10)
    return result


def selected_model(folder,table):
    steps = list(records(folder/"steps.tsv"))
    best = min(steps,key=lambda r:float(r["extBIC"]))
    assert [r for r in steps if r["Chosen"]=="1"]==[best]
    kept = set()
    for r in steps:
        move = r["cof"]
        if move.startswith("+"):
            kept.add(move[1:])
        elif move.startswith("-"):
            kept.remove(move[1:])
        else:
            assert move=="NA"
        assert len(kept)==int(r["ncof"])
        if r==best:
            chosen = kept.copy()
    selected = list(records(folder/"selected.tsv"))
    assert chosen=={r["Marker"] for r in selected}=={r["Marker"] for r in table if r["Selected"]=="1"}
    return float(best["h2"]),selected


def solve(folder,method,table,geno,y,pcs,k):
    """用最终模型的 K 和协变量在 Python 复算固定效应、标准误和原始双侧 P。"""
    keys = [r["Marker"] for r in table]
    n,m = len(y),len(keys)
    assert geno.shape==(n,m) and np.isfinite(geno).all()
    if method=="MLMM":
        h,chosen = selected_model(folder,table)
        names = [r["Marker"] for r in chosen]
        kin = k*((n-1)/(np.trace(k)-k.sum()/n))
        L = np.linalg.cholesky(h*kin+(1-h)*np.eye(n))
        y,pcs,geno = [solve_triangular(L,a,lower=True) for a in (y,pcs,geno)]
    else:
        names = [r["Marker"] for r in records(folder/"cofactors.tsv")]
    selected = [keys.index(key) for key in names]
    x = np.column_stack((pcs,geno[:,selected]))
    q = x.shape[1]
    assert np.linalg.matrix_rank(x)==q
    inv = np.linalg.inv(x.T@x)
    proj = inv@x.T
    b0 = proj@y
    residual = y-x@b0
    ss0 = residual@residual
    # Frisch–Waugh–Lovell 残差回归，一次一个未入模标记。
    part = proj@geno
    v = geno-x@part
    vv = np.sum(v*v,axis=0)
    direct = vv>1e-7
    assert not np.any(direct[selected])
    beta = (residual@v[:,direct])/vv[direct]
    sigma = (ss0-beta**2*vv[direct])/(n-q-1)
    delta = np.zeros(2)
    estimate = np.full(m,np.nan)
    logp = np.full(m,np.nan)
    estimate[direct] = beta
    logp[direct] = log_tail(beta/np.sqrt(sigma/vv[direct]),n-q-1)
    for j,i in enumerate(selected):
        at = pcs.shape[1]+j
        estimate[i] = b0[at]
        if method=="MLMM":
            se = math.sqrt(inv[at,at]*ss0/(n-q))
            logp[i] = log_tail(b0[at]/se,n-q)[0]
            if "DF" in chosen[j]:
                assert int(chosen[j]["DF"])==n-q
                np.testing.assert_allclose([float(chosen[j][c]) for c in ("Beta","SE","T","Log10_P")],
                                           [b0[at],se,b0[at]/se,logp[i]],rtol=1e-7,atol=1e-8)
        else:
            # BLINK reward 用每次加一个 SNP 后该协变量的最小 P，Beta 仍取协变量模型。
            u = part[at,direct]
            effect = b0[at]-u*beta
            se = np.sqrt((inv[at,at]+u*u/vv[direct])*sigma)
            logp[i] = np.min(log_tail(effect/se,n-q-1))
    checked = 0
    for i,r in enumerate(table):
        if not np.isfinite(logp[i]):
            # full 模式下有与入模 SNP 完全连锁的标记，无法估计独立条件效应。
            assert r["Status"]=="MODEL_COLLINEAR" and r["P"]==r["Beta"]=="NA",(method,r["Marker"],r["P"])
            continue
        if r["Status"] in ("INTERNAL_FLOOR","UNDERFLOW"):
            assert logp[i]<-300 and r["P"]=="NA" and r["Scope"]=="NONE"
            continue
        assert r["Status"]=="OK",(method,r)
        v = r["P"] if r["Precision"]=="LOG_T" else r["Raw_P"]
        gap = np.array([abs(estimate[i]-float(r["Beta"])),abs(logp[i]-float(Decimal(v).log10()))])
        delta = np.maximum(delta,gap)
        assert gap[0]<2e-6 and gap[1]<.00025,(method,r["Marker"],gap,estimate[i],r["Beta"],logp[i],v)
        checked+=1
    return checked,delta


def verify(sim,step):
    method = "BLINK" if step=="06H" else "MLMM"
    mode = sim.options.get("multilocus",{}).get("markers","dense")
    idx = {r[0]:i for i,r in enumerate(sim.meta)}
    tags = set(idx)
    if mode=="dense":
        tags = {line.split()[1] for line in (sim.folder("05F")/"hd.bim").read_text().splitlines()}
        assert tags.issubset(idx)
    k = sim.kinship("05C")
    count,error,hits = 0,np.zeros(2),[]
    for t,s in sim.summary(step).items():
        assert s["Model"]==method and int(s["Panel_SNPs"])==len(tags)
        if s["Status"] not in ("OK","NO_VALID_TEST"):
            assert s["Tested"]=="NA"
            continue
        y = sim.traits[t]
        use = np.isfinite(y)
        path = sim.folder(step)/"traits"/t
        table = sim.stats(path,s)
        test,h = [],[]
        for r in table:
            assert (r["Status"]=="NOT_IN_PANEL")== (r["Variant_ID"] not in tags)
            if r["Status"] in ("NOT_IN_PANEL","MISSING","MAF","MONOMORPHIC","COLLINEAR"):
                assert r["Beta"]==r["P"]=="NA"
                continue
            test.append(dict(r,Marker=r["Variant_ID"]))
            if r["Status"]=="OK":
                alpha = sim.options["design"]["alpha"]
                passed = Decimal(r["P"])<Decimal(str(alpha/len(tags)))
                assert int(r["Pass_P_HD"])==passed
                assert int(r["Pass_P_Full"])==(Decimal(r["P"])<Decimal(str(alpha/len(idx))))
                if method=="MLMM":
                    passed = passed and r["Selected"]=="1"
                    assert int(r["Selected_and_Pass_P"])==passed
                if passed:
                    h.append(r)
        assert len(test)==int(s["Tested"]) and len(h)==int(s["Hits"])
        hits.extend(h)
        dose = sim.gt[[idx[r["Variant_ID"]] for r in test]][:,use].astype(float)
        dose[dose<0] = np.nan
        dose = np.where(np.isnan(dose),np.nanmean(dose,axis=1)[:,None],dose)
        checked,gap = solve(path,method,test,dose.T,y[use],sim.x[use],k[np.ix_(use,use)])
        assert checked==int(s["Valid"])
        count += checked
        error = np.maximum(error,gap)
    assert hits==list(records(sim.folder(step)/"hits.tsv"))
    print(step,method,mode,count,"max_abs_beta_logp",error)


def boundaries():
    """不分配大矩阵，直接验证准入检查、软件触底及极小 P 的处理。"""
    sys.path.insert(0,str(HERE.parent/"06_gwas/scripts"))
    from multilocus import support, statistic
    for method in ("BLINK","MLMM"):
        assert support(32768,65535,3,method,10)=="OK"
        try:
            support(32768,65536,3,method,10)
        except ValueError as exc:
            assert "短向量" in str(exc)
        else:
            raise AssertionError("矩阵达到 2^31 未阻断")
    entry = dict(Raw_P="0",Engine_P="1e-100",Beta="1")
    assert statistic(dict(entry,Precision="INTERNAL_FLOOR"))==("INTERNAL_FLOOR",None)
    assert statistic(dict(entry,Precision="LOG_T",Log10_P="-405"))==("OK",Decimal("1e-405"))
    assert statistic(dict(entry,Precision="MODEL_COLLINEAR"))==("MODEL_COLLINEAR",None)


if __name__=="__main__":
    boundaries()
    sim = Simulation(Path(sys.argv[1]))
    for step in sys.argv[2:] or ("06H","06I"):
        assert step in ("06H","06I")
        verify(sim,step)
