"""07F 统计检验。沿用 v4.9.1 的八点方差比例网格与白化 QR，P 值按近似 Wald F 分布。"""
from collections import Counter
from itertools import permutations
from typing import NamedTuple
import math

import numpy as np
from scipy import stats

class HapTest(NamedTuple):
    status: str
    p: float = math.nan
    df: int | None = None
    condition: float = math.nan


def test_contrast(y: np.ndarray, X_cov: np.ndarray, X_hap: np.ndarray, K_mat: np.ndarray, minimum=15) -> HapTest:
    """Full-block Q+K Wald F test. Estimated covariance makes the F reference approximate."""
    n = len(y)
    k = X_hap.shape[1]
    if n < minimum or not k:
        return HapTest("INSUFFICIENT_DATA")
    if X_hap.shape[0] != n or X_cov.shape[0] != n or K_mat.shape != (n, n):
        raise ValueError("Q+K sample counts disagree")
    if not all(np.isfinite(a).all() for a in (y, X_cov, X_hap, K_mat)):
        return HapTest("NONFINITE_INPUT")
    if not np.allclose(K_mat, K_mat.T, atol=1e-8, rtol=1e-6):
        return HapTest("INVALID_KINSHIP")
    try:
        # Orthonormal nuisance basis preserves its column space when a PC is
        # constant on this subset. Do not silently redefine the haplotype test
        # if even one requested contrast is aliased with that space.
        eps = np.finfo(float).eps
        basis, s, _ = np.linalg.svd(X_cov, full_matrices=False)
        rank_q = int(np.count_nonzero(s > s.max(initial=0) * max(X_cov.shape) * eps))
        hap_norm = np.linalg.norm(X_hap, axis=0)
        X = np.column_stack((basis[:, :rank_q], X_hap / np.where(hap_norm > 0, hap_norm, 1)))
        sx = np.linalg.svd(X, compute_uv=False)
        rank_x = int(np.count_nonzero(sx > sx[0] * max(X.shape) * eps))
        df = rank_x - rank_q
        if df < k:
            return HapTest("NOT_ESTIMABLE" if df == 0 else "PARTIAL_ALIAS", df=df)
        condition = float(sx[0] / sx[-1])
        if condition > 1 / math.sqrt(eps):
            return HapTest("ILL_CONDITIONED", df=df, condition=condition)
        df_res = n - rank_x
        if df_res <= 0:
            return HapTest("NO_RESIDUAL_DF", df=df, condition=condition)

        eigvals, U = np.linalg.eigh(K_mat)
        # Allow only small negative eigenvalues from rounding GEMMA's text matrix.
        if eigvals[0] < -1e-6 * max(1.0, eigvals[-1]):
            return HapTest("INVALID_KINSHIP", df=df, condition=condition)
        eigvals = np.maximum(eigvals, 0)
        Uy, UX = U.T @ y, U.T @ X
        best_ll, best_f = -math.inf, math.nan
        for h2 in (0.0, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95):
            variance = h2 * eigvals + (1 - h2)
            scale = 1 / np.sqrt(variance)
            yw = Uy * scale
            # Unpivoted QR of whitened [Q, H] gives the extra sum of
            # squares for H after Q, with no generalized-inverse Wald test.
            q, _ = np.linalg.qr(UX * scale[:, None], mode="reduced")
            projections = q.T @ yw
            residual = yw - q @ projections
            rss = float(residual @ residual)
            if rss <= (max(X.shape) * eps) ** 2 * float(yw @ yw):
                return HapTest("ZERO_RESIDUAL_VARIANCE", df=df, condition=condition)
            ll = -0.5 * (np.log(variance).sum() + n * math.log(rss / n))
            if ll > best_ll:
                best_ll = ll
                extra = projections[rank_q:]
                best_f = float(extra @ extra) / df / (rss / df_res)
        p = float(stats.f.sf(best_f, df, df_res))
        if p == 0:
            return HapTest("NUMERICAL_UNDERFLOW", df=df, condition=condition)
        if 0 < p <= 1:
            return HapTest("OK", p, df, condition)
        return HapTest("NUMERICAL_FAILURE", df=df, condition=condition)
    except np.linalg.LinAlgError:
        return HapTest("NUMERICAL_FAILURE")



def common_groups(eligible,labels,minimum):
    counts=Counter(labels[eligible])
    return sorted(name for name,n in counts.items() if name.startswith("Hap_") and n>=minimum)


def shared(eligible,labels,minimum):
    """共同样本中重新计算各组人数，直到没有新的小组被排除。"""
    use=eligible.copy()
    while True:
        before=use.copy()
        for groups in labels:
            use &= np.isin(groups,common_groups(use,groups,minimum))
        if np.array_equal(use,before):
            return use


def indicators(names):
    return (names[:,None]==np.unique(names)[1:]).astype(float)


def increment(x,h):
    # 部分共线时只检验新增维度，结果仅写在敏感性表。
    df=np.linalg.matrix_rank(np.column_stack((x,h)))-np.linalg.matrix_rank(x)
    if df<=0:
        return None
    residual=h-x@np.linalg.lstsq(x,h,rcond=None)[0]
    basis,values,_=np.linalg.svd(residual,full_matrices=False)
    if values[df-1]<1e-7:
        return None
    return basis[:,:df]


def fmt(result):
    return result.p if result.status=="OK" else "NA"


def compare(y,q,k,mask,labels,cfg):
    n=int(mask.sum())
    if len(set(labels[mask]))<cfg["min_groups"]:
        return HapTest("TOO_FEW_GROUPS")
    if n<cfg["min_total_samples"]:
        return HapTest("TOO_FEW_SAMPLES")
    return test_contrast(y[mask],q[mask],indicators(labels[mask]),k[np.ix_(mask,mask)],cfg["min_total_samples"])


def pairs(y,q,k,genotypes,peak,cfg):
    """返回两个方向的共享样本、条件与新增维度检验，均不进入 07G。"""
    for g,h in permutations(sorted(genotypes),2):
        a,b=genotypes[g],genotypes[h]
        for mode in ("shared","given_other","extra_given_other","shared_peak_called",
                     "given_peak","extra_given_other_and_peak"):
            require_peak="peak" in mode
            allowed=np.isfinite(y)
            if require_peak:
                allowed &= np.isfinite(peak)
            use=shared(allowed,(a,b),cfg["min_group_samples"])
            n=int(use.sum())
            x=q[use]
            block=indicators(a[use])
            other=indicators(b[use])
            conditional=mode in ("given_peak","extra_given_other_and_peak")
            if n<cfg["min_total_samples"] or min(block.shape[1],other.shape[1])+1<cfg["min_groups"]:
                result=HapTest("INSUFFICIENT_DATA")
            elif conditional and np.ptp(peak[use])==0:
                result=HapTest("MONOMORPHIC_MARKER")
            else:
                if "other" in mode:
                    x=np.column_stack((x,other))
                if conditional:
                    x=np.column_stack((x,peak[use]))
                if mode.startswith("extra_"):
                    block=increment(x,block)
                if block is None:
                    result=HapTest("NOT_ESTIMABLE")
                else:
                    result=test_contrast(y[use],x,block,k[np.ix_(use,use)],cfg["min_total_samples"])
            yield [g,h,mode,int(require_peak),n,result.df if result.df is not None else "NA",
                   fmt(result),result.status]
