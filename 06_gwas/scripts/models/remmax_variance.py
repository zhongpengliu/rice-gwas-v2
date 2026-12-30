"""GMAT 严格判据和受约束 REML 复核。复核值仅用于诊断，不能直接进入互作检验。"""
import logging
import re

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

GRADIENT_LIMIT = 1e-6
UPDATE_LIMIT = 1e-8


class Trace(logging.Handler):
    """每次调用只接收本轮拟合日志，避免把第一次未收敛与第二次收敛混读。"""
    def __init__(self):
        super().__init__()
        self.rounds = []
        self.labels = []
        self.gradient = self.update = self.values = None

    def emit(self, record):
        msg = record.getMessage().strip()
        match = re.fullmatch(r"###Round: (\d+)###", msg)
        if match:
            self.rounds.append(int(match[1]))
            self.gradient = self.update = self.values = None
        elif msg in ("Variances converged.", "Variances not converged."):
            self.labels.append(msg == "Variances converged.")
        elif msg.startswith("Norm of gradient vector for last iteration:"):
            self.gradient = float(msg.split()[-1])
        elif msg.startswith("Norm of update vector:"):
            self.update = float(msg.split()[-1])
        elif msg.startswith("Updated variances:"):
            self.values = list(map(float, msg.split()[2:]))

    def verdict(self, vc, cap):
        count = len(self.rounds)
        if (not 1 <= count <= cap or self.rounds != list(range(1, count+1)) or len(self.labels) != 1
                or self.gradient is None or self.update is None or not np.array_equal(vc, self.values)
                or np.shape(vc) != (3,) or not np.isfinite(vc).all() or min(vc) <= 0
                or not 0 <= self.gradient < np.inf or not 0 <= self.update < np.inf):
            return "UNVERIFIED"
        ok = self.gradient < GRADIENT_LIMIT and self.update < UPDATE_LIMIT
        if ok != self.labels[0] or (not ok and count != cap):
            return "UNVERIFIED"
        return "CONVERGED" if ok else "NOT_CONVERGED"


def native_fit(solver, matrices, initial, cap):
    trace = Trace()
    logger = logging.getLogger()
    logger.addHandler(trace)
    try:
        vc = solver("pheno", "panel", matrices, init=initial.copy(), maxiter=cap,
                    cc_gra=GRADIENT_LIMIT, cc_par=UPDATE_LIMIT, out_file="epiAA.var.txt")
    finally:
        logger.removeHandler(trace)
    saved = np.loadtxt("epiAA.var.txt")
    if not np.array_equal(saved, vc, equal_nan=True):
        raise ValueError("GMAT 方差返回值与写出的结果不符")
    return trace.verdict(vc, cap), vc, trace


def kernel_rank(matrices):
    """去除截距后，在对称矩阵空间检查加性、AA、残差三个分量能否区分。"""
    eye = np.eye(len(matrices[0]))
    centered = []
    for k in [*matrices, eye]:
        a = k - k.mean(axis=1,keepdims=True)
        a -= a.mean(axis=0,keepdims=True)
        centered.append(a.ravel() / max(np.linalg.norm(a), 1.e-30))
    return int(np.linalg.matrix_rank(np.stack(centered), tol=1.e-10))


def objective(v, y, kernels):
    """仅含截距的负限制对数似然及其梯度，略去与方差无关的常数。"""
    cov = sum(a*k for a,k in zip(v, kernels))
    if not np.any(v):
        return 1.e100, np.full(3,-1.e10)
    factor = cho_factor(cov, lower=True)
    inv = cho_solve(factor, np.eye(len(y)))
    u = inv.sum(axis=1)
    p = inv - np.outer(u,u) / u.sum()
    py = p @ y
    value = 2*np.log(factor[0].diagonal()).sum() + np.log(u.sum()) + y @ py
    grad = [np.sum(p*k) - py @ (k @ py) for k in kernels]
    return value*.5, np.asarray(grad)*.5


def diagnose(matrices, y, vc):
    """用独立的非负优化检查边界和投影梯度。使用相同样本和 K，只变换计量尺度。"""
    y = np.asarray(y, dtype=float)
    variance = np.var(y, ddof=1)
    kernels = [*matrices, np.eye(len(y))]
    scales = np.array([k.diagonal().mean() for k in kernels])
    kernels = [k/s for k,s in zip(kernels,scales)]
    z = (y-y.mean())/np.sqrt(variance)
    reference = objective(vc*scales/variance, z, kernels)[0]
    check = minimize(objective, [.4,.2,.4], args=(z,kernels), jac=True,
                     method="L-BFGS-B", bounds=[(0.,None)]*3,
                     options={"ftol":1e-14, "gtol":1e-9, "maxiter":150, "maxls":40})
    zero = check.x == 0
    grad = np.where(zero, np.minimum(check.jac, 0.), check.jac)
    error = float(np.linalg.norm(grad, ord=np.inf))
    state = "INCONCLUSIVE"
    if (check.success and error < 1e-5 and np.isfinite(check.fun)
            and check.fun <= reference+1e-7 and np.isfinite(check.x).all()):
        state = "BOUNDARY_EVIDENCE" if zero.any() else "INTERIOR_EVIDENCE"
    components = [label for label,flag in zip(("A","AA","E"),zero) if flag]
    return state, ",".join(components) if state=="BOUNDARY_EVIDENCE" else "NA", error


def estimate(solver, matrices, y, max_iter):
    """先执行原生 200 轮。仅可对无确切边界证据的超限拟合，用表型方差定标后重试一次。"""
    rank = kernel_rank(matrices)
    if rank < 3:
        return [{"Status":"NOT_IDENTIFIABLE", "Kernel_Rank":rank, "Attempt":0}], None
    attempts = []
    initial = np.ones(3)
    for number, cap in enumerate((200, max_iter-200), 1):
        if cap <= 0:
            break
        status, vc, trace = native_fit(solver, matrices, initial, cap)
        row = dict(Attempt=number, Start="unit" if number==1 else "scaled", Kernel_Rank=rank,
                   Max_Iterations=cap, Iterations=len(trace.rounds), Status=status,
                   Init_A=initial[0], Init_AA=initial[1], Init_E=initial[2],
                   Gradient=trace.gradient, Relative_Update=trace.update)
        attempts.append(row)
        if np.shape(vc)==(3,):
            row.update(A=vc[0], AA=vc[1], E=vc[2])
        if status=="CONVERGED":
            return attempts, vc
        if status!="NOT_CONVERGED":
            break
        if number == 1:
            diagnostic, at_zero, error = diagnose(matrices, y, vc)
            row.update(Diagnostic=diagnostic, Boundary=at_zero, Projected_Gradient=error)
            if diagnostic=="BOUNDARY_EVIDENCE":
                break
            means = np.array([m.diagonal().mean() for m in matrices]+[1.])
            initial = np.var(y,ddof=1) * np.array([.4,.2,.4]) / means
    return attempts, None
