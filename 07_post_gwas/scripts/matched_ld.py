"""同一 GEMMA 零模型白化剂量和表型。沿用 M1 验证的投影和 v4.9.1 的配套检查。"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import cholesky, solve_triangular


def residuals(values, lower, q):
    """Whiten, remove covariates and normalize each remaining column to unit RMS."""
    adjusted = solve_triangular(lower, values, lower=True)
    scale = np.linalg.norm(adjusted, axis=0)
    adjusted -= q @ (q.T @ adjusted)
    norm = np.linalg.norm(adjusted, axis=0)
    # A vector in the covariate span has only roundoff left after projection.
    keep = norm > 1e-10 * scale
    return adjusted[:, keep] * (np.sqrt(len(values)) / norm[keep]), keep


@dataclass
class MatchedModel:
    lower: np.ndarray
    q: np.ndarray
    phenotype: np.ndarray
    ratio: float

    def scores(self, x):
        g, keep = residuals(x, self.lower, self.q)
        return g, g.T @ self.phenotype / np.sqrt(len(g)), keep


def build_model(kin, cov, y, ratio, meansq):
    n = len(y)
    if np.shape(y)!=(n,) or not np.isfinite(y).all() or not np.isfinite(meansq) or meansq<=0:
        raise ValueError("零模型的表型或均方无效")
    if (kin.shape != (n, n) or not np.isfinite(kin).all() or not np.allclose(kin, kin.T)
            or not np.isfinite(ratio) or ratio < 0):
        raise ValueError("Invalid kinship matrix or null variance ratio")
    if (cov.ndim != 2 or cov.shape[0] != n or not 1 <= cov.shape[1] < n
            or not np.isfinite(cov).all() or not np.all(cov[:, 0] == 1)
            or np.linalg.matrix_rank(cov) != cov.shape[1]):
        raise ValueError("Expected full-rank GEMMA covariates with a leading intercept")
    try:
        lower = cholesky(np.eye(n) + ratio * kin, lower=True)
    except np.linalg.LinAlgError as exc:
        raise ValueError("GEMMA null covariance is not positive definite") from exc
    q = np.linalg.qr(solve_triangular(lower, cov, lower=True))[0]
    # Center before whitening to avoid losing precision for large phenotype offsets.
    transformed, keep = residuals((y - np.mean(y))[:, None], lower, q)
    if not keep[0]:
        raise ValueError("No phenotype variation after adjusting for covariates")
    return MatchedModel(lower, q, transformed[:, 0] * np.sqrt(meansq), ratio)


def z_ld_ratio(x, z, meansq):
    """Check z against the same standardized dosages that produce LD. Never change the fit.

    If z = X' y / sqrt(n) and y' y = n * meansq, the ratio cannot exceed one.
    Solve on the smaller dimension. The ridge residual form avoids cancellation for p > n.
    """
    n, p = x.shape
    ridge = .01 * n
    gram = x.T @ x if p <= n else x @ x.T
    np.fill_diagonal(gram, gram.diagonal() + ridge)
    if p <= n:
        value = z @ np.linalg.solve(gram, z)
    else:
        b = np.linalg.solve(gram, x @ z)
        residual = z - x.T @ b
        value = b @ b + residual @ residual / ridge
    ratio = float(value / meansq)
    if not np.isfinite(ratio) or ratio < 0:
        raise ValueError("Invalid z and LD diagnostic")
    return ratio


