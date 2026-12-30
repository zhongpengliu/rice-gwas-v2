"""在 remmax 子环境中分别用 GMAT 的 Python、原生扩展和矩阵构建器验证工作分型。"""
from pathlib import Path
import sys

import numpy as np
for name, alias in (("int",int),("float",float),("bool",bool)):
    if name not in vars(np):
        setattr(np,name,alias)
from gmat.gmatrix import agmat
from gmat.process_plink.process_plink import read_plink
from gmat.process_plink.read_plink_bed import Bed


def check():
    target = np.load("expected_ref.npy")
    assert np.array_equal(read_plink("panel"),target)
    assert np.array_equal(Bed("panel").read(),target)
    assert np.isfinite(target).all()
    agmat("panel")
    p = target.mean(axis=0) / 2
    z = target - 2*p
    k = z@z.T / (2*p*(1-p)).sum()
    np.fill_diagonal(k, k.diagonal()*1.001)
    actual = np.loadtxt("panel.agrm0")
    np.testing.assert_allclose(actual,k,rtol=2e-5,atol=2e-6)
    print("PASS two GMAT readers and K",target.shape,"max error",np.max(np.abs(actual-k)))


if __name__ == "__main__":
    check()
