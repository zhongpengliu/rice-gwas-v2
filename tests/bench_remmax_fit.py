"""仅用于模拟数据。固定样本和初值，逐次记录原生 GMAT 在四个预算下的收敛证据。"""
import argparse
import csv
import logging
from pathlib import Path
import sys
import time

import numpy as np
from scipy.sparse import eye
from gmat.process_plink.process_plink import read_plink, impute_geno
from gmat.uvlmm.uvlmm_varcom import _wemai_multi_gmat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"06_gwas/scripts/models"))
from remmax_calls import complete


class Trace(logging.Handler):
    def __init__(self):
        super().__init__()
        self.steps = []
        self.verdict = None

    def emit(self, record):
        msg = record.getMessage()
        if msg.startswith("Norm of gradient"):
            self.gradient = float(msg.split()[-1])
        elif msg.startswith("Norm of update"):
            self.delta = float(msg.split()[-1])
        elif msg.startswith("Updated variances:"):
            self.steps.append([self.gradient, self.delta, *map(float, msg.split()[2:])])
        elif msg.startswith("Variances "):
            self.verdict = msg == "Variances converged."


def experiment(root, trait, method, start):
    assert (root/"truth.npy").is_file(), "只允许使用模拟批次"
    panel, = root.glob("panels/*/05G_r1/sparse30k.bed")
    ids = [s.split()[1] for s in panel.with_suffix(".fam").read_text().splitlines()]
    keys = [s.split()[1] for s in panel.with_suffix(".bim").read_text().splitlines()]
    with (root/"studies/Study/06A_r1/phenotypes.tsv").open() as f:
        data = list(csv.DictReader(f, delimiter="\t"))
    assert ids == [r["Sample_ID"] for r in data]
    obs = [i for i, r in enumerate(data) if r[trait] != "NA"]
    y = np.array([float(data[i][trait]) for i in obs])
    a2 = read_plink(str(panel.with_suffix("")))[obs, :]
    keep = np.nanmax(a2, axis=0) > np.nanmin(a2, axis=0)
    g = a2[:, keep].copy()
    missing = np.isnan(g).sum()
    if method == "legacy":
        np.random.seed(2026)
        g = impute_geno(g)
    else:
        filled = complete(np.where(np.isfinite(g), 2-g, -1).astype("i1").T, [ids[i] for i in obs],
                          np.array(keys)[keep].tolist(), method, 2026)
        g = (2-filled.T).astype(a2.dtype, order="C")
    # 按 agmat 的原生浮点精度、缩放及对角线调整独立计算。
    n = len(y)
    p = g.sum(axis=0) / (2*n)
    x = g - 2*p
    k = (x @ x.T) / np.sum(2*p*(1-p))
    np.fill_diagonal(k, k.diagonal() + k.diagonal()*.001)
    matrices = [k.astype(float), k.astype(float)**2]
    means = np.array([np.diag(m).mean() for m in matrices]+[1.])
    init = np.ones(3) if start == "unit" else np.var(y, ddof=1)*np.array([.4,.2,.4])/means
    trace = Trace()
    logging.getLogger().handlers[:] = [trace]
    logging.getLogger().setLevel(logging.INFO)
    t = time.monotonic()
    _wemai_multi_gmat(y, np.ones((n,1)), eye(n,format="csr"), matrices, init=init,
                      maxiter=2000, cc_par=1e-8, cc_gra=1e-6)
    assert trace.verdict is not None
    for cap in (200,500,1000,2000):
        it = min(cap, len(trace.steps))
        values = trace.steps[it-1]
        ok = values[0] < 1e-6 and values[1] < 1e-8
        assert ok == (trace.verdict and it == len(trace.steps))
        print("RESULT", trait, method, start, n, g.shape[1], missing, cap, it, int(ok), *values, sep="\t")
    print("elapsed", time.monotonic()-t, flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("simulated",type=Path)
    parser.add_argument("trait")
    parser.add_argument("method",choices=("legacy","frequency","mode"))
    parser.add_argument("initial",choices=("unit","scaled"))
    args = parser.parse_args()
    experiment(args.simulated, args.trait, args.method, args.initial)
