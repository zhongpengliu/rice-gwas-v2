"""06N、06O 共用的 05G 来源、观测样本和实际多态性检查。"""
from pathlib import Path
import subprocess
import sys

import numpy as np

from common.population import fam_ids
from study_data import Design, bed_matrix, check_response, decode, marker_rows

MODELS = Path(__file__).resolve().parent / "models"


def inputs(task):
    d = Design(task)
    if task.read("05G", "export_table") != task.read("06A", "export_table"):
        raise ValueError("05G 与 06A 不属于同一 03E 批次")
    d.sparse = task.read("05G", "bed", "sparse30k.bed").with_suffix("")
    fam = task.read("05G", "fam", "sparse30k.fam")
    bim = task.read("05G", "bim", "sparse30k.bim")
    if fam_ids(fam) != d.ids or fam != d.sparse.with_suffix(".fam") or bim != d.sparse.with_suffix(".bim"):
        raise ValueError("05G 三件套或样本顺序错误")
    d.sites = list(marker_rows(bim))
    if not 0 < len(d.sites) <= d.m or any(c not in d.chr or pos > int(d.chr[c]["Length"])
                                        for c, _, pos, _, _ in d.sites):
        raise ValueError("05G 位点数或坐标与 06A 不符")
    bed_matrix(d.sparse.with_suffix(".bed"), d.n, len(d.sites))
    return d


def phenotype(d, trait, minimum):
    """两种模型均只使用截距。先判断实测剂量是否至少有两类，不用填充值制造多态性。"""
    y = d.y[trait]
    ok = np.isfinite(y)
    status = check_response(y, np.ones((d.n, 1)), max(minimum, d.rules["min_observed"]))
    genotype = bed_matrix(d.sparse.with_suffix(".bed"), d.n, len(d.sites))
    polymorphic = np.zeros(len(d.sites), dtype=bool)
    for i in range(0, len(genotype), 1000):
        g = decode(genotype[i:i+1000], d.n)[:, ok]
        classes = sum((g == level).any(axis=1) for level in (0, 1, 2))
        polymorphic[i:i+len(g)] = classes >= 2
    if status == "OK" and not polymorphic.any():
        status = "NO_VARIABLE_MARKERS"
    return ok, polymorphic, status


def execute(env, command, cwd, log):
    software = Path(sys.prefix).resolve().parents[2]
    with log.open("x") as output:
        call = subprocess.run(["bash", software/"run_env.sh", env, *command], cwd=cwd,
                              stdout=output, stderr=subprocess.STDOUT)
    if call.returncode:
        raise RuntimeError(f"{env} 退出码 {call.returncode}，查看 {log}\n{log.read_text(errors='replace')[-700:]}")
