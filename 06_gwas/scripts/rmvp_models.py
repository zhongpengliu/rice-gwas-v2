"""06K/06M。完整面板共用一次填补，按性状重新读取未填补的 BED 判断可检验性。"""
from collections import Counter
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import gzip
import math
import sys

import numpy as np
import farmcpu_audit as farm

from common.association import MODEL_CPU, per_trait
from common.files import records, save
from common.population import run_tool
from study_data import Design, check_response, decode, marker_rows, threshold

HERE = Path(__file__).resolve().parent
R = HERE / "models/rmvp_model.R"
sys.path.insert(0, str(HERE.parents[1] / "05_population_structure/scripts"))
shared = import_module("05I_rmvp")
STAT = "Trait_ID Model Variant_ID CHR POS REF ALT N N_Missing ALT_Freq Beta SE P Status Scope Pass_Legacy".split()
SUMMARY = ("Trait_ID Model Source Status N PCs SNPs Not_In_Panel Filtered Tested Valid Invalid "
           "Missing MAF Monomorphic Collinear Trait_Hits Study_Hits").split()
REASONS = ("", "MISSING", "MAF", "MONOMORPHIC", "MODEL_COLLINEAR")


def import_panel(task, d, tmp):
    """复用 05I 的 VCF 编码和 BED 逐格核对，不调用 05I 工作流或计算 K。"""
    paths = {"vcf": task.read("06A", "vcf"), "index": task.read("06A", "csi")}
    if paths["index"] != Path(str(paths["vcf"]) + ".csi"):
        raise ValueError("03E VCF 与 CSI 索引不配套")
    panel = SimpleNamespace(ids=d.ids, n=d.n, chroms={k: {"Name": r["VCF_Chrom"]} for k, r in d.chr.items()},
                            read=lambda step, key, name: paths[key])
    shared.prepare_vcf(panel, d.bed.with_suffix(""), tmp / "panel.vcf")
    run_tool("rmvp", [*MODEL_CPU, "Rscript", "--vanilla", R, "import"], tmp, d.out / "import.log")
    return tmp


def load_shared(task, d):
    if task.read("05I", "export_table") != task.read("06A", "export_table"):
        raise ValueError("05I 与 06A 的 03E 批次不同")
    folder = task.read("05I", "report", "report.md").parent
    for key, name in shared.FILES.items():
        task.read("05I", key, name)
    ids = task.read("05I", "ids", "kinship_ids.tsv")
    if [r["Sample_ID"] for r in records(ids)] != d.ids:
        raise ValueError("05I 亲缘矩阵与 06A 材料顺序不符")
    # 完整交付包括 K。FarmCPU 只复用底表，R 拟合时不会读取或传入 K。
    return folder


def matrix(d):
    return np.memmap(d.base / shared.FILES["geno"], dtype="i1", mode="r", shape=(d.m, d.n), order="F")


def verify_base(d):
    """两条路径都逐格回查 03E，避免在缺失表型子集中重新计算众数。"""
    if (d.base / shared.FILES["ind"]).read_text().splitlines() != d.ids:
        raise ValueError("rMVP 与 FAM 行序不同")
    if (d.base / shared.FILES["geno"]).stat().st_size != d.m*d.n:
        raise ValueError("rMVP 分型矩阵尺寸不符")
    with (d.base / shared.FILES["map"]).open() as f:
        if next(f).split() != ["SNP", "CHROM", "POS", "REF", "ALT"]:
            raise ValueError("rMVP 标记表头错误")
        for row, (c, key, bp, ref, alt) in zip(f, marker_rows(d.bim), strict=True):
            if row.split() != [key, c, str(bp), ref, alt]:
                raise ValueError("rMVP 变异顺序或方向错误 " + key)
    total = np.zeros(3, dtype=np.int64)
    packed, filled = d.packed(), matrix(d)
    for start in range(0, d.m, d.block):
        sl = slice(start, start+d.block)
        expected, added = shared.impute(decode(packed[sl], d.n))
        if not np.array_equal(expected, filled[sl]):
            raise ValueError(f"rMVP 剂量或完整面板众数不符，起始位点 {start+1}")
        total += added
    return total


def screen(d, observed, fit_status):
    """顺序检查缺失、单态、MAF 和模型秩。只有共线检查使用实际入模的填补剂量。"""
    missing = np.zeros(d.m, dtype=np.int32)
    af = np.full(d.m, np.nan)
    reason = np.zeros(d.m, dtype=np.int8)
    n = int(observed.sum())
    packed, filled = d.packed(), matrix(d)
    if fit_status == "OK":
        q = np.linalg.qr(d.cov[observed])[0]
    for start in range(0, d.m, d.block):
        sl = slice(start, start+d.block)
        g = decode(packed[sl], d.n)[:, observed]
        missing[sl] = (g < 0).sum(axis=1)
        called = n - missing[sl]
        alt = g.sum(axis=1) + missing[sl]
        np.divide(alt, 2*called, out=af[sl], where=called>0)
        if fit_status != "OK":
            continue
        mono = sum((g == dose).any(axis=1) for dose in range(3)) < 2
        # 使用次等位基因计数判断临界值，避免 1 - 0.8 被判作小于 0.2。
        rare = np.minimum(alt, 2*called-alt) / (2*np.maximum(called, 1)) < d.scan["min_maf"]
        x = filled[sl][:, observed].astype(float)
        residual = x - (x @ q) @ q.T
        collinear = np.max(np.abs(residual), axis=1) < 1e-10
        reason[sl] = np.select([(called==0) | (missing[sl]/n > d.scan["max_missing"]), mono, rare, collinear],
                               [1, 3, 2, 4], default=0)
    return missing, af, reason


def scan(item):
    d, trait = item
    folder = d.out / "traits" / trait
    folder.mkdir()
    obs = np.isfinite(d.y[trait])
    n = int(obs.sum())
    fit = check_response(d.y[trait], d.cov, d.rules["min_observed"])
    missing, af, codes = screen(d, obs, fit)
    if fit == "OK" and codes.all():
        fit = "NO_VALID_MARKER"
    ids = [s for s, keep in zip(d.ids, obs) if keep]
    log = folder / "rmvp.log"
    with TemporaryDirectory(dir=folder) as work:
        tmp = Path(work)
        if fit == "OK":
            np.savetxt(tmp/"keep.txt", np.flatnonzero(codes == 0) + 1, fmt="%d")
            (tmp/"observed.txt").write_text("\n".join(ids)+"\n")
            run_tool("rmvp", [*MODEL_CPU, "Rscript", "--vanilla", R, d.method, d.base, trait,
                              d.phenotypes, d.covariates], tmp, log)
            native = records(tmp/"native.tsv")
        else:
            log.write_text(f"{trait} {fit}, N={n}\n")
            native = iter(())
        audit = (farm.FarmAudit(trait, log, codes, obs, d.cov, matrix(d), fit)
                 if d.method == "FarmCPU" else None)
        row = normalize(d, trait, folder, native, n, fit, missing, af, codes, audit)
        return audit.report(row) if audit else (row, [], [])


def normalize(d, trait, folder, native, n, fit, missing, af, codes, audit=None):
    counts = Counter()
    mode = "RMVP_MLM" if d.method=="MLM" else "RMVP_FARMCPU"
    with gzip.open(folder/"statistics.tsv.gz", "xt", compresslevel=4) as out, (folder/"hits.tsv").open("x") as hits:
        print(*STAT, sep="\t", file=out)
        print(*STAT, sep="\t", file=hits)
        for i, (chrom, key, pos, ref, alt) in enumerate(marker_rows(d.bim)):
            if audit and i in audit.keys:
                audit.keys[i] = key
            status = REASONS[codes[i]]
            if not status and fit != "OK":
                status = fit
            beta = se = p = legacy = "NA"
            scope = "NONE"
            if status:
                counts["Filtered"] += 1
                counts[status] += 1
            else:
                r = next(native, None)
                if r is None or r["SNP"] != key:
                    raise ValueError(f"rMVP 结果缺行或标记顺序不同 {trait} {key}")
                counts["Tested"] += 1
                beta, se, p = r["Beta"], r["SE"], r["P"]
                b, s, prob = (float(x) if x != "NA" else math.nan for x in (beta, se, p))
                if all(map(math.isfinite,(b, s, prob))) and s > 0 and 0 < prob <= 1:
                    counts["Valid"] += 1
                    status, scope = "OK", threshold(d.plan[trait], prob)
                    legacy = str(int(prob < float(d.plan[trait]["Trait_Threshold"])))
                    counts["Trait_Hits"] += scope != "NONE"
                    counts["Study_Hits"] += scope == "STUDY"
                else:
                    status = "INTERNAL_FLOOR" if prob==0 else "INVALID_STAT"
                    counts["Invalid"] += 1
                    if audit:
                        status = audit.explain(i, key, beta, se, p, prob==0)
                        beta = se = p = "NA"
            freq = "NA" if not math.isfinite(af[i]) else format(af[i], ".15g")
            row = [trait, mode, key, chrom, pos, ref, alt, n, missing[i], freq, beta, se, p, status, scope, legacy]
            line = "\t".join(map(str, row)) + "\n"
            out.write(line)
            if scope != "NONE":
                hits.write(line)
    if (next(native, None) is not None or counts["Filtered"] + counts["Tested"] != d.m
            or counts["Valid"] + counts["Invalid"] != counts["Tested"]):
        raise ValueError(f"{trait} 已检验、过滤、有效和无效计数不符")
    if fit=="OK" and not counts["Valid"]:
        fit = "NO_VALID_TEST"
    return [trait, mode, d.source, fit, n, d.cov.shape[1]-1, d.m, 0,
            *(counts[k] for k in ("Filtered", "Tested", "Valid", "Invalid", *REASONS[1:])),
            *(counts[k] if fit=="OK" else "NA" for k in ("Trait_Hits", "Study_Hits"))]


def run(task, method):
    d = Design(task)
    d.method = method
    d.block = max(1, 1_000_000//d.n)
    d.source = "rmvp_shared" if method=="MLM" else task.cfg["genotype_source"]
    d.phenotypes = task.read("06A", "phenotypes", "phenotypes.tsv")
    d.covariates = task.read("06A", "covariates", "covariates.tsv")
    files = {}
    with TemporaryDirectory(dir=d.out) as work:
        if d.source == "panel":
            d.base = import_panel(task, d, Path(work))
            files["import_log"] = d.out/"import.log"
        else:
            d.base = load_shared(task, d)
        if method=="MLM":
            # 包含 VanRaden K 与完整分型的独立复算，确保未误用 sXX 或错序的矩阵。
            filled, _, _ = shared.verify(d.base, d.bed.with_suffix(""), d.ids, d.m)
        else:
            filled = verify_base(d)
        (d.out/"traits").mkdir()
        parts = per_trait(scan, [(d, t) for t in d.traits], task.jobs)
    rows = [part[0] for part in parts]
    columns = SUMMARY
    if method == "FarmCPU":
        columns = SUMMARY + farm.EXTRA
        files.update(iterations=d.out/"iterations.tsv", diagnostics=d.out/"diagnostics.tsv")
        save(files["iterations"], farm.ITERATIONS, (r for _, loops, _ in parts for r in loops))
        save(files["diagnostics"], farm.DETAIL, (r for _, _, invalid in parts for r in invalid))
    save(d.out/"summary.tsv", columns, rows)
    with (d.out/"hits.tsv").open("x") as out:
        print(*STAT, sep="\t", file=out)
        for trait in d.traits:
            folder = d.out/"traits"/trait
            with (folder/"hits.tsv").open() as hits:
                next(hits)
                out.writelines(hits)
            files["hits_"+trait] = folder/"hits.tsv"
            files["stats_"+trait] = folder/"statistics.tsv.gz"
            files["log_"+trait] = folder/"rmvp.log"
    settings = "VanRaden K，BRENT" if method=="MLM" else "无外部 K，static 分箱，maxLoop=10，全基因组迭代"
    if method == "FarmCPU":
        settings += (f"。共 {sum(r[-4] for r in rows)} 个入模后共线、{sum(r[-3] for r in rows)} 个零 P、"
                     f"{sum(r[-2] for r in rows)} 个未解释无效结果。Collinear 只统计入模前过滤。"
                     "iterations.tsv 还原实扫轮次，diagnostics.tsv 保存原值及最终设计残差。"
                     "日志不完整不推断共线。所有无效行不计入命中，不缩小检验分母")
    task.save(f"rMVP 1.0.6 {method}，{settings}。完整底表来源 {d.source}，外部 PC {d.cov.shape[1]-1} 列，"
              "关闭内部 PCA。随机种子 2026，按 ALT 报告效应。"
              f"\n\n逐格核对 {d.n:,} 份材料、{d.m:,} 个标记。Major 填入剂量 0、1、2 共 {list(map(int, filled))} 格。"
              "按性状用填补前实测分型核对缺失、MAF 和单态。有效检验与未检验原因见各性状统计表。"
              f"\n\n共 {len(rows)} 个性状，{sum(r[3]=='OK' for r in rows)} 个有有效检验。抽取显著位点见 hits.tsv。",
              summary=d.out/"summary.tsv", hits=d.out/"hits.tsv", **files)
