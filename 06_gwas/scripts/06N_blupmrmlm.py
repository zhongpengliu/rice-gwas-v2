"""06N。使用 06A 和 05G 做 BLUPmrMLM。先核对 fit_audit.tsv，再看最终 LOD 命中。"""
import csv
import gzip
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
from common.association import per_trait, stage
from common.files import records, save, unique
from sparse_data import MODELS, execute, inputs, phenotype

KEY = "Trait_ID Model Variant_ID CHR POS REF ALT N"
STATS = KEY + " Beta SE P Status Stage"


def finalize(d, trait, n, variable, work, stats, audit):
    final = unique(records(work/"final.tsv"), "SNP")
    counts = dict.fromkeys(["NOT_SCREENED", "SCREENED", "SELECTED", "HIT"], 0)
    valid = 0
    hits = []
    with gzip.open(stats, "xt", encoding="utf8", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(STATS.split())
        for polymorphic, site, row in zip(variable, d.sites, records(work/"scan.tsv"), strict=True):
            chrom, name, pos, ref, alt = site
            status, phase = row["Status"], row["Stage"]
            if name != row["SNP"] or (status == "MONOMORPHIC") != (not polymorphic):
                raise ValueError(f"mrMLM 位点或填补前多态性错误 {name}")
            if status == "OK":
                if not (0 <= float(row["P"]) <= 1 and math.isfinite(float(row["Beta"]))
                        and 0 < float(row["SE"]) < math.inf):
                    raise ValueError("mrMLM 初筛统计量错误 "+name)
                valid += 1
            elif (status not in ("MONOMORPHIC", "INVALID_VARIANCE", "INVALID_EFFECT")
                  or phase != "NOT_SCREENED" or row["P"] != "NA"):
                raise ValueError("不可估计位点进入筛选 "+name)
            counts[phase] += 1
            core = [trait,"BLUPmrMLM",name,chrom,pos,ref,alt,n]
            out.writerow([*core,row["Beta"],row["SE"],row["P"],status,phase])
            if phase == "HIT":
                hit = final.pop(name)
                if not (math.isfinite(float(hit["Effect"])) and 3 <= float(hit["LOD"]) < math.inf):
                    raise ValueError("无效 BLUPmrMLM 命中 "+name)
                hits.append([*core,hit["Effect"],"NA","NA","OK",hit["LOD"]])
    selected = counts["SELECTED"] + counts["HIT"]
    if (final or selected != int(audit["Selected"])
            or selected + counts["SCREENED"] != int(audit["Screened"])):
        raise ValueError("BLUPmrMLM 各阶段计数不一致")
    return valid, hits


def fit(item):
    d, trait = item
    use, variable, status = phenotype(d, trait, 15)
    n, m = int(use.sum()), len(variable)
    hits, files = [], {}
    audit = dict.fromkeys("Fit Iterations Gradient Tolerance Screened Selected".split(), "NA")
    valid = invalid = hit_count = "NA"
    if status == "OK":
        out = d.out/"traits"/trait
        out.mkdir(parents=True)
        log = out/"mrmlm.log"
        files["log_"+trait] = log
        with TemporaryDirectory(prefix="blup-") as tmp:
            work = Path(tmp)
            save(work/"y.tsv", "Sample_ID Value",
                 ([name, value if keep else "NA"] for name,value,keep in zip(d.ids,d.y[trait],use)))
            execute("mrmlm", ["Rscript","--vanilla",MODELS/"blup_fit.R",MODELS/"blup_model.R",
                              d.sparse,work/"y.tsv"], work, log)
            audit, = records(work/"fit.tsv")
            if audit["Fit"] == "CONVERGED":
                stats = out/"statistics.tsv.gz"
                valid, hits = finalize(d,trait,n,variable,work,stats,audit)
                invalid = int(variable.sum()) - valid
                hit_count = len(hits)
                files["stats_"+trait] = stats
            elif audit["Fit"] in ("NOT_CONVERGED","UNVERIFIED"):
                status = audit["Fit"]
            else:
                raise ValueError("未知方差状态 "+trait)
    poly = int(variable.sum())
    tested = poly if status=="OK" else "NA"
    if status=="OK" and (valid+invalid!=tested or valid<0 or invalid<0):
        raise ValueError("BLUPmrMLM 检验数无法对账 "+trait)
    summary = [trait,"BLUPmrMLM",n,d.m,m,poly,d.m-m,m-poly,tested,valid,invalid,hit_count,status]
    details = [trait,status,*[audit[k] for k in "Fit Iterations Gradient Tolerance Screened Selected".split()],hit_count]
    return summary, details, hits, files


def run(task):
    d = inputs(task)
    rows = per_trait(fit, [(d,t) for t in d.traits], task.jobs)
    files = dict(summary=d.out/"summary.tsv",audit=d.out/"fit_audit.tsv",hits=d.out/"hits.tsv")
    save(files["summary"], "Trait_ID Model N M_full Panel_SNPs Polymorphic Not_In_Model_Panel "
         "Filtered_In_Trait Tested Valid Invalid Hits Status",
         (row[0] for row in rows))
    save(files["audit"], "Trait_ID Status Variance_Fit Iterations Gradient Tolerance Screened Selected Hits",
         (row[1] for row in rows))
    save(files["hits"], KEY+" Beta SE P Status LOD", (hit for row in rows for hit in row[2]))
    for row in rows:
        files.update(row[3])
    task.save(f"mrMLM 5.1.1。05G 共 {len(d.sites):,} 个 SNP，{len(rows)} 个性状，"
              f"{sum(r[0][-1]=='OK' for r in rows)} 个完成估计，{sum(len(r[2]) for r in rows)} 条命中。"
              "\n\nKbm 内部 K，截距，无外部 PC。ALT 剂量减 1，缺失填 0，实测剂量判定多态。"
              "gaston AI-REML 梯度必须低于原生容差。未收敛或不可核验时终止该性状筛选，命中数 NA。"
              "\n\n初筛表为 LMM_bm 的统计量，20 kb 半径筛选，abess 按染色体选模，ebayes_EM 两轮。"
              "正式命中看原始 LOD ≥3，Beta 为 ALT 效应，最终模型不提供 SE、P。", **files)


if __name__ == "__main__":
    run(stage("06N"))
