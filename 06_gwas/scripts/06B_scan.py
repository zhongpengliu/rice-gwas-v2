"""06B 逐性状运行 GEMMA 线性混合模型。输出每个 SNP 的状态与有效检验汇总。"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import per_trait,stage
from common.files import save
from study_data import Design,check_response
from genomic import scan as execute
from mixed_model import CENTER_NOTE,SUMMARY


def scan(item):
    design,trait = item
    print("GEMMA",trait,flush=True)
    reason = check_response(design.y[trait],design.cov,design.rules["min_observed"])
    row = dict.fromkeys(SUMMARY,"NA")
    row.update(Trait_ID=trait,N=int(design.plan[trait]["N"]),PCs=design.rules["pcs"],Status=reason)
    if reason=="OK":
        metrics = execute(design,trait,design.out/"traits"/trait)
        row.update(metrics)
        if not metrics["Valid"]:
            row["Status"] = "NO_VALID_TEST"
    return row


def run(task):
    d = Design(task)
    (task.out/"traits").mkdir()
    summary = per_trait(scan,[(d,t) for t in d.traits],task.jobs)
    columns = [*SUMMARY,"Status"]
    save(task.out/"summary.tsv",columns,([row[k] for k in columns] for row in summary))
    files = {}
    for row in summary:
        trait = row["Trait_ID"]
        folder = task.out/"traits"/trait
        if not folder.exists():
            continue
        files["stats_"+trait] = folder/"statistics.tsv.gz"
        if not row["Tested"]:
            continue
        files["log_"+trait] = folder/"gemma.log"
        files["stdout_"+trait] = folder/"gemma.stdout"
    valid = sum(r["Valid"] for r in summary if r["Tested"]!="NA")
    invalid = sum(r["Invalid"] for r in summary if r["Tested"]!="NA")
    filtered = sum(r["Filtered"] for r in summary if r["Tested"]!="NA")
    task.save(f"共 {len(d.traits)} 个性状，每个性状核对 {d.m:,} 个 SNP。"
              f"有效 {valid:,} 个，过滤 {filtered:,} 个，统计量无效 {invalid:,} 个。"
              f"\n\nGEMMA -lmm 1，Wald 双侧检验。05C 全标记亲缘矩阵，截距和选定 PC。{CENTER_NOTE}"
              "效应按 ALT 剂量报告。缺测表型使用 NA。所有标记均保留一行，只有 OK 参与显著性判断。"
              "Trait_Hits 包含 Study_Hits。过滤原因与无效数值见各性状的 statistics.tsv.gz。",
              summary=task.out/"summary.tsv",**files)


if __name__=="__main__":
    run(stage("06B"))
