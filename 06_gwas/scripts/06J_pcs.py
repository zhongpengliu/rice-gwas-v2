"""06J 固定同一表型、面板、K 和筛选规则，仅改变 05B 的 PC 数量。"""
from copy import copy
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import per_trait,stage
from common.files import records,save,unique
from genomic import scan
from sensitivity import compare,deliver,gemma_files,inputs,omitted,table
from study_data import check_response


def components(task,d):
    values = unique(records(task.read("06A","pcs")),"Sample_ID")
    if list(values)!=d.ids:
        raise ValueError("05B 与 03E 材料顺序不同")
    names = list(values[d.ids[0]])[1:]
    if names!=[f"PC{i+1}" for i in range(len(names))]:
        raise ValueError("05B 的主成分列不连续")
    x = np.array([[1,*(float(row[k]) for k in names)] for row in values.values()])
    if not np.isfinite(x).all() or not np.array_equal(x[:,:d.cov.shape[1]],d.cov):
        raise ValueError("05B 和 06A 的协变量数值不符")
    return x


def run_case(item):
    d,trait,pc,x = item
    case = f"PC{pc}"
    n = int(d.plan[trait]["N"])
    if pc>=x.shape[1]:
        return omitted(d,trait,case,n,pc,"PC_UNAVAILABLE"),[],{}
    if pc==d.rules["pcs"]:
        return omitted(d,trait,case,n,pc,"BASELINE"),[],{}
    other = copy(d)
    other.cov = x[:,:pc+1]
    reason = check_response(d.y[trait],other.cov,d.rules["min_observed"])
    if reason!="OK":
        return omitted(d,trait,case,n,pc,reason),[],{}
    folder = d.out/"traits"/trait/case
    metrics = scan(other,trait,folder)
    files = gemma_files(folder,trait+"_"+case,metrics["Tested"])
    row,hits = compare(d,trait,case,n,pc,table(folder/"statistics.tsv.gz"))
    return row,hits,files


def run(task):
    d = inputs(task)
    x = components(task,d)
    counts = sorted(set(task.cfg["counts"])|{d.rules["pcs"]})
    for trait in d.traits:
        (d.out/"traits"/trait).mkdir(parents=True)
    jobs = [(d,t,k,x) for t in d.traits for k in counts]
    result = per_trait(run_case,jobs,task.jobs)
    rows = [r for r,_,_ in result]
    hits = [h for _,a,_ in result for h in a]
    files = {k:v for _,_,f in result for k,v in f.items()}
    deliver(task,rows,hits,f"05B 提供 {x.shape[1]-1} 个 PC，主分析为 {d.rules['pcs']} 个，本步跳过，汇总时再引用 06B。"
            "0 表示截距和亲缘矩阵仍保留。PC_UNAVAILABLE 表示所需列不足，未降低数量重算。"
            "比较 λGC、效应方向和命中，不能按显著数量选择 PC 数。",files)


if __name__=="__main__":
    run(stage("06J"))
