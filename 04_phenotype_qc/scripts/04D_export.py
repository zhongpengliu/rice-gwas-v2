"""04D 按最终用途分别导出矩阵。只统计能与 03E 配对的样本数，不裁掉行。"""
from collections import Counter, defaultdict
from pathlib import Path
import math
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import records, save, unique
from common.inputs import sample_id
from common.phenotype import ROLES, stage


def panel_ids(task):
    if not task.cfg["use_panel"]:
        return None
    fam = task.read("export_table","fam","panel.fam")
    ids = set()
    with fam.open(encoding="utf8") as stream:
        for i,line in enumerate(stream,1):
            cols = line.split()
            if len(cols)!=6 or cols[0]!=cols[1] or sample_id(cols[1]) in ids:
                raise ValueError(f"03E 的 FID/IID 重复或不符，第 {i} 行")
            ids.add(cols[1])
    if not ids:
        raise ValueError("03E 缺少材料")
    task.links["fam"] = fam
    return ids


def write_matrix(path, ids, selected, values):
    header = ["Sample_ID",*selected]
    save(path,header,([s,*(values[k][s] for k in selected)] for s in ids))
    for row,s in zip(records(path),ids,strict=True):
        if row["Sample_ID"]!=s or list(row)!=header or any(row[k]!=values[k][s] for k in selected):
            raise ValueError(f"导出样本顺序或数值不一致 {s}")


def run(task):
    out = task.out
    panel = panel_ids(task)
    models = unique(records(task.read("estimate_table","models","models.tsv")),"Trait_ID")
    task.links["clean_table"] = task.read("estimate_table","clean_table",None)
    original = unique(records(task.read("clean_table","clean","clean.tsv")),"Sample_ID")
    sources = defaultdict(list)
    for r in records(task.read("estimate_table","sources","sources.tsv")):
        sources[r["Trait_ID"]].append(r["Source_Column"])
    if not original or not models or set(models)!=set(sources):
        raise ValueError("设计、估计结果或来源列不完整")
    ids = list(original)
    values = {k:{} for k in models}
    for r in records(task.read("estimate_table","estimates","estimates.tsv")):
        key,s,y = r["Trait_ID"],r["Sample_ID"],r["Value"]
        if key not in models or s not in original or s in values[key]:
            raise ValueError(f"性状或样本不符或重复 {key} {s}")
        n = int(r["N_Env"])
        if n<0 or n>len(sources[key]) or (y!="NA" and (not n or not math.isfinite(float(y)))):
            raise ValueError(f"观测环境数或估计值错误 {key} {s}")
        if models[key]["Method"] in ("raw","precomputed"):
            old = original[s][sources[key][0]]
            if (y=="NA")!=(old=="NA") or (y!="NA" and float(y)!=float(old)):
                raise ValueError(f"单环境值改变 {key} {s}")
            y = old  # 单环境和预计算数据保留 04A 原有数字精度。
        values[key][s] = y

    primary, sensitivity = [], []
    for key,m in models.items():
        v = values[key]
        if list(v)!=ids or m["Role"] not in ROLES or m["Planned_Role"] not in ROLES:
            raise ValueError(f"样本顺序或性状分类不一致 {key}")
        valid = {s for s in ids if v[s]!="NA"}
        if len(valid)!=int(m["Valid"]) or ROLES.index(m["Role"])<ROLES.index(m["Planned_Role"]):
            raise ValueError(f"性状计数不一致或用途意外升级 {key}")
        if m["Role"]!="REVIEW_ONLY" and (m["Fit"] not in ("OBSERVED","OK")
                or len(valid)!=int(m["Observed"]) or len({float(v[s]) for s in valid})<2):
            raise ValueError(f"计划导出的性状没有可用结果 {key}")
        m["Panel_N"] = len(panel) if panel is not None else "NA"
        m["Paired_N"] = len(valid & panel) if panel is not None else "NA"
        m["Output"] = "NONE"
        if m["Role"]=="PRIMARY":
            primary.append(key)
            m["Output"] = "traits.tsv"
        elif m["Role"]=="SENSITIVITY" and task.cfg["export_sensitivity"]:
            sensitivity.append(key)
            m["Output"] = "sensitivity.tsv"
    write_matrix(out/"traits.tsv",ids,primary,values)
    write_matrix(out/"sensitivity.tsv",ids,sensitivity,values)
    save(out/"trait_status.tsv",list(next(iter(models.values()))),[list(m.values()) for m in models.values()])
    counts = Counter(m["Role"] for m in models.values())
    msg = f"表型保留 {len(ids)} 份，性状设计 {len(models)} 项。"
    msg += "，".join(f"{k} {counts[k]}" for k in ROLES)+"。\n\n"
    msg += f"traits.tsv 主分析 {len(primary)} 列，sensitivity.tsv 另列 {len(sensitivity)} 项。"
    if panel is not None:
        msg += f"03E 有 {len(panel)} 份，其中 {len(panel.intersection(ids))} 份有对应表型行。逐性状非缺失交集见 Paired_N。"
    else:
        msg += "未启用面板核对。Paired_N 为 NA。"
    if not primary:
        msg += "\n\n**NO_PRIMARY**　无合格主性状，主矩阵只有样本编号，不能用于主分析。"
    elif panel is not None and not any(models[k]["Paired_N"] for k in primary):
        msg += "\n\n**NO_OVERLAP**　没有与面板配对的有效主表型，不能开展联合分析。"
    msg += "\n\n按 trait_status.tsv 的 Role 和 Output 读取。04 已结束，未调用其他模块。"
    task.save(msg,traits=out/"traits.tsv",sensitivity=out/"sensitivity.tsv",status=out/"trait_status.tsv")


if __name__=="__main__":
    run(stage("04D"))
