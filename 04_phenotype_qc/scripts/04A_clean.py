"""04A 读取 02C 和可选设计表。只写数值副本、逐格原因及设计模板。"""
from collections import Counter
from decimal import Decimal
from pathlib import Path
import csv
import math
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import records, save, unique, valid
from common.phenotype import ROLES, stage
from common.settings import text

FIELDS = ("Source_Column Trait_ID Method Scale Direction Planned_Role Zero_Policy Missing_Codes "
          "Type Unit Year Environment Min Max Numerator Denominator Reciprocal_With Tolerance Serial_Column").split()
POLICIES = "Zero_Policy Missing_Codes Type Unit Year Environment Min Max Numerator Denominator Reciprocal_With Tolerance Serial_Column".split()
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")


def numeric(value):
    if not NUMBER.fullmatch(value) or not math.isfinite(float(value)):
        return False
    return float(value) != 0 or Decimal(value).is_zero()


def design(dictionary, path, zero):
    """一列可供不同分析设计使用，但来源列的清理规则只能有一套。"""
    given = {}
    if path:
        with path.open(encoding="utf-8-sig",newline="") as f:
            header = next(csv.reader(f,delimiter="\t"),[])
        if "Source_Column" not in header or set(header)-set(FIELDS):
            raise ValueError(f"请检查设计表表头 {header}")
        for r in records(path):
            key = r["Source_Column"]
            if key not in dictionary or any(v and not text(v) for v in r.values()):
                raise ValueError(f"未登记的来源列或多余空白 {key!r}")
            given.setdefault(key,[]).append(r)
        if not given:
            raise ValueError("指定的设计表没有数据行")
    rows, per_source, targets = [], {}, {}
    assigned = {r.get("Trait_ID") for entries in given.values() for r in entries}
    for j,(name,info) in enumerate(dictionary.items(),1):
        for supplied in given.get(name,[{}]):
            r = {k:supplied.get(k,"") for k in FIELDS}
            r["Source_Column"] = name
            r["Method"] = r["Method"] or "pending"
            if not r["Trait_ID"] and r["Method"]=="pending":
                r["Trait_ID"] = f"T{j:04d}"
                while r["Trait_ID"] in assigned:
                    r["Trait_ID"] += "_pending"
            target = valid(r["Trait_ID"])
            if target in ("Sample_ID","Source_Row"):
                raise ValueError("Trait_ID 不能与固定字段重名")
            for key in ("Year","Environment","Unit"):
                if r[key] and info[key]!="UNKNOWN" and r[key]!=info[key]:
                    raise ValueError(f"{name} 与 02C 的 {key} 冲突")
                r[key] = r[key] or info[key]
            r["Scale"] = r["Scale"] or "raw"
            r["Direction"] = r["Direction"] or "unknown"
            r["Type"] = r["Type"] or ("unknown" if r["Method"]=="pending" else "continuous")
            r["Planned_Role"] = r["Planned_Role"] or "REVIEW_ONLY"
            r["Zero_Policy"] = r["Zero_Policy"] or zero
            for key,allowed in {
                "Method":("pending","raw","precomputed","BLUE","BLUP"),
                "Type":("continuous","count","binary","ordinal","categorical","unknown"),
                "Scale":("raw","zscore"), "Direction":("high","low","unknown"),
                "Planned_Role":ROLES, "Zero_Policy":("keep","missing","review")
            }.items():
                if r[key] not in allowed:
                    raise ValueError(f"{name} 的 {key} 取值无效 {r[key]}")
            if r["Method"] in ("raw","precomputed") and r["Scale"]!="raw":
                raise ValueError(f"{name} 原值或预计算列不能再次变换")
            codes = r["Missing_Codes"].split("|") if r["Missing_Codes"] else []
            if any(not text(c) or (numeric(c) and not float(c)) for c in codes):
                raise ValueError("零值请使用 Zero_Policy，缺失码使用 | 分隔")
            for key in ("Min","Max","Tolerance"):
                if r[key] and not numeric(r[key]):
                    raise ValueError(f"{name} 非法界限 {key}")
            if r["Min"] or r["Max"]:
                if r["Unit"]=="UNKNOWN" or float(r["Min"] or "-inf")>float(r["Max"] or "inf"):
                    raise ValueError(f"{name} 限值需确认单位，且下限不能高于上限")
            if bool(r["Numerator"])!=bool(r["Denominator"]) or (r["Tolerance"] and float(r["Tolerance"])<0):
                raise ValueError(f"{name} 请同时填写分子分母，误差不能为负")
            for key in ("Numerator","Denominator","Reciprocal_With"):
                if r[key] and (r[key] not in dictionary or r[key]==name):
                    raise ValueError(f"{name} 对照列错误 {key}")
            if name in per_source and any(r[k]!=per_source[name][k] for k in POLICIES):
                raise ValueError(f"来源列 {name} 的处理规则冲突")
            group = targets.setdefault(target,[])
            if any(a["Source_Column"]==name for a in group):
                raise ValueError(f"{target} 重复登记 {name}")
            if group and (r["Method"] not in ("BLUE","BLUP") or any(
                    group[0][k]!=r[k] for k in ("Method","Scale","Direction","Planned_Role","Type"))):
                raise ValueError(f"{target} 方法、类型、用途冲突或单环境重复")
            group.append(r)
            per_source[name] = r
            rows.append(r)
    return rows, per_source


def clean(value, reason, rule):
    if reason in ("EXCEL_ERROR","BOOLEAN","DATE","FORMULA_UNEVALUATED") or not value:
        return "NA", reason or "EMPTY"
    if value in rule["Missing_Codes"].split("|"):
        return "NA","DECLARED_MISSING"
    if not numeric(value):
        return "NA","UNRESOLVED_TEXT" if reason=="TEXT" else "INVALID_NUMBER"
    if float(value)==0:
        if rule["Zero_Policy"]=="missing":
            return "NA","ZERO_MISSING"
        if rule["Zero_Policy"]=="review":
            return value,"ZERO_REVIEW"
    if ((rule["Min"] and Decimal(value)<Decimal(rule["Min"])) or
            (rule["Max"] and Decimal(value)>Decimal(rule["Max"]))):
        return "NA","OUT_OF_RANGE"
    return value, "NUMERIC_TEXT" if reason=="NUMERIC_TEXT" else ""


def run(task):
    matrix = task.read("phenotype_table","matrix","phenotypes.tsv")
    dictionary = unique(records(task.read("phenotype_table","dictionary","traits.tsv")),"Source_Column")
    issues = task.read("phenotype_table","cell_notes","issues.tsv")
    plan, rules = design(dictionary,task.links.get("design"),task.cfg["zero_policy"])
    notes = {}
    for item in records(issues):
        if not item["Sample_ID"]:
            continue
        key = item["Sample_ID"],item["Source_Column"]
        if key in notes:
            raise ValueError(f"02C 重复的单元格 {key}")
        notes[key] = item
    out = task.out
    save(out/"trait_plan.tsv",FIELDS,([r[f] for f in FIELDS] for r in plan))
    seen, counts = set(), Counter()
    with (out/"clean.tsv").open("x",encoding="utf8",newline="") as f, \
            (out/"changes.tsv").open("x",encoding="utf8",newline="") as g:
        write = csv.writer(f,delimiter="\t",lineterminator="\n").writerow
        log = csv.writer(g,delimiter="\t",lineterminator="\n").writerow
        expected = ["Sample_ID","Source_Row",*dictionary]
        write(expected)
        log("Sample_ID Source_Row Source_Column Address Raw_Value Value Reason".split())
        for r in records(matrix):
            sid,row = r["Sample_ID"],r["Source_Row"]
            if not sid or sid in seen or list(r)!=expected:
                raise ValueError(f"02C 样本或测量列不一致 {sid}")
            seen.add(sid)
            result = [sid,row]
            for name in dictionary:
                note = notes.pop((sid,name),None)
                if note and (note["Raw_Value"]!=r[name] or note["Source_Row"]!=row):
                    raise ValueError(f"02C 原值或来源行不符 {sid} {name}")
                value,why = clean(r[name],note["Reason"] if note else "",rules[name])
                result.append(value)
                counts["missing" if value=="NA" else "valid"] += 1
                if why:
                    log([sid,row,name,note["Address"] if note else "",r[name],value,why])
                    counts[why] += 1
            write(result)
    if notes or not seen:
        raise ValueError("02C 存在无法匹配的单元格或没有样本")
    n = len(seen)*len(dictionary)
    msg = (f"材料 {len(seen)} 份，测量 {len(dictionary)} 列，共 {n} 格。"
           f"可读数值 {counts['valid']}，分析副本缺失 {counts['missing']}。保留全部材料和原列。\n\n"
           f"待定义测量列 {sum(r['Method']=='pending' for r in rules.values())} 个。"
           "可将 trait_plan.tsv 另存到研究目录填写，重新设计请使用新批次。\n")
    msg += "\n".join(f"- {k}  {v}" for k,v in sorted(counts.items()) if k not in ("valid","missing"))
    task.save(msg,clean=out/"clean.tsv",changes=out/"changes.tsv",plan=out/"trait_plan.tsv")


if __name__=="__main__":
    run(stage("04A"))
