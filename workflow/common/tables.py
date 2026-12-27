"""输入样本和性状声明的固定字段。原始值由 02C 另行登记。"""
import csv
import json
from collections import defaultdict
from decimal import Decimal, InvalidOperation

from .settings import identifier, text

SAMPLES = ("Sample_ID", "Name", "Subspecies", "Source", "Batch")
TRAITS = ("Source_Column", "Trait_ID", "Name_CN", "Name_EN", "Unit", "Year", "Environment",
          "Method", "Scale", "Direction", "Planned_Role", "Zero_Policy", "Missing_Codes")


def read_table(path, fields, *, allow_empty=False):
    """接口表按字面量 TSV 读取，保留前导零。只有检查空模板时允许仅有表头。"""
    rows, seen = [], set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if tuple(next(reader, ())) != fields:
            raise ValueError(f"{path} 表头应为 {' '.join(fields)}")
        for line, values in enumerate(reader, 2):
            if len(values) != len(fields) or not all(v == "" or text(v) for v in values):
                raise ValueError(f"{path} 第 {line} 行列数错误或含多余空白")
            key = values[0]
            if not key or key in seen:
                raise ValueError(f"{path} 第 {line} 行 {fields[0]} 为空或重复 {key!r}")
            # 只报错。不能猜测导出工具增加了引号，更不能悄悄合并原始编号。
            if (key.startswith(('"', '“')) or key.endswith(('"', '”'))
                    or (key.startswith("'") and key.endswith("'"))):
                raise ValueError(f"{path} 第 {line} 行 {fields[0]} 含边界引号，请核对原表 {key!r}")
            if fields == SAMPLES and any(c.isspace() for c in key):
                raise ValueError(f"{path} 第 {line} 行 Sample_ID 不能含空白")
            seen.add(key)
            rows.append(dict(zip(fields, values)))
    if not rows and not allow_empty:
        raise ValueError(f"{path} 只有模板表头，没有记录")
    return rows


OPTIONS = {
    "Method": ("SINGLE", "BLUP", "PRECOMPUTED", "UNASSIGNED"),
    "Scale": ("RAW", "ZSCORE", "UNKNOWN"),
    "Direction": ("HIGHER", "LOWER", "UNKNOWN"),
    "Planned_Role": ("PRIMARY", "SENSITIVITY", "REVIEW_ONLY", "EXCLUDE", "UNASSIGNED"),
    "Zero_Policy": ("KEEP", "MISSING", "REVIEW"),
}


def check_traits(rows, multi_min_observed):
    groups = defaultdict(list)
    for row in rows:
        source, trait = row["Source_Column"], row["Trait_ID"]
        if not identifier(trait):
            raise ValueError(f"{source} 的 Trait_ID 不合要求")
        for field, choices in OPTIONS.items():
            if row[field] not in choices:
                raise ValueError(f"{source} 的 {field} 限定为 {choices}")
        try:
            codes = json.loads(row["Missing_Codes"])
        except ValueError as exc:
            raise ValueError(f"{source} 的 Missing_Codes 应为 JSON 字符串数组") from exc
        if (type(codes) is not list or not all(type(v) is str for v in codes)
                or len(codes) != len(set(codes))):
            raise ValueError(f"{source} 的缺失编码须是互异的文本")
        if any(is_zero(v) for v in codes):
            raise ValueError(f"{source} 的数值零只由 Zero_Policy 定义")
        if row["Planned_Role"] in ("PRIMARY", "SENSITIVITY"):
            if row["Method"] == "UNASSIGNED" or row["Scale"] == "UNKNOWN" or row["Zero_Policy"] == "REVIEW":
                raise ValueError(f"{source} 仍缺少方法、尺度或零值声明")
        groups[trait].append(row)
    for trait, members in groups.items():
        for key in ("Method", "Scale", "Direction", "Planned_Role"):
            if len({r[key] for r in members}) != 1:
                raise ValueError(f"{trait} 的 {key} 在各列间不一致")
        method = members[0]["Method"]
        if method == "BLUP":
            environments = {(r["Year"], r["Environment"]) for r in members}
            if len(environments) < 2 or len(environments) != len(members) or ("", "") in environments:
                raise ValueError(f"{trait} 必须分别声明至少两个不同环境")
            if multi_min_observed is None:
                raise ValueError(f"{trait} 缺少研究级 multi_min_observed")
            if members[0]["Scale"] == "RAW" and len({r["Unit"] for r in members}) > 1:
                raise ValueError(f"{trait} 的原尺度单位不一致")
        elif len(members) > 1:
            raise ValueError(f"{trait} 非多环境方法不能重复使用同一性状编号")


def is_zero(value):
    try:
        return Decimal(value).is_zero()
    except InvalidOperation:
        return False
