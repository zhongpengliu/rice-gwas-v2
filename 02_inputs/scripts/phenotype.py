"""02C　按原表顺序登记测量列、原值和来源。查看 traits.tsv、issues.tsv 和报告。"""
from collections import Counter
import csv
from decimal import Decimal
from pathlib import Path
import re
import sys
from openpyxl.utils.cell import get_column_letter

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.files import arguments, location, fresh, finish, save
from common.inputs import study, sample_id, TRAITS, metadata
from common.paths import distinct_files
from common.settings import text
from common.workbook import source_rows


def columns(header, cfg):
    labels = [v for v, _ in header]
    names = [v for v in labels if v]
    if not names or len(set(names)) != len(names) or any(not text(v) for v in names):
        raise ValueError("表头重复、缺失或含首尾空白")
    if any(v and kind not in ("text", "plain") for v, kind in header):
        raise ValueError("请用文本表头，避免引入公式或格式化编号")
    empty = {j for j, v in enumerate(labels, 1) if not v}
    if empty != set(cfg["unnamed_metadata_positions"]):
        raise ValueError(f"空表头位置 {sorted(empty)} 与明确声明的无名材料信息列不符")
    meta = {cfg["id_column"], *cfg["metadata_columns"]}
    if meta - set(names):
        raise ValueError(f"找不到声明的 ID 或元数据列 {sorted(meta - set(names))}")
    traits = {i: v for i, v in enumerate(labels) if v and v not in meta}
    if not traits or {"Sample_ID", "Source_Row"} & set(traits.values()):
        raise ValueError("缺少测量列或测量列与固定字段重名")
    return labels.index(cfg["id_column"]), traits


def reason(value, kind):
    if value == "":
        return "EMPTY"
    if kind in ("formula", "error", "boolean", "date"):
        return {"formula": "FORMULA_UNEVALUATED", "error": "EXCEL_ERROR",
                "boolean": "BOOLEAN", "date": "DATE"}[kind]
    numeric = re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?", value)
    if not numeric:
        if kind == "number":
            raise ValueError(f"XLSX 数值格内容异常 {value!r}")
        return "TEXT"
    if kind == "text":
        return "NUMERIC_TEXT"
    return "ZERO" if Decimal(value).is_zero() else ""


def run(root, study_id, run, reserved=None):
    out = fresh(location(root, "studies", study_id, "02C", run), reserved)
    cfg, files = study(root, study_id)
    distinct_files(files)
    source = files["observations"]
    raw = source_rows(source, cfg)
    header = next((row for i, row in raw if i == cfg["header_row"]), None)
    if not header:
        raise ValueError(f"未找到表头行 {cfg['header_row']}")
    key, traits = columns(header, cfg)
    notes = metadata(files.get("traits_source"), TRAITS)
    extra = notes.keys() - set(traits.values())
    if extra:
        raise ValueError(f"字典存在未匹配的测量列 {sorted(extra)}")
    dictionary = [[name, *(notes.get(name, {}).get(k) or "UNKNOWN" for k in TRAITS[1:])]
                  for name in traits.values()]
    table, matrix, issues = out / "traits.tsv", out / "phenotypes.tsv", out / "issues.tsv"
    save(table, TRAITS, dictionary)

    # 单行读取并输出。找不到样本编号的记录保留原表定位和原始 ID，绝不按行序拼接。
    seen, flags = set(), Counter()
    letters = [get_column_letter(j) for j in range(1, len(header) + 1)]
    with matrix.open("x", encoding="utf8", newline="") as data, issues.open("x", encoding="utf8", newline="") as log:
        write = csv.writer(data, delimiter="\t", lineterminator="\n").writerow
        issue = csv.writer(log, delimiter="\t", lineterminator="\n").writerow
        write(["Sample_ID", "Source_Row", *traits.values()])
        issue(["Source_Row", "Sample_ID", "Source_Column", "Address", "Raw_Value", "Storage", "Reason"])
        for i, cells in raw:
            if not any(v for v, _ in cells):
                issue([i, "", "", "", "", "blank", "BLANK_ROW"])
                flags["BLANK_ROW"] += 1
                continue
            if source.suffix.lower() == ".xlsx" and len(cells) < len(header):
                cells.extend([("", "blank")] * (len(header) - len(cells)))
            if len(cells) != len(header):
                raise ValueError(f"第 {i} 行宽度和标题不符")
            name, kind = cells[key]
            if name and kind not in ("text", "plain"):
                raise ValueError(f"第 {i} 行编号需用文本保存，防止前导零丢失")
            if name == "" or name in cfg["unassigned_ids"]:
                issue([i, "", cfg["id_column"], letters[key] + str(i), name, kind, "NO_SAMPLE_ID"])
                flags["NO_SAMPLE_ID"] += 1
                continue
            if sample_id(name) in seen:
                raise ValueError(f"第 {i} 行出现重复样本 {name!r}，不能自动合并")
            seen.add(name)
            write([name, i, *(cells[j][0] for j in traits)])
            for j, label in traits.items():
                v, kind = cells[j]
                flag = reason(v, kind)
                if flag:
                    issue([i, name, label, letters[j] + str(i), v, kind, flag])
                    flags[flag] += 1
    if not seen:
        raise ValueError("没有具有明确编号的表型记录")
    unknown = sum(r[3] == "UNKNOWN" for r in dictionary)
    report = (f"有编号 {len(seen)} 行，{len(traits)} 个测量列，{len(seen)*len(traits)} 个单元格。"
              f"另有无编号 {flags['NO_SAMPLE_ID']} 行，整行空白 {flags['BLANK_ROW']} 行。"
              f"字典提供 {len(notes)} 列说明，单位 UNKNOWN 共 {unknown} 列。\n\n"
              "原始值按存储内容保留。零值、错误、文本和空白只登记，不推定缺失，不计算公式。\n\n")
    report += "\n".join(f"- {k}　{v}" for k, v in sorted(flags.items()) if v)
    finish(root, out, study_id, report, dict(files, matrix=matrix, dictionary=table, cell_notes=issues))


if __name__ == "__main__":
    run(**vars(arguments(__doc__, "study_id").parse_args()))
