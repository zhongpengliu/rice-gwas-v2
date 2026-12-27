"""按原始文本读取宽表。XLSX 取 XML 里的值，避免浮点数舍入或按显示格式改日期。"""
import csv
from pathlib import PurePosixPath
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from openpyxl.utils.cell import column_index_from_string, coordinate_from_string

X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def text_parts(item):
    # 只拼单元格正文和富文本，不附加拼音等辅助标注。
    return "".join(child.text or "" if child.tag == X + "t" else child.findtext(X + "t", "")
                   for child in item if child.tag in (X + "t", X + "r"))


def value(cell, strings):
    formula = cell.find(X + "f")
    if formula is not None:
        if not formula.text or formula.get("t", "normal") != "normal":
            raise ValueError(f"{cell.get('r')} 含共享、数组或不可还原的公式，请提供明确的原始值")
        return "=" + formula.text, "formula"
    kind = cell.get("t", "n")
    raw = cell.findtext(X + "v", "")
    if kind == "s":
        if not raw.isdigit() or int(raw) >= len(strings):
            raise ValueError(f"{cell.get('r')} 共享文本下标无效")
        return strings[int(raw)], "text"
    if kind == "inlineStr":
        inline = cell.find(X + "is")
        return text_parts(inline) if inline is not None else "", "text"
    types = {"n": "number", "str": "text", "e": "error", "b": "boolean", "d": "date"}
    if kind not in types:
        raise ValueError(f"{cell.get('r')} 不支持的 XLSX 值类型 {kind!r}")
    return raw, types[kind]


def sheet_file(book, title):
    sheets = ET.fromstring(book.read("xl/workbook.xml")).iter(X + "sheet")
    ids = [s.get(REL + "id") for s in sheets if s.get("name") == title]
    if len(ids) != 1 or not ids[0]:
        raise ValueError(f"工作表名称缺失或不唯一 {title!r}")
    rels = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
    targets = [r.get("Target") for r in rels if r.get("Id") == ids[0]
               and r.get("Type", "").endswith("/worksheet") and r.get("TargetMode", "Internal") == "Internal"]
    if len(targets) != 1 or not targets[0]:
        raise ValueError("工作表不是唯一的内部工作表")
    path = PurePosixPath("xl") / targets[0]
    if ".." in path.parts:
        raise ValueError("工作表路径异常")
    return str(path).lstrip("/")


def excel_rows(path, title):
    with ZipFile(path) as book:
        if len(set(book.namelist())) != len(book.namelist()):
            raise ValueError("XLSX 内部存在重名文件")
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            strings = [text_parts(t) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open(sheet_file(book, title)) as stream:
            previous = 0
            for _, row in ET.iterparse(stream):
                if row.tag != X + "row":
                    continue
                i = int(row.attrib["r"])
                if not previous < i <= 1048576:
                    raise ValueError(f"Excel 行号重复、乱序或越界 {i}")
                previous = i
                cells = {}
                for cell in row.iterfind(X + "c"):
                    letter, n = coordinate_from_string(cell.attrib["r"])
                    j = column_index_from_string(letter)
                    if i != n or j in cells or j > 16384:
                        raise ValueError(f"Excel 单元格定位错误 {cell.attrib['r']}")
                    cells[j] = value(cell, strings)
                # 有格式但无值的尾部单元格可忽略，行内未写出的空格必须保留位置。
                width = max((j for j, (v, _) in cells.items() if v), default=0)
                yield i, [cells.get(j, ("", "blank")) for j in range(1, width + 1)]
                row.clear()


def source_rows(path, cfg):
    if path.suffix.lower() == ".xlsx":
        yield from excel_rows(path, cfg["worksheet"])
    else:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            sep = "\t" if path.suffix.lower() == ".tsv" else ","
            for i, row in enumerate(csv.reader(stream, delimiter=sep, strict=True), 1):
                yield i, [(v, "plain") for v in row]
