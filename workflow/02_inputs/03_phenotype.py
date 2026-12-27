"""02C 按声明保留原始测量值，登记错误、缺失码和未知单位。不替换或拟合表型。"""
import csv
from decimal import Decimal,InvalidOperation
import json
from openpyxl import load_workbook
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments, location, fresh, finish, save, unique
from common.inputs import study,sample_id
from common.tables import TRAITS,read_table,check_traits,is_zero


def source_rows(path,cfg):
    if path.suffix.lower()==".xlsx":
        book=load_workbook(path,read_only=True,data_only=False)
        try:
            sheet=book[cfg["worksheet"]]
            sheet.reset_dimensions()
            for i,row in enumerate(sheet.iter_rows(min_row=cfg["header_row"]),cfg["header_row"]):
                yield i,[("" if c.value is None else str(c.value),c.data_type) for c in row]
        finally:
            book.close()
    else:
        with path.open(encoding="utf-8-sig",newline="") as f:
            reader=csv.reader(f,delimiter="\t" if path.suffix.lower()==".tsv" else ",",strict=True)
            for i,row in enumerate(reader,1):
                if i>=cfg["header_row"]:
                    yield i,[(v,"s") for v in row]


def diagnosis(value,kind,row,codes):
    if kind=="f":
        return "FORMULA_UNEVALUATED"
    if kind=="e":
        return "EXCEL_ERROR_DECLARED" if value in codes else "EXCEL_ERROR"
    if value=="":
        return "EMPTY"
    if value in codes:
        return "DECLARED_MISSING"
    if kind in ("b","d"):
        return "NOT_NUMERIC"
    if is_zero(value):
        return "ZERO_"+row["Zero_Policy"]
    try:
        if not Decimal(value).is_finite() or "_" in value:
            return "NOT_FINITE"
    except InvalidOperation:
        return "UNKNOWN_TEXT"
    return None


def run(root,study_id,run):
    out=fresh(location(root,"studies",study_id,"02C",run))
    cfg,files=study(root,study_id)
    src=cfg["phenotypes"]
    traits=read_table(files["traits"],TRAITS)
    check_traits(traits,cfg["multi_min_observed"])
    source=unique(traits,"Source_Column")
    codes={k:set(json.loads(t["Missing_Codes"])) for k,t in source.items()}
    raw=source_rows(files["observations"],src)
    _,top=next(raw,(None,[]))
    header=[v for v,_ in top]
    if (len(set(header))!=len(header) or set(header)!={src["id_column"],*source}
            or src["id_column"] in source or {"Sample_ID","Source_Row"}&source.keys()):
        raise ValueError("原始表头、ID 列或性状定义不一致，禁止静默丢列")
    idx=header.index(src["id_column"])
    cols=[x for x in header if x!=src["id_column"]]
    data,issues,seen=[],[],set()
    for i,cells in raw:
        if not any(v for v,_ in cells):
            issues.append([i,"","","","BLANK_ROW"])
            continue
        if files["observations"].suffix.lower()==".xlsx" and len(cells)<len(header):
            cells.extend([("","s")]*(len(header)-len(cells)))
        if len(cells)!=len(header):
            raise ValueError(f"原表第 {i} 行宽度不一致")
        name,kind=cells[idx]
        if kind not in ("s","str","inlineStr"):
            raise ValueError(f"第 {i} 行编号需用文本存放，避免前导零丢失")
        if sample_id(name) in seen:
            raise ValueError(f"重复的宽表样本 {name}，不自动合并")
        seen.add(name)
        record=[name,i]
        for j,(v,kind) in enumerate(cells):
            if j==idx:
                continue
            col=header[j]
            record.append(v)
            flag=diagnosis(v,kind,source[col],codes[col])
            if flag:
                issues.append([i,name,col,v,flag])
        data.append(record)
    if not data:
        raise ValueError("表型没有记录")
    dictionary=[]
    for c in cols:
        row=source[c]
        flags=[]
        for key in ("Unit","Direction","Scale","Name_CN","Name_EN","Method","Planned_Role","Zero_Policy"):
            if row[key] in ("","UNKNOWN","未注明","UNASSIGNED","REVIEW"):
                flags.append(key)
        dictionary.append([row[k] for k in TRAITS]+[",".join(flags) or "OK"])
    mat,dct,log=out/"phenotypes.tsv",out/"trait_dictionary.tsv",out/"issues.tsv"
    save(mat,["Sample_ID","Source_Row",*cols],data)
    save(dct,[*TRAITS,"Review_Fields"],dictionary)
    save(log,"Source_Row Sample_ID Source_Column Raw_Value Reason",issues)
    finish(root,out,study_id,f"保留 {len(data)} 份材料、{len(cols)} 个测量列。"
           f"单元格和空行记录 {len(issues)} 条，含已声明的零值与缺失。"
           "公式保留原文，不在此处计算。未改值或选择材料。",
           dict(files,matrix=mat,dictionary=dct,cell_notes=log))


if __name__=="__main__":
    run(**vars(arguments(__doc__,"study_id").parse_args()))
