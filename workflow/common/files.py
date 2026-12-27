"""版本目录和交接清单。按明确的相对路径取数，拒绝无来源、半成品及同名替换。"""
from argparse import ArgumentParser
import csv
from hashlib import file_digest
from pathlib import Path

from .paths import inside, required_file, new_directory
from .settings import identifier

RELEASE = "2.1.0"
COLUMNS = ["Release","Step","Owner","Run","Name","Path","Bytes","Content_ID"]


def valid(name):
    if not identifier(name):
        raise ValueError(f"编号只能使用字母数字和 . _ -，首位为字母数字 {name!r}")
    return name


def arguments(description, owner):
    p=ArgumentParser(description=description)
    p.add_argument("root",type=lambda x: Path(x).resolve(strict=True),help="数据根目录")
    p.add_argument(owner,type=valid)
    p.add_argument("run",type=valid,help="本步新版本号，例如 r1")
    return p


def location(root, scope, owner, step, run):
    home=inside(root,scope+"/"+valid(owner))
    if scope!="references":
        home=inside(home,{"02":"02_inputs","03":"03_genotype_qc","04":"04_phenotype_qc",
                          "05":"05_population","06":"06_gwas","07":"07_delivery"}[step[:2]])
    return inside(home,valid(step)+"_"+valid(run))


def fresh(folder):
    folder.parent.mkdir(parents=True,exist_ok=True)
    return new_directory(folder.parent,folder.name)


def save(path, columns, rows):
    if isinstance(columns,str):
        columns=columns.split()
    with path.open("x",encoding="utf8",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(columns)
        for row in rows:
            if len(row)!=len(columns):
                raise ValueError(f"{path} 输出列数不符")
            out.writerow(row)


def records(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        table=csv.DictReader(f,delimiter="\t",strict=True)
        fields=table.fieldnames
        if not fields or "" in fields or len(set(fields))!=len(fields):
            raise ValueError(f"{path} 缺失或重复表头")
        for row in table:
            if None in row or None in row.values():
                raise ValueError(f"{path} 第 {table.line_num} 行列数错误")
            yield row


def unique(rows,key):
    values={}
    for r in rows:
        k=r[key]
        if not k or k in values:
            raise ValueError(f"{key} 为空或重复 {k!r}")
        values[k]=r
    return values


def content(path):
    # 同名同大小的面板或审阅表也可能来自不同批次。只在交接时验证，不建立额外校验文件。
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def finish(root,out,owner,notes,files,*,verified=None):
    """最后写交接表。只登记明确交付的输入和产物，路径相对数据根。"""
    step,run=out.name.split("_",1)
    with (out/"report.md").open("x",encoding="utf8") as f:
        print(f"# {step} · {owner} · {run}\n\n{notes}\n",file=f)
    rows=[]
    for name,file in files.items():
        rel=file.relative_to(root).as_posix()
        fp=required_file(root,rel)
        identity=(verified or {}).get(fp) or content(fp)
        rows.append([RELEASE,step,owner,run,valid(name),rel,fp.stat().st_size,identity])
    if not rows:
        raise ValueError("未指定交接产物")
    save(out/"inputs.tsv",COLUMNS,rows)
    print(out/"report.md")


def receive(root,folder,owner,*names,verified=None):
    """只核对本次要使用的产物。使用者须明确指定版本，不自动找最新版。"""
    step,run=folder.name.split("_",1)
    rows=unique(records(required_file(folder,"inputs.tsv")),"Name")
    if not rows or any(list(r)!=COLUMNS or (r["Release"],r["Step"],r["Owner"],r["Run"])
                       !=(RELEASE,step,owner,run) for r in rows.values()):
        raise ValueError(f"批次、步骤或发布版本不一致 {folder}")
    result={}
    for name in names or rows:
        if name not in rows:
            raise ValueError(f"{folder} 缺少交接项 {name}")
        item=rows[name]
        path=required_file(root,item["Path"])
        if str(path.stat().st_size)!=item["Bytes"] or content(path)!=item["Content_ID"]:
            raise ValueError(f"交接内容已改变 {path}")
        if verified is not None:
            verified[path]=item["Content_ID"]
        result[name]=path
    return result
