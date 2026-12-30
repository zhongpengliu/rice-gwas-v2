"""版本目录和交接清单。按明确的相对路径取数，拒绝无来源、半成品及同名替换。"""
from argparse import ArgumentParser
import csv
from hashlib import file_digest
from pathlib import Path

from .paths import inside, required_file, new_directory
from .settings import identifier, embedded
from .post import CONSENSUS_FILES, ROBUSTNESS_FILES, DELIVERY_FILES, FUSION_STEPS, check_fusion

RELEASE = "5.0.0-f131.7"
COLUMNS = ["Release","Step","Owner","Run","Name","Path","Bytes","Content_ID"]


def valid(name):
    if not identifier(name):
        raise ValueError(f"编号只能使用字母数字和 . _ -，首位为字母数字 {name!r}")
    return name


def source_run(value):
    parts=value.split("@")
    if len(parts)!=2:
        raise ValueError("请明确提供 编号@版本")
    return valid(parts[0]),valid(parts[1])


def arguments(description, owner):
    p=ArgumentParser(description=description, allow_abbrev=False)
    p.add_argument("root",type=lambda x: Path(x).resolve(strict=True),help="数据根目录")
    p.add_argument(owner,type=valid)
    p.add_argument("run",type=valid,help="本步新版本号，例如 r1")
    p.add_argument("--reserved",type=Path,help="Snakemake 为本步预建的空目录")
    return p


def location(root, scope, owner, step, run):
    home=inside(root,scope+"/"+valid(owner))
    return inside(home,valid(step)+"_"+valid(run))


def fresh(folder, reserved=None):
    # 直接调用程序时独占新目录。Snakemake 预建目录时仍须核对路径和空目录。
    if reserved is None:
        return new_directory(folder.parent,folder.name)
    if reserved != folder or not folder.is_dir() or any(folder.iterdir()):
        raise FileExistsError(f"输出目录不符或已有内容 {folder}")
    return folder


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


def registered_file(root, path):
    # 没有 SNP 被移除时，PLINK 原生的 prune.out 必须是空文件。
    p = inside(root, path)
    if p.parent.name.startswith("05A_") and p.name=="prune.out" and p.is_file():
        return p
    return required_file(root, path)


def finish(root,out,owner,notes,files,*,verified=None):
    """最后写交接表。只登记明确交付的输入和产物，路径相对数据根。"""
    step,run=out.name.split("_",1)
    with (out/"report.md").open("x",encoding="utf8") as f:
        print(f"# {step} · {owner} · {run}\n\n{notes}\n",file=f)
    rows=[]
    for name,file in files.items():
        rel=file.relative_to(root).as_posix()
        fp=registered_file(root,rel)
        identity=(verified or {}).get(fp) or content(fp)
        rows.append([RELEASE,step,owner,run,valid(name),rel,fp.stat().st_size,identity])
    if not rows:
        raise ValueError("未指定交接产物")
    # 交接表一次交付，写入中断时不能被后续步骤当作已完成。
    draft=out/".inputs.tsv.part"
    save(draft,COLUMNS,rows)
    (out/"inputs.tsv").hardlink_to(draft)
    draft.unlink()
    print(out/"report.md")


def manifest(folder,owner):
    """核对清单与融合版本。各数据文件仍在读取时核验内容。"""
    step,run=folder.name.split("_",1)
    rows=unique(records(required_file(folder,"inputs.tsv")),"Name")
    allowed = {RELEASE}
    # M5 的上游接口未变，包括原先只认当前版的 02E 和 05F–05J。
    if step.startswith(("02", "03", "04", "05", "06")) or step == "07A":
        allowed.update({"5.0.0","5.0.0-f131.2","5.0.0-f131.3"})
    if step == "07B":
        # 第一步只读交接。仍要核对规则、完整参数、文件身份和各来源。
        allowed.update({"5.0.0-f131.2","5.0.0-f131.3","5.0.0-f131.5"})
    if step == "07H":
        allowed.update({"5.0.0-f131.3","5.0.0-f131.6"})
    if step in {"07B","07C","07D","07E","07F","07G","07H"}:
        # 本阶段按单步生成的候选及拆批模拟来源。07I 只接收最终版。
        allowed.add("5.0.0-f131.4")
    if step == "02E" or step in {"05F","05G","05H","05I","05J"}:
        return verify_release(rows, allowed, folder, step, owner, run)
    if step.startswith(("02","03","04","05")):
        allowed.update(("2.6.0","2.7.0","2.7.1"))
    if step.startswith(("02","03","04")):
        allowed.add("2.5.0")
    if step.startswith(("02", "03")):
        allowed.update(("2.3.2","2.3.3","2.3.4","2.3.5","2.4.0"))
    if step in ("02A", "02B", "02C", "02D"):
        allowed.update(("2.2.0","2.3.0","2.3.1"))
    elif step == "03A":
        allowed.update(("2.3.0","2.3.1"))
    elif step == "03B":
        allowed.add("2.3.1")
    return verify_release(rows, allowed, folder, step, owner, run)


def verify_release(rows, allowed, folder, step, owner, run):
    releases = {r.get("Release") for r in rows.values()}
    if len(releases) != 1 or not releases <= allowed or any(
            list(r) != COLUMNS or (r["Step"],r["Owner"],r["Run"]) != (step,owner,run)
            for r in rows.values()):
        raise ValueError(f"批次、步骤或发布版本不一致 {folder}")
    if step in FUSION_STEPS:
        # 同时保护预览、直接读取和跨批校正。不能仅看软件发布号。
        expected = {"report": "report.md"}
        if step == "07B":
            expected.update(CONSENSUS_FILES)
        elif step == "07H":
            expected.update(ROBUSTNESS_FILES)
        elif step == "07I":
            expected.update(DELIVERY_FILES)
        for name, filename in expected.items():
            row = rows.get(name)
            path = required_file(folder, filename)
            if (not row or row["Path"] != path.relative_to(folder.parents[2]).as_posix()
                    or row["Bytes"] != str(path.stat().st_size)
                    or (name=="report" or path.stat().st_size<=8_000_000) and row["Content_ID"] != content(path)):
                raise ValueError(f"{step} 交接缺少或不匹配 {filename}")
        check_fusion(step, embedded(folder / "report.md"))
    return rows


def receive(root,folder,owner,*,verified=None):
    """核对此次指定的交接表及其登记内容。使用者须明确指定版本，不自动找最新版。"""
    rows=manifest(folder,owner)
    result={}
    for name in rows:
        item=rows[name]
        path=registered_file(root,item["Path"])
        if str(path.stat().st_size)!=item["Bytes"] or content(path)!=item["Content_ID"]:
            raise ValueError(f"交接内容已改变 {path}")
        if verified is not None:
            verified[path]=item["Content_ID"]
        result[name]=path
    return result
