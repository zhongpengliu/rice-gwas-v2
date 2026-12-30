"""07D–G 交接。区间和窗口只在性状内唯一，校正键同时包含三个编号。"""
import csv
import gzip

REGION=("Trait_ID","Region_ID")
WINDOW=(*REGION,"Window_ID")
GENE=(*REGION,"Gene_ID")


def key(row,fields=GENE):
    values=tuple(row[k] for k in fields)
    if not all(values):
        raise ValueError("空的交接编号 "+str(values))
    return values


def index(rows,fields=GENE):
    result={}
    for row in rows:
        item=key(row,fields)
        if item in result:
            raise ValueError("重复的交接编号 "+str(item))
        result[item]=row
    return result


def read_gz(path):
    with gzip.open(path,"rt",encoding="utf8",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t",strict=True)
        if not reader.fieldnames or len(set(reader.fieldnames))!=len(reader.fieldnames):
            raise ValueError("无效压缩表头 "+str(path))
        for r in reader:
            if None in r or None in r.values():
                raise ValueError(f"压缩表缺列 {path} {reader.line_num}")
            yield r


def write_rows(path,fields,rows):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"xt",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        for row in rows:
            if row.keys()!=set(fields):
                raise ValueError(f"结果列不完整 {path} {row.keys()^set(fields)}")
            writer.writerow(row)
