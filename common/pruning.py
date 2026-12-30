"""05A、05F–H 共用的剪枝名单与 BED 逐格核验。"""
from collections import Counter
from .population import fam_ids


def marker_ids(path):
    result = set()
    with path.open() as f:
        for line in f:
            name = line.strip()
            if not name or name in result:
                raise ValueError(f"剪枝名单空值或重复 {name}")
            result.add(name)
    return result


def check_subset(source, prefix, keep, drop, ids, chroms):
    """按 03E 的原始位点顺序核对等位基因与 BED 全部分型。末字节只比较有效的两位编码。"""
    if fam_ids(prefix.with_suffix(".fam"))!=ids:
        raise ValueError("剪枝改变了样本或顺序")
    if not keep or not keep.isdisjoint(drop):
        raise ValueError("剪枝名单冲突或无可用 SNP")
    retained,removed = Counter(),Counter()
    width = (len(ids)+3)//4
    mask = (1 << (2*(len(ids)%4 or 4)))-1
    with source.with_suffix(".bim").open() as orig, prefix.with_suffix(".bim").open() as subset, \
            source.with_suffix(".bed").open("rb") as bed, prefix.with_suffix(".bed").open("rb") as sub:
        if bed.read(3)!=b"\x6c\x1b\x01" or sub.read(3)!=b"\x6c\x1b\x01":
            raise ValueError("BED 文件头错误")
        for line in orig:
            fields = line.split()
            if len(fields)!=6 or fields[0] not in chroms:
                raise ValueError("BIM 列数或染色体错误")
            chrom,name = fields[:2]
            before = bed.read(width)
            if len(before)!=width:
                raise ValueError("原始 BED 截断")
            if name in drop:
                drop.remove(name)
                removed[chrom]+=1
                continue
            if name not in keep or next(subset,"").split()!=fields:
                raise ValueError(f"剪枝丢失位点或改变 BIM {name}")
            keep.remove(name)
            retained[chrom]+=1
            after = sub.read(width)
            if len(after)!=width or before[:-1]!=after[:-1] or (before[-1]^after[-1])&mask:
                raise ValueError(f"剪枝改变分型或缺失状态 {name}")
        if keep or drop or next(subset,"") or bed.read(1) or sub.read(1):
            raise ValueError("BED、BIM 与剪枝名单数量不一致")
    rows = []
    for c,r in chroms.items():
        m = int(r["SNPs"])
        if retained[c]+removed[c]!=m:
            raise ValueError(f"染色体 {c} 位点数不一致")
        rows.append([c,r["Name"],m,retained[c],removed[c]])
    return rows
