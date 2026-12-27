"""二倍体自交作物的起始参数。先判断输入批次是否适用，再在新副本调整。"""
from pathlib import Path
import pysam
from .tools import tool
from .settings import load_yaml,check_fields,integer,positive,fraction,maf


def k_values(x):
    return type(x) is list and bool(x) and all(positive(k) and k >= 2 for k in x) and x == sorted(set(x))


prune = dict(window=positive, step=positive, r2=fraction)
SCHEMA = {
        "calls": dict(min_dp=integer, min_gq=integer, missing_quality=lambda x: x == "keep_and_report",
                      half_missing_gt=lambda x: x == "mask"),
        "core": dict(max_missing=fraction, min_maf=maf),
        "sample_review": dict(note_missing_above=fraction, hold_missing_above=fraction,
                              hold_het_above=fraction, review_low_background_het_above=fraction,
                              min_pair_calls=positive, min_pair_fraction=fraction, pair_min_concordance=fraction, priority_min_concordance=fraction),
        "sites": dict(max_missing=fraction, max_group_missing=fraction, min_maf=maf,
                      min_smaller_homozygote_count=positive, max_het=fraction,
                      low_frequency_min_maf=maf, low_frequency_min_mac=positive),
        "population": dict(seed=positive, pca_compute=positive, pca_use=positive, k_values=k_values,
                           min_ancestry=fraction, ld_max_kb=positive, sparse_max_snps=positive),
        "pruning": dict(core=prune, sparse=prune, dense=prune, meff=prune),
    }


def parameters(path):
    cfg=load_yaml(path)
    check_fields(cfg,SCHEMA,"genotype")
    group,site,s=cfg["population"],cfg["sites"],cfg["sample_review"]
    if (s["note_missing_above"]>s["hold_missing_above"] or s["pair_min_concordance"]>s["priority_min_concordance"]
            or s["review_low_background_het_above"]>s["hold_het_above"]
            or group["pca_use"]>group["pca_compute"] or site["low_frequency_min_maf"]>=site["min_maf"]
            or any(r["step"]>r["window"] for r in cfg["pruning"].values())):
        raise ValueError("遗传参数前后矛盾，请核对配置")
    return cfg


def evidence(files,ids):
    """按实际有 SNP 的序列读回屏蔽后的分型。"""
    from .files import records
    import numpy as np
    for chrom in records(files["calls"]):
        if not int(chrom["snps"]):
            continue
        key="chr"+chrom["Chrom_ID"]
        with pysam.VariantFile(str(files[key]),index_filename=str(files[key+"_index"])) as src:
            if list(src.header.samples)!=ids:
                raise ValueError("BCF 样本或顺序变化")
            n=0
            for row in src:
                x=np.fromiter((-1 if gt[0] is None else gt[0]+gt[1]
                               for gt in (s["GT"] for s in row.samples.values())),dtype=np.int8,count=len(ids))
                n+=1
                yield row,x
            if n!=int(chrom["snps"]):
                raise ValueError(f"{key} BCF 位点数变化")


def variant_header(chroms,ids,with_quality):
    header=pysam.VariantHeader()
    for x in chroms:
        header.contigs.add(x["Chrom_ID"],length=int(x["Length"]))
    header.formats.add("GT",1,"String","Genotype")
    if with_quality:
        header.formats.add("DP",1,"Integer","Read depth")
        header.formats.add("GQ",1,"Integer","Genotype quality")
    for name in ids:
        header.add_sample(name)
    return header


def index_closed(file,probes,ids):
    tool("genotype",["bcftools","index","-c",file],file.parent,file.name+".index.log")
    with pysam.VariantFile(str(file),index_filename=str(file)+".csi") as f:
        if list(f.header.samples)!=ids:
            raise ValueError("建索引后样本顺序变化")
        for key,value in probes.items():
            chrom,pos=key
            if not any(str(r)==value for r in f.fetch(chrom,pos-1,pos)):
                raise ValueError(f"按 CSI 回读记录不同 {chrom}:{pos}")
