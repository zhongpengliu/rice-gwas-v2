"""独立对照 07A。仅接收模拟目录、研究及已完成批次。全基因组一次调用，SciPy 另算 BH。"""
import argparse
import csv
import gzip
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import false_discovery_control

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import records, unique, receive
from common.population import run_tool


def verify(root,study,run):
    if not (root/"truth.npy").is_file():
        raise ValueError("只接受模拟数据")
    a = receive(root,root/"studies"/study/("07A_"+run),study)
    main = receive(root,a["scan_table"].parent,study)
    design = receive(root,a["design_table"].parent,study)
    ann = receive(root,a["annotation_table"].parent,a["annotation_table"].parent.parent.name)
    limits = {r["Chrom_ID"]:int(r["Length"]) for r in records(design["chromosomes"])}
    loc = unique(records(a["gene_loc"]),"Gene_ID")
    plans = unique(records(design["plan"]),"Trait_ID")
    for g in records(ann["annotations"]):
        row = loc[g["Gene_ID"]]
        up,down = (2000,1000) if g["Strand"]=="+" else (1000,2000)
        assert int(row["Window_Start"])==max(1,int(g["Start"])-up)
        assert int(row["Window_End"])==min(limits[g["Chrom_ID"]],int(g["End"])+down)
    with gzip.open(a["genes"],"rt") as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    for r in records(a["summary"]):
        trait,n = r["Trait_ID"],int(r["N"])
        got = unique((s for s in rows if s["Trait_ID"]==trait),"Gene_ID")
        assert n==int(plans[trait]["N"]) and set(got)==set(loc)
        if r["Status"]!="OK":
            assert all(s["P"]=="NA" and s["BH_Trait"]=="NA" for s in got.values())
            continue
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            with (work/"loc").open("x") as stream:
                for i,g in enumerate(loc.values()):
                    print(i+1,g["CHR"],g["Window_Start"],g["Window_End"],g["Strand"],file=stream)
            with gzip.open(main["stats_"+trait],"rt") as f,(work/"snp").open("x") as out,(work/"prob").open("x") as p:
                print("SNP P",file=p)
                for row in csv.DictReader(f,delimiter="\t"):
                    if row["Status"]=="OK":
                        print(row["Marker"],row["Chrom_ID"],row["Position"],file=out)
                        print(row["Marker"],row["P"],file=p)
            run_tool("gwas",["magma","--annotate","nonhuman","window=0,0","--snp-loc","snp","--gene-loc","loc","--out","ann"],work,work/"a.log")
            run_tool("gwas",["magma","--bfile",design["bed"].with_suffix(""),"--gene-annot","ann.genes.annot",
                             "--pval","prob",f"N={n}","--out","all"],work,work/"b.log")
            lines = [s.split() for s in (work/"all.genes.out").read_text().splitlines() if s and not s.startswith("#")]
            raw = [dict(zip(lines[0],line,strict=True)) for line in lines[1:]]
        assert len(raw)==int(r["BH_N"])==int(r["Tested"])>0
        q = false_discovery_control([float(s["P"]) for s in raw],method="bh")
        names = list(loc)
        seen = set()
        for rec,adjusted in zip(raw,q,strict=True):
            gid = names[int(rec["GENE"])-1]
            assert gid not in seen
            seen.add(gid)
            row = got[gid]
            assert int(rec["N"])==n and row["SNPs"]==rec["NSNPS"] and row["Status"]=="OK"
            assert math.isclose(float(row["P"]),float(rec["P"]),rel_tol=1.e-10)
            assert math.isclose(float(row["BH_Trait"]),adjusted,rel_tol=1.e-10)
        assert all(g in seen or got[g]["Status"]=="NO_MARKERS" for g in got)
        print("PASS MAGMA genome-wide, BH",trait,n,len(seen))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("study")
    p.add_argument("run")
    args = p.parse_args()
    verify(args.root,args.study,args.run)
