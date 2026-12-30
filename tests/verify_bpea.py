"""只读核验模拟 06P。传入一个或多个 06P 输出目录，自动追溯各自的 02E、03E 和模型。"""
from pathlib import Path
from urllib.parse import unquote
import csv
import gzip
import sys

import numpy as np
import yaml


def rows(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        return list(csv.DictReader(f,delimiter="\t"))


def links(folder):
    return {r["Name"]:folder.parents[2]/r["Path"] for r in rows(folder/"inputs.tsv")}


def verify(folder):
    raw = np.load(folder.parents[2]/"truth.npy")
    m,n = raw.shape
    inputs = links(folder)
    cfg = yaml.safe_load((folder/"report.md").read_text().split("\n~~~yaml\n")[1].split("\n~~~")[0])
    step,key,other = (("06K","mlm_table","scan_table") if cfg["source_model"]=="rmvp_mlm"
                      else ("06B","scan_table","mlm_table"))
    assert other not in inputs and inputs[key].parent.name.startswith(step+"_")
    source = links(inputs[key].parent)
    assert source["design_table"]==inputs["design_table"]
    design = links(inputs["design_table"].parent)
    assert inputs["export_table"]==design["export_table"]
    annotation = links(inputs["annotation_table"].parent)
    panel = links(design["panel_table"].parent)
    assert annotation["reference_table"]==panel["reference_table"]
    chroms = {r["Chrom_ID"]:r for r in rows(panel["chromosomes"]) if r["Chrom_ID"]}
    genes = rows(annotation["annotations"])
    bim = [line.split() for line in design["bim"].read_text().splitlines()]
    index = {b[1]:i for i,b in enumerate(bim)}
    assert len(index)==m
    summaries = rows(inputs["summary"])
    intervals = rows(inputs["intervals"])
    assert [s["Trait_ID"] for s in summaries]==[s["Trait_ID"] for s in rows(source["summary"])]
    assert sum(int(s["Intervals"]) for s in summaries if s["Intervals"]!="NA")==len(intervals)
    for s in summaries:
        trait = s["Trait_ID"]
        out = {r["QTL_ID"]:r for r in intervals if r["Trait_ID"]==trait}
        assert s["Source_Step"]==step and s["Source_Model"]==cfg["source_model"]
        if s["Source_Status"]!="OK":
            assert s["Status"]=="SOURCE_UNAVAILABLE" and s["Intervals"]=="NA" and not out
            continue
        native = rows(inputs["intervals_"+trait])
        members = rows(inputs["members_"+trait])
        overlaps = rows(inputs["genes_"+trait])
        assert int(s["Panel_N"])==n and int(s["SNPs"])==m and int(s["Intervals"])==len(out)==len(native)
        assert int(s["Members"])==len(members) and int(s["Gene_Overlaps"])==len(overlaps)
        p = {r["Variant_ID"]:float(r["P"]) for r in rows(source["stats_"+trait]) if r["Status"]=="OK"}
        seeds = {marker for marker,prob in p.items() if prob<=cfg["p1"]}
        assert int(s["Valid"])==len(p) and int(s["P_Le_P1"])==len(seeds)
        assert s["Status"]==("OK" if out else "NO_INTERVALS")
        if not seeds:
            assert not out and not members and not overlaps
        expected = []
        for item in native:
            qid = item["qtl_id"]
            r = out[qid]
            c,a,b = r["CHR"],int(r["START"]),int(r["END"])
            lead = r["Representative"]
            assert r["VCF_Chrom"]==chroms[c]["VCF_Chrom"] and 1<=a<=b<=int(chroms[c]["Length"])
            assert int(r["Length_bp"])==b-a+1
            assert (c,a,b,lead)==(item["chrom"],int(item["start"]),int(item["end"]),item["representative"])
            assert lead in seeds and np.isclose(float(r["Representative_P"]),p[lead],rtol=1e-8,atol=0)
            included = [z for z in members if z["qtl_id"]==qid]
            assert int(r["Members"])==len(included) and lead in {z["marker_id"] for z in included}
            for z in included:
                i = index[z["marker_id"]]
                assert i==int(z["variant_index"]) and bim[i][0]==c and a<=int(bim[i][3])==int(z["pos"])<=b
                assert np.isclose(float(z["pvalue"]),p[z["marker_id"]],rtol=1e-8,atol=0)
                ref = index[z["ld_reference"]]
                ok = (raw[i]>=0)&(raw[ref]>=0)
                r2 = np.corrcoef(raw[i,ok],raw[ref,ok])[0,1]**2
                assert ok.sum()==int(z["n_obs"]) and np.isclose(r2,float(z["r2_to_reference"]),rtol=1e-6),z
            for gene in genes:
                if gene["Chrom_ID"]==c:
                    overlap = min(b,int(gene["End"]))-max(a,int(gene["Start"]))+1
                    if overlap>0:
                        expected.append((qid,c,gene["Gene_ID"],overlap))
        observed = [(r["qtl_id"],r["chrom"],unquote(r["gene_id"]),int(r["overlap_bp"])) for r in overlaps]
        assert sorted(expected)==sorted(observed)
        print(f"PASS 06P {step} {trait} N={n} P1_seeds={len(seeds)} intervals={len(out)} "
              f"members_LD_checked={len(members)} gene_overlaps={len(expected)}")


if __name__=="__main__":
    if len(sys.argv)<2:
        raise SystemExit("请指定模拟的 06P 结果目录")
    for arg in sys.argv[1:]:
        verify(Path(arg).resolve())
