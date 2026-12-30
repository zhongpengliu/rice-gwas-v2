"""小型模拟 07I 的独立只读验收。参数：项目配置、本地模拟根目录、首次提交前的预览日志。
需要 PyYAML、openpyxl、Pillow、pypdf。主键和计数精确比较，Excel 数值相对误差至多 2e-14。
"""
from collections import Counter,defaultdict
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote
from zipfile import ZipFile
import csv
import gzip
import hashlib
import json
import math
import shlex
import sys

from openpyxl import load_workbook
from PIL import Image
from pypdf import PdfReader
import yaml

FORMAL=set("06B 06D 06K 06L 06M 06H 06I".split())
STATES="SHARED UNIQUE_CONFIRMED PANEL_LIMITED QC_LIMITED MODEL_UNAVAILABLE MIXED_LIMITATION".split()
REGION=("Trait_ID","Region_ID")
GENE=(*REGION,"Gene_ID")
HIT=("Trait_ID","Step","Variant_ID")


def read(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as f:
        rows=csv.DictReader(f,delimiter="\t",strict=True)
        assert rows.fieldnames and len(set(rows.fieldnames))==len(rows.fieldnames)
        return list(rows)


def keyed(rows,fields):
    result={tuple(r[k] for k in fields):r for r in rows}
    assert len(result)==len(rows),fields
    return result


def embedded(folder):
    parts=(folder/"report.md").read_text().split("\n~~~yaml\n")
    assert len(parts)==2
    return yaml.safe_load(parts[1].split("\n~~~")[0])


def files(root,folder):
    rows=read(folder/"inputs.tsv")
    assert rows and len({r["Release"] for r in rows})==1
    result={}
    for r in rows:
        path=root/r["Path"]
        assert r["Step"]+"_"+r["Run"]==folder.name and r["Owner"]==folder.parent.name
        assert path.resolve().is_relative_to(root) and path.stat().st_size==int(r["Bytes"])
        assert hashlib.sha256(path.read_bytes()).hexdigest()==r["Content_ID"] and r["Name"] not in result,path
        result[r["Name"]]=path
    return result


def sheets(path):
    with ZipFile(path) as z:
        assert z.testzip() is None
    source=load_workbook(path,read_only=True,data_only=False)
    result={}
    try:
        assert source.sheetnames[0]=="Overview"
        for sheet in source:
            data=iter(sheet.rows)
            header=[c.value for c in next(data)]
            assert len(set(header))==len(header)
            rows=[]
            for row in data:
                assert all(c.data_type not in ("f","e") for c in row)
                rows.append(dict(zip(header,[c.value for c in row],strict=True)))
            result[sheet.title]=rows
    finally:
        source.close()
    overview=result.pop("Overview")
    info={r["Field"]:r["Value"] for r in overview}
    assert len(info)==len(overview)
    return info,result


def equal(actual,expected):
    if isinstance(actual,(int,float)):
        return math.isclose(float(expected),actual,rel_tol=2e-14,abs_tol=0)
    return actual==expected or (expected=="" and actual is None)


def match(tab,source,keys):
    a=keyed(tab,keys)
    b=keyed(source,keys)
    assert a.keys()==b.keys(),(keys,set(a)^set(b))
    for k,row in b.items():
        for field,v in row.items():
            assert equal(a[k][field],v),(k,field,a[k][field],v)


def check_bh(rows,group,column):
    """独立按当前模拟源表的原始 P 和实际入选行验证 q，不参与任何生产计算。"""
    buckets=defaultdict(list)
    for r in rows:
        buckets[r[group] if group else "plan"].append(r)
    for batch in buckets.values():
        n=batch[0]["M_"+column]
        valid=sorted((r for r in batch if r["QK_Net_Contrast_P"]!="NA"),key=lambda r:float(r["QK_Net_Contrast_P"]))
        assert all(r["M_"+column]==n for r in batch)
        assert all((r["BH_"+column]=="NA")==(n=="NA" or r["QK_Net_Contrast_P"]=="NA") for r in batch)
        if n=="NA":
            continue
        assert int(n)==(len(valid) if column=="Trait" else len(batch))
        for i,r in enumerate(valid):
            expected=min([1.]+[float(s["QK_Net_Contrast_P"])*int(n)/(j+1) for j,s in enumerate(valid) if j>=i])
            assert math.isclose(float(r["BH_"+column]),expected,rel_tol=2e-14,abs_tol=0)


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids=set()
        self.links=set()
        self.labels=[]
        self.rows=Counter()
        self.current=None

    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if "id" in a:
            assert a["id"] not in self.ids
            self.ids.add(a["id"])
        if tag=="option" and a["value"]:
            self.labels.append(a["value"])
        if tag=="table":
            self.current=a["id"]
        if tag=="tr" and "data-traits" in a:
            self.rows[self.current]+=1
        for k in ("src","href"):
            if k in a:
                self.links.add(unquote(a[k]))


def visuals(folder,refs,info,traits,options,book):
    page=Page()
    for name in ("index.html","report.md","Methods_CN_EN.md"):
        content=(folder/name).read_text()
        for item in ("v1.3.1",info["Delivery_Scope"]+" "+info["Delivery_Coverage"],"07G 校正覆盖 "+info["Correction_Coverage"],
                     "M_Planned = "+info["M_Planned"],info["Batch_ID"],"supplementary_hits.tsv",*traits):
            assert item in content,(name,item)
        if name=="index.html":
            page.feed(content)
            page.close()
    assert set(page.labels)==traits and len(page.labels)==len(traits)
    counts={"traits":"Traits","regions":"Regions","omissions":"Leave_One_Out","robust":"Robustness",
            "primary":"Primary_Hits","unmapped":"Primary_No_Window","genes":"Candidates","checks":"Score_Audit",
            "bpea":"BPEA","single":"Single_Only","leads":"Lead_Audit","coverage":"Comparison_Coverage",
            "explore":"BLUPmrMLM_Hits","unique":"Unique_Confirmed","limited":"Panel_Limited_Full","interaction":"Interactions"}
    for name,tab in counts.items():
        assert "tab-"+name in page.ids and page.rows["tab-"+name]==len(book[tab]),name
    assert page.rows["tab-models"]==len(book["GWAS"])+len(book["Exploratory"])
    assert "supplementary_hits.tsv" in page.links
    for link in page.links:
        if link.startswith("#"):
            assert link[1:] in page.ids
        else:
            assert folder/link in refs.values() and (folder/link).is_file(),link
    images={folder/link for link in page.links if link.startswith("figures/")}
    assert images=={p for k,p in refs.items() if k.startswith("figure_")}
    assert images=={p for p in (folder/"figures").rglob("*") if p.is_file()}
    stems={p.with_suffix("") for p in images}
    assert stems and images=={p.with_suffix("."+ext) for p in stems for ext in options["formats"]}
    for file in images:
        if file.suffix==".png":
            with Image.open(file) as im:
                assert abs(im.info["dpi"][0]-options["dpi"])<.1 and min(im.size)>360
                im.verify()
        else:
            reader=PdfReader(file)
            assert len(reader.pages)==1
            footer=" ".join(reader.pages[0].extract_text().split())
            for expected in ("SIMULATION",info["Delivery_Scope"]+" "+info["Delivery_Coverage"],
                             "Batch "+info["Batch_ID"],"07G "+info["Correction_Coverage"],info["Fusion_Rule"]):
                assert expected in footer,(file,expected,footer[-165:])
    return len(stems)


def verify(config,copy=None,preview=None):
    cfg=yaml.safe_load(Path(config).read_text())
    root=Path(copy or cfg["data_root"]).resolve()
    if not __debug__ or not cfg["post_gwas"]["delivery"]["simulation"] or not (root/"truth.npy").is_file():
        raise ValueError("只允许带真值的模拟项目，且不可关闭断言")
    study=root/"studies"/cfg["study"]
    def folder(step):
        return study/(step+"_"+cfg["runs"].get(step,cfg["run"]))
    d=folder("07I")
    refs=files(root,d)
    settings=embedded(d)
    assert settings["Fusion_Rule"]=="v1.3.1" and settings["simulation"] is True
    assert {p for p in d.rglob("*") if p.is_file()}=={p for p in refs.values() if d in p.parents}|{d/"inputs.tsv"}
    if preview:
        line,=[r for r in Path(preview).read_text().splitlines() if "07I_delivery.py " in r]
        args=shlex.split(line)
        assert json.loads(args[args.index("--settings")+1])==settings
        links=json.loads(args[args.index("--sources")+1])
        assert links=={k:str(Path(cfg["data_root"])/p.relative_to(root)) for k,p in refs.items() if p.name=="inputs.tsv"}
        assert args[args.index("--reserved")-2:args.index("--reserved")]==[study.name,cfg["runs"]["07I"]]
    for s in "BCDEFGH":
        assert embedded(folder("07"+s))["Fusion_Rule"]=="v1.3.1"
    b,h,g=folder("07B"),folder("07H"),folder("07G")
    assert refs["consensus_table"]==b/"inputs.tsv" and refs["robustness_table"]==h/"inputs.tsv"
    assert files(root,h)["consensus_table"]==refs["consensus_table"]
    assert refs["correction_table"]==g/"inputs.tsv"
    assert refs["supplementary"].read_bytes()==(b/"supplementary_hits.tsv").read_bytes()
    info,book=sheets(refs["integrated"])
    info2,supp=sheets(refs["supplement"])
    assert info==info2 and len(supp)==6
    assert info["Fusion_Rule"]=="v1.3.1" and info["Data_Use"]=="SIMULATION"
    for s in ("06A","07B","07E","07F","07G","07H"):
        assert info["Source_"+s]==folder(s).name[4:]
    plan=read(folder("06A")/"plan.tsv")
    traits={r["Trait_ID"] for r in plan if r["Use"]=="RUN"}
    family={r["Trait_ID"] for r in plan if r["Role"]==embedded(folder("06A"))["role"]}
    assert {r["Trait_ID"] for r in book["Traits"]}==traits==set(info["Traits"].split(", "))
    assert len(traits)==len(book["Traits"])
    assert info["Delivery_Scope"]==("FULL_STUDY_PLAN" if traits==family else "BATCH_SUBSET")
    coverage=read(g/"trait_coverage.tsv")
    corrected=read(g/"candidates_corrected.tsv")
    covered={r["Trait_ID"] for r in coverage if r["Status"] in ("ZERO_CANDIDATES","COVERED")}
    assert {r["Trait_ID"] for r in coverage}==family
    assert info["Delivery_Coverage"]==f"{len(traits)}/{len(family)}"
    assert info["Correction_Coverage"]==f"{len(covered)}/{len(family)}"
    assert info["M_Planned"]==(str(len(corrected)) if covered==family else "NA")
    for field,column in (("Trait_ID","Trait"),("Batch_ID","Batch"),(None,"Planned")):
        check_bh(corrected,field,column)
    candidates=[r for r in corrected if r["Trait_ID"] in traits]
    assert all(r["Batch_ID"]==info["Batch_ID"] for r in candidates)
    assert int(info["M_Batch"])==len(candidates)==int(info["Candidates"])
    match(book["Candidates"],candidates,GENE)
    match(supp["Table_S3_Candidates"],candidates,GENE)
    assert book["Candidates"]==supp["Table_S3_Candidates"]
    assert book["Traits"]==supp["Table_S1_Traits_QC"]
    assert book["Top20"]==supp["Table_S6_Top20"]
    assert book["Shared_Directions"]==supp["Table_S4_Shared_Directions"]
    assert book["Differentiation"]==supp["Table_S5_Differentiation"]
    assert all(r["Trait_A"] in traits and r["Trait_B"] in traits for r in book["Shared_Directions"])
    assert all(r["Trait_ID"] in traits for r in book["Differentiation"])
    known=[r for r in read(folder("07E")/"all_genes.tsv.gz") if r["Known_Gene_Overlap"]=="YES"]
    match(supp["Table_S2_Known_Genes"],known,GENE)
    for r in book["Traits"]:
        t=r["Trait_ID"]
        assert r["Candidates"]==sum(x["Trait_ID"]==t for x in candidates)
        if r["Direction"]=="unknown":
            assert not any(x["Trait_ID"]==t for x in book["Top20"])
    assert len(book["GWAS"])==7*len(traits)
    assert all({r["Step"] for r in book["GWAS"] if r["Trait_ID"]==t}==FORMAL for t in traits)
    assert Counter((r["Trait_ID"],r["Step"]) for r in book["Exploratory"])==Counter((t,"06N") for t in traits)
    regions=read(b/"regions.tsv")
    wins=read(b/"windows.tsv")
    assert int(info["LD_Clusters"])==len({(r["Trait_ID"],r["SameChr_LD_Cluster"]) for r in regions})
    assert int(info["Windows"])==len(wins)
    assert len(book["Single_Only"])==sum(r["Tier_Reason"]=="STRICT_SINGLE_ONLY" for r in regions)
    leaves=read(h/"leave_one_model_out.tsv")
    assert len(leaves)==7*len(regions)
    assert int(info["LOO_Tested"])==sum(r["Changed"] in ("0","1") for r in leaves)
    assert int(info["LOO_Changed"])==sum(r["Changed"]=="1" for r in leaves)
    for tab,rows,keys in [("Regions",regions,REGION),("Windows",wins,(*REGION,"Window_ID")),
                          ("LD_Clusters",read(b/"ld_clusters.tsv"),REGION),
                          ("Robustness",read(h/"tier_robustness.tsv"),REGION),
                          ("Leave_One_Out",leaves,(*REGION,"Model"))]:
        match(book[tab],rows,keys)
    gemma=read(folder("06C")/"hits.tsv")
    assert {x["Trait_ID"] for x in gemma}<=traits
    expected=keyed(gemma,("Trait_ID","Variant_ID"))
    actual=keyed(book["Primary_Hits"],("Trait_ID","Variant_ID"))
    assert expected.keys()==actual.keys() and len(expected)==int(info["Primary_Hits"])
    for k,r in expected.items():
        assert all(equal(actual[k][c],r[c]) for c in ("REF","ALT","N","P","Beta","Scope"))
    assert len(book["Primary_No_Window"])==sum(r["Window_ID"]=="NA" for r in actual.values())
    multi=read(b/"supplementary_hits.tsv")
    match(book["Supplementary_Hits"],multi,HIT)
    match(book["BLUPmrMLM_Hits"],[r for r in multi if r["Step"]=="06N"],HIT)
    match(book["Unique_Confirmed"],[r for r in multi if r["Unique_Hit"]=="1"],HIT)
    match(book["Panel_Limited_Full"],[r for r in multi if r["Comparison_Status"]=="PANEL_LIMITED" and r["Pass_P_Full"]=="1"],HIT)
    assert len(multi)==int(info["Supplementary_Rows"])
    counts=Counter((r["Trait_ID"],r["Step"],r["Comparison_Status"]) for r in multi)
    assert len(book["Comparison_Coverage"])==len(traits)*4
    for row in book["Comparison_Coverage"]:
        t,s=row["Trait_ID"],row["Step"]
        for name in STATES:
            assert row[name]==(counts[t,s,name] if row["Status"]=="OK" else "NA")
    for s in ("06H","06I","06M","06N"):
        original=read(folder(s)/"hits.tsv")
        if s=="06M":
            limits={r["Trait_ID"]:float(r["Trait_Threshold"]) for r in plan}
            original=[r for r in original if float(r["P"])<limits[r["Trait_ID"]]]
        assert {(r["Trait_ID"],r["Variant_ID"]) for r in original}=={
            (r["Trait_ID"],r["Variant_ID"]) for r in multi if r["Step"]==s}
    figures=visuals(d,refs,info,traits,settings["figures"],book)
    print("PASS",study.name,d.name,info["Delivery_Scope"],info["Delivery_Coverage"],"07G",info["Correction_Coverage"],
          "M_b",info["M_Batch"],"M_plan",info["M_Planned"],"regions",len(regions),"LOO",len(leaves),
          "GEMMA",len(gemma),"multi",len(multi),"figures",figures,"sheets",len(book)+1,len(supp)+1)


if __name__=="__main__":
    verify(*sys.argv[1:])
