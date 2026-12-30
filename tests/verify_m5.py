"""从已验收的模拟 VCF、07B、07G 独立对账 07H 与 07I。不调用这两步的业务函数。"""
from collections import defaultdict,Counter
from itertools import combinations
from math import isclose,ceil
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.sax.saxutils import escape
import os
from html.parser import HTMLParser
from urllib.parse import unquote
import csv
import gzip
import hashlib
import subprocess
import sys

import numpy as np
from openpyxl import load_workbook
from PIL import Image
import pysam
import yaml

A={"06B","06D","06K","06L"}
B={"06H","06I","06M","06N"}
NA="NA"


def read(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def rid(r):
    return r["Trait_ID"],r["Region_ID"]


def gid(r):
    return (*rid(r),r["Gene_ID"])


def settings(folder):
    return yaml.safe_load((folder/"report.md").read_text().split("~~~yaml\n")[1].split("~~~")[0])


def manifest(folder,root):
    refs=read(folder/"inputs.tsv")
    assert refs and len({r["Name"] for r in refs})==len(refs)
    for r in refs:
        path=root/r["Path"]
        assert path.stat().st_size==int(r["Bytes"]) and path.is_relative_to(root)
        with path.open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest()==r["Content_ID"],path
    return {r["Name"]:root/r["Path"] for r in refs}


def load_panel(source,design):
    samples=read(design/"phenotypes.tsv")
    ids=[r["Sample_ID"] for r in samples]
    calls={}
    with pysam.VariantFile(str(source/"panel.vcf.gz")) as vcf:
        assert list(vcf.header.samples)==ids and len(set(ids))==len(ids)
        for r in vcf:
            assert r.id not in calls and r.id.split(":")[1:]==[str(r.pos),r.ref,*r.alts]
            gt=[r.samples[i]["GT"] for i in ids]
            calls[r.id]=np.array([sum(x) if None not in x else np.nan for x in gt])
    return calls,samples


def check(value,expected):
    if expected in (None,NA):
        assert value==NA,(value,expected)
    else:
        assert isclose(float(value),float(expected),rel_tol=2e-12,abs_tol=0),(value,expected)


def correlations(x,y,subset):
    valid=np.isfinite(x)&np.isfinite(y)&subset
    if valid.sum()<2 or min(np.ptp(x[valid]),np.ptp(y[valid]))==0:
        return int(valid.sum()),None
    val=float(np.corrcoef(x[valid],y[valid])[0,1])**2
    return int(valid.sum()),val


def grade(hits,linked,cutoff,bonf,eff,flag,omit=None):
    # 用原始 P、模型编号集合和相关系数独立重算两个层次的分级。
    remaining=[r for r in hits if r["Step"]!=omit]
    def counts(items):
        singles=[r for r in items if r["Step"] in A]
        return (len({r["Step"] for r in singles}),len({r["Step"] for r in singles if float(r["P"])<bonf}),
                len({r["Step"] for r in singles if float(r["P"])<eff}),len({r["Step"] for r in items}&B))
    def level(count):
        n,strict,relaxed,multi=count
        if (strict or relaxed>1) and (multi or strict>=3):
            return 1
        if strict or relaxed>1 or (n and multi) or multi>1:
            return 2
        return 3
    if flag=="REVIEW_MISSING_LD" or any(v is None for s,v in linked.items() if s!=omit):
        return "NOT_GRADED"
    rank=level(counts(remaining)) if flag=="PASS" else 3
    direct=[r for r in remaining if r["Model_Lead"]=="1" and linked[r["Step"]]>=cutoff]
    if rank==1 and level(counts(direct))!=1:
        rank=2
    return "Tier "+str(rank)


def audit_h(h,q,design,root,calls,samples):
    inputs=manifest(h,root)
    assert inputs["consensus_table"]==q/"inputs.tsv"
    meff=next(root/r["Path"] for r in read(q/"inputs.tsv") if r["Name"]=="meff_table")
    alpha=float(settings(design)["alpha"])
    eff=alpha/int(read(meff.parent/"meff.tsv")[0]["M_eff"])
    bonf=alpha/len(calls)
    regions=read(q/"regions.tsv")
    robust=read(h/"tier_robustness.tsv")
    leave=read(h/"leave_one_model_out.tsv")
    model_status={(r["Trait_ID"],r["Step"]):r["Status"] for r in read(q/"comparison.tsv") if r["Layer"]=="MODEL"}
    lookup={rid(r):r for r in robust}
    rows={(*rid(r),r["Model"]):r for r in leave}
    assert len(regions)==len(robust)==len(lookup)
    assert len(rows)==len(leave)==len(regions)*len(A|B)
    hits=defaultdict(list)
    for r in read(q/"hit_qc.tsv.gz"):
        if r["Region_ID"]!=NA:
            hits[rid(r)].append(r)
    assert hits.keys()==lookup.keys()
    checked=0
    for region in regions:
        k=rid(region)
        t=k[0]
        detail=lookup[k]
        for field in ("CHR","Start","End","Rep_SNP"):
            assert region[field]==detail[field]
        observed=np.array([r[t]!=NA for r in samples])
        assert int(detail["Observed_N"])==sum(observed)
        x=calls[region["Rep_SNP"]]
        base,strict=float(detail["Baseline_r2"]),float(detail["Strict_r2"])
        assert base==settings(q)["direct_r2"] and strict==settings(h)["strict_r2"]
        full,sub={},{}
        for r in hits[k]:
            if r["Model_Lead"]!="1":
                continue
            s=r["Step"]
            assert s not in full and s in A|B
            row=rows[*k,s]
            assert row["Lead"]==r["Variant_ID"]
            y=calls[r["Variant_ID"]]
            for mask,prefix,values in ((np.ones(len(x),bool),"Panel",full),(observed,"Observed",sub)):
                n,values[s]=correlations(x,y,mask)
                assert n==int(row[prefix+"_Paired_N"])
                check(row[prefix+"_r2"],values[s])
                checked+=1
            for column,value,cutoff in [("Linked",full[s],base),("Strict_Linked",full[s],strict),("Observed_Linked",sub[s],base)]:
                check(row[column],None if value is None else int(value>=cutoff))
        original=region["Evidence_Tier"]
        assert original==detail["Original_Tier"]==detail["Baseline_Tier"]
        def recompute(ld,cut,omit=None):
            return grade(hits[k],ld,cut,bonf,eff,region["QC_Flag"],omit)
        assert recompute(full,base)==original
        assert recompute(full,strict)==detail["Strict_Tier"]
        assert recompute(sub,base)==detail["Observed_Tier"]
        changes=set()
        n=0
        for s in A|B:
            row=rows[*k,s]
            assert model_status[t,s]==row["Model_Status"]
            if s not in full:
                assert row["Lead"]==NA and row["Panel_r2"]==NA
            if model_status[t,s]!="OK" or original=="NOT_GRADED":
                assert row["Changed"]==row["Without_Tier"]==NA
                continue
            n+=1
            new=recompute(full,base,s)
            if new!=original:
                changes.add(s)
            assert row["Without_Tier"]==new and int(row["Changed"])==(new!=original)
        assert int(detail["LOO_Tested"])==n
        check(detail["LOO_Changed"],len(changes) if n else None)
        assert changes==set(detail["Dependent_Models"].split(","))-{NA}
    return regions,robust,leave,checked


def sheets(path):
    book=load_workbook(path,read_only=True,data_only=False)
    tables={}
    try:
        for s in book:
            rows=iter(s.rows)
            head=[cell.value for cell in next(rows)]
            assert len(set(head))==len(head)
            data=[]
            for row in rows:
                assert not any(x.data_type in ("f","e") for x in row),s.title
                data.append(dict(zip(head,[x.value for x in row],strict=True)))
            tables[s.title]=data
    finally:
        book.close()
    cover={r["Field"]:r["Value"] for r in tables.pop("Overview")}
    return cover,tables


def verify_groups(frames,meta,selected,calls,ids,minimum):
    # 直接按 VCF 样本和参考元数据统计 ALT 个数，不借用 07I 的分组和频率函数。
    groups=defaultdict(list)
    for i,sid in enumerate(ids):
        tag=meta[sid]["Subspecies"]
        if tag and tag!=NA:
            groups[tag].append(i)
    expected={}
    for r in selected:
        x=calls[r["Rep_SNP"]]
        counts={}
        for g,ii in groups.items():
            gt=[int(x[j]) for j in ii if np.isfinite(x[j])]
            if len(gt)>=minimum:
                counts[g]=(len(gt),sum(gt)/(2*len(gt)))
        for a,b in combinations(sorted(counts),2):
            na,pa=counts[a]
            nb,pb=counts[b]
            p=(pa+pb)/2
            ht=2*p*(1-p)
            hs=pa*(1-pa)+pb*(1-pb)
            expected[(*rid(r),a,b)]=(na,pa,nb,pb,(ht-hs)/ht if ht else NA)
    assert len(expected)==len(frames["Differentiation"])
    for row in frames["Differentiation"]:
        key=(*rid(row),row["Group_A"],row["Group_B"])
        vals=expected.pop(key)
        for field,value in zip(["Called_A","Freq_A","Called_B","Freq_B","Wright_Fst"],vals):
            check(row[field],value)
        check(row["Delta_A_minus_B"],vals[1]-vals[3])
    assert not expected


def verify_score(data,plan,calls,samples,cfg):
    ids=[r["Sample_ID"] for r in samples]
    total=defaultdict(list)
    for r in data["Score_Audit"]:
        t=r["Trait_ID"]
        direction=plan[t]["Direction"]
        sign=-1 if direction=="low" else 1
        assert direction==r["Direction"]
        ranked=[p for p in data["Top20"] if p["Trait_ID"]==t]
        if direction=="unknown" or r["Status"]!="OK":
            assert not ranked
        if r["Status"]!="OK":
            continue
        markers=[p["Rep_SNP"] for p in data["Scored_Markers"] if p["Trait_ID"]==t and p["Status"]=="OK"]
        assert len(set(markers))==len(markers)==r["Loci"]
        y=np.array([float(x[t]) if x[t]!=NA else np.nan for x in samples])
        take=ceil(cfg["min_call_rate"]*len(markers))
        def values(indices,min_n):
            cols=[]
            for marker in markers:
                g=calls[marker]
                a,b=[[y[i] for i in indices if g[i]==v and np.isfinite(y[i])] for v in (0,2)]
                if min(len(a),len(b))<min_n:
                    z=np.full(len(ids),np.nan)
                elif sign*(np.mean(b)-np.mean(a))>=0:
                    z=g/2
                else:
                    z=1-g/2
                cols.append(z)
            mat=np.array(cols)
            seen=np.sum(np.isfinite(mat),axis=0)
            score=np.nansum(mat,axis=0)/np.where(seen>=take,seen,np.nan)*len(markers)
            return score,seen
        z,n=values(range(len(ids)),1)
        obs=sorted(np.flatnonzero(np.isfinite(z+y)),key=ids.__getitem__)
        assert len(obs)==r["N_Observed"] and r["Minimum_Called"]==take
        if direction!="unknown":
            wanted=sorted(obs,key=lambda j:(-round(float(z[j])),-int(n[j]),-sign*y[j],ids[j]))[:cfg["top_n"]]
            assert [ids[i] for i in wanted]==[p["Sample_ID"] for p in ranked]
            assert [p["Rank"] for p in ranked]==list(range(1,len(wanted)+1))
            for i in np.flatnonzero(np.isfinite(z)):
                total[ids[i]].append(round(float(z[i]))/len(markers))
        if r["CV5_Status"]!="OK":
            continue
        # 用最小二乘矩阵解独立复算固定位点后的五折预测。
        pred=np.full(len(ids),np.nan)
        for test in np.array_split(np.random.default_rng(int(r["Fold_Seed"])).permutation(obs),5):
            train=np.setdiff1d(obs,test)
            score,_=values(train,5)
            train=train[np.isfinite(score[train])]
            if len(train)>=20 and np.std(score[train])>0 and np.ptp(y[train])>0:
                slope,intercept=np.linalg.lstsq(np.column_stack([score[train],np.ones(len(train))]),y[train],rcond=None)[0]
                pred[test]=intercept+slope*score[test]
        valid=np.isfinite(pred)
        error=np.mean((pred[valid]-y[valid])**2)
        check(r["CV5_N_Evaluated"],valid.sum())
        check(r["CV5_RMSE"],error**.5)
        check(r["CV5_Signed_R2"],1-error/np.var(y[valid]))
    assert [s["Sample_ID"] for s in data["Breeding"]]==ids
    for r in data["Breeding"]:
        v=total[r["Sample_ID"]]
        assert len(v)==r["Composite_N_Traits"]
        check(r["Composite_Score"],np.mean(v) if v else NA)


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.paths=set()
        self.traits=[]
        self.targets=set()
        self.sections=set()

    def handle_starttag(self,tag,attrs):
        fields=dict(attrs)
        for k in ("href","src"):
            if k in fields:
                ref=unquote(fields[k])
                if ref.startswith("#"):
                    self.targets.add(ref[1:])
                else:
                    self.paths.add(ref)
        if "id" in fields:
            self.sections.add(fields["id"])
        if tag=="option" and fields.get("value"):
            self.traits.append(fields["value"])


def graphics(folder,info,tags,refs,options):
    html=(folder/"index.html").read_text()
    view=Links()
    view.feed(html)
    view.close()
    assert view.targets<=view.sections
    assert set(view.traits)==tags and len(view.traits)==len(tags)
    for file in ("index.html","Methods_CN_EN.md","report.md"):
        text=(folder/file).read_text()
        assert info["Delivery_Scope"]+" "+info["Delivery_Coverage"] in text
        assert "07G 校正覆盖 "+info["Correction_Coverage"] in text
        for field in ("Data_Use","Batch_ID","M_Planned"):
            assert info[field] in text,(folder,file,field)
        assert info["Mode"] in text
        assert all(t in text for t in tags)
    assert all((folder/name).is_file() and (folder/name) in refs.values() for name in view.paths)
    paths={folder/p for p in view.paths if p.startswith("figures/")}
    assert paths=={p for k,p in refs.items() if k.startswith("figure_")}
    assert paths=={p for p in (folder/"figures").rglob("*") if p.is_file()}
    stems={p.with_suffix("") for p in paths}
    assert all(p.with_suffix("."+fmt) in paths for p in stems for fmt in options["formats"])
    for p in paths:
        if p.suffix==".png":
            with Image.open(p) as image:
                assert abs(image.info["dpi"][0]-options["dpi"])<.1 and min(image.size)>360
                image.verify()
        if p.suffix==".pdf":
            text=subprocess.check_output(["pdftotext","-layout",p,"-"],encoding="utf-8")
            text=" ".join(text.split())
            for field in ("Data_Use","Delivery_Scope","Delivery_Coverage","Batch_ID","Correction_Coverage","Mode"):
                assert info[field] in text,(p,field,text[-240:])
            if p.name.startswith("evidence_"):
                assert "0-"+info["Mode"][0] in text
    return len(stems)


def verify(project):
    cfg=yaml.safe_load(project.read_text())
    root=project.parent
    assert (root/"truth.npy").is_file() and Path(cfg["data_root"])==root
    assert cfg["post_gwas"]["delivery"]["simulation"] is True
    study=root/"studies"/cfg["study"]
    def folder(step):
        return study/(step+"_"+cfg["runs"].get(step,cfg["run"]))
    design,q,h,g,i=[folder(s) for s in ("06A","07B","07H","07G","07I")]
    refs=manifest(i,root)
    assert refs["robustness_table"].parent==h and refs["correction_table"].parent==g
    calls,samples=load_panel(refs["export_table"].parent,design)
    regions,robust,leave,n_ld=audit_h(h,q,design,root,calls,samples)
    meta={r["Sample_ID"]:r for r in read(refs["match_table"].parent/"sample_map.tsv")}
    cfg_i=settings(i)
    info,book=sheets(i/"Integrated_Evidence.xlsx")
    info2,supp=sheets(i/"Supplementary_Tables_S1_to_S6.xlsx")
    assert info==info2 and len(supp)==6
    assert info["Data_Use"]=="SIMULATION" and len(calls)==int(info["SNPs"])
    assert all(info["Source_"+s]==folder(s).name[4:] for s in ("06A","07B","07E","07F","07G","07H"))
    plan={r["Trait_ID"]:r for r in read(design/"plan.tsv")}
    selected={t for t,r in plan.items() if r["Use"]=="RUN"}
    family={t for t,r in plan.items() if r["Role"]==settings(design)["role"]}
    assert selected=={r["Trait_ID"] for r in book["Traits"]}==set(info["Traits"].split(", "))
    assert len(book["Traits"])==len(selected)
    assert info["Delivery_Scope"]==("BATCH_SUBSET" if selected<family else "FULL_STUDY_PLAN")
    coverage=read(g/"trait_coverage.tsv")
    corrected=read(g/"candidates_corrected.tsv")
    covered={r["Trait_ID"] for r in coverage if r["Status"] in ("COVERED","ZERO_CANDIDATES")}
    assert {r["Trait_ID"] for r in coverage}==family
    assert {r["Batch_ID"] for r in coverage if r["Trait_ID"] in selected}=={info["Batch_ID"]}
    assert info["Delivery_Coverage"]==f"{len(selected)}/{len(family)}"
    assert info["Correction_Coverage"]==f"{len(covered)}/{len(family)}"
    assert info["M_Planned"]==(str(len(corrected)) if covered==family else NA)
    expected={gid(r):r for r in corrected if r["Trait_ID"] in selected}
    assert expected.keys()=={gid(r) for r in book["Candidates"]}
    assert len(expected)==len(book["Candidates"])==int(info["Candidates"])
    for r in book["Candidates"]:
        source=expected[gid(r)]
        for k in ("Batch_ID","Haplotype_Test_Status","Independent_Validation_Status","Source_06A","Source_07E","Source_07F"):
            assert r[k]==source[k]
        assert r["Batch_ID"]==info["Batch_ID"]
        for k in ("Rank","Score","QK_Net_Contrast_P","BH_Trait","BH_Batch","BH_Planned","M_Planned"):
            check(r[k],source[k])
        if covered<family or r["QK_Net_Contrast_P"]==NA:
            assert r["BH_Planned"]==NA
    for k,rows in list(book.items())+list(supp.items()):
        for row in rows:
            for field in ("Trait_ID","Trait_A","Trait_B"):
                if field in row and k!="Batch":
                    assert row[field] in selected,(i,k,field,row[field])
    for name,tab in [("Table_S1_Traits_QC","Traits"),("Table_S3_Candidates","Candidates"),
                     ("Table_S4_Shared_Directions","Shared_Directions"),("Table_S5_Differentiation","Differentiation"),
                     ("Table_S6_Top20","Top20")]:
        assert supp[name]==book[tab]
    known=read(folder("07E")/"all_genes.tsv.gz")
    assert {gid(r) for r in known if r["Known_Gene_Overlap"]=="YES"}=={gid(r) for r in supp["Table_S2_Known_Genes"]}
    for tab,source,columns in [
        ("Robustness",robust,["Trait_ID","Region_ID","Rep_SNP","Original_Tier","Strict_Tier","Observed_Tier","Dependent_Models"]),
        ("Leave_One_Out",leave,["Trait_ID","Region_ID","Model","Without_Tier","Status"]),
        ("Regions",regions,["Trait_ID","Region_ID","Rep_SNP","Evidence_Tier","Interaction_Status","BPEA"])]:
        for previous,result in zip(source,book[tab],strict=True):
            assert all(result[k]==previous[k] for k in columns)
    kept=[r for r in regions if r["Evidence_Tier"] in ("Tier 1","Tier 2")]
    verify_groups(book,meta,kept,calls,[r["Sample_ID"] for r in samples],cfg_i["population"]["min_group_samples"])
    verify_score(book,plan,calls,samples,cfg_i["breeding"])
    fig=graphics(i,info,selected,refs,cfg_i["figures"])
    # 三性状夹具的 S4 恰有两个性状重叠。第三个性状在图中应显示为无重叠。
    if root.name=="Trio":
        live={r[k] for r in book["Shared_Directions"] for k in ("Trait_A","Trait_B")}
        assert len(live)==2 and len(selected-live)==1
        with Image.open(i/"figures/05_robustness/shared_1_1.png") as picture:
            colors=picture.convert("RGB").getcolors(1<<18)
            grey=sum(n for n,rgb in colors if rgb==(231,236,239))
            assert grey>picture.width*picture.height*.08,"未参与重叠的性状不应显示效应色"
    zeros=sum(r["Coverage_Status"]=="ZERO_CANDIDATES" for r in book["Traits"])
    invalid=sum(r["QK_Net_Contrast_P"]==NA for r in book["Candidates"])
    result=dict(Project=root.name,Run=i.name,Audit=h.name,Scope=info["Delivery_Scope"],Traits=info["Delivery_Coverage"],
                Corrected=info["Correction_Coverage"],Mode=info["Mode"],Planned=info["M_Planned"],
                Regions=len(regions),Tier12=len(kept),LD_checks=n_ld,Removals=len(leave),
                Changed=sum(r["Changed"]=="1" for r in leave),Candidates=len(expected),Zero=zeros,NA_P=invalid,
                Group_Pairs=len(book["Differentiation"]),Top_rows=len(book["Top20"]),Figures=fig)
    print("PASS",root.name,i.name,*[k+"="+str(result[k]) for k in ("Traits","Corrected","Candidates","Figures")],flush=True)
    return result,book,expected


def all_projects(base,version,output):
    cases={}
    summary=[]
    assert base.name=="Final" and version.isalnum()
    for project in ("Bench","Trio"):
        for path in sorted((base/project).glob(version+"_*.yaml")):
            label=path.stem.split("_",1)[1]
            result,data,candidates=verify(path)
            summary.append(result)
            cases[project,label]=result,data,candidates
    # 下面只用于这组模拟夹具的场景对照，实际业务不读取这些名称或预期结果。
    def bench(label):
        return cases["Bench",label]
    a,b=bench("partA"),bench("partB")
    assert a[2]==bench("reversed")[2]
    assert not set(a[2])&set(b[2])
    assert a[0]["Traits"]=="2/3" and b[0]["Traits"]=="1/3"
    assert a[0]["Corrected"]==b[0]["Corrected"]=="3/3" and a[0]["Zero"]>0
    assert bench("partial")[0]["Planned"]==NA
    assert bench("zero")[0]["Planned"]=="0" and not bench("zero")[2]
    assert bench("limit")[0]["NA_P"]>0 and bench("limit")[0]["Planned"]==bench("main")[0]["Planned"]
    assert bench("triple")[0]["Mode"]=="3D" and bench("main")[0]["Mode"]=="4D"
    assert bench("tiles")[0]["Figures"]>bench("main")[0]["Figures"]
    assert bench("geneFree")[0]["Candidates"]<bench("main")[0]["Candidates"]
    for table in ("Robustness","Leave_One_Out","Differentiation","Scored_Markers","Score_Audit","Breeding"):
        assert bench("repeat")[1][table]==bench("main")[1][table]
    assert cases["Trio","dir"][0]["Top_rows"]>0 and cases["Trio","main"][0]["Top_rows"]==0
    assert {r["Direction"] for r in cases["Trio","dir"][1]["Top20"]}=={"high","low"}
    for label in ("main","repeat"):
        assert {r["Status"] for r in bench(label)[1]["Interactions"]}=={"NOT_CONVERGED"}
        assert all(r["Strict_Hits"]==r["BH_Hits"]==NA for r in bench(label)[1]["Interactions"])
    with output.open("x",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    print("PASS",len(summary),"deliveries and",sum(r["Figures"] for r in summary),"figure pairs.")


if __name__=="__main__":
    # 仅供本次 PDF 读回，隔离 fontconfig 可写缓存，避免污染共用 Pixi 前缀。
    with TemporaryDirectory() as private:
        path=Path(private)/"fonts.conf"
        path.write_text("<fontconfig><cachedir>"+escape(private)+"</cachedir></fontconfig>")
        os.environ["FONTCONFIG_FILE"]=str(path)
        if len(sys.argv)==2:
            verify(Path(sys.argv[1]).resolve())
        else:
            all_projects(Path(sys.argv[1]).resolve(),sys.argv[2],Path(sys.argv[3]))
