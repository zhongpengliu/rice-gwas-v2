"""小型模拟交付的独立复算。参数为本次 07B 配置，可另给本地复制的模拟根目录。
直接从 VCF 和 06 原表复算，不调用建区、选点、分级或附表函数。只读，无下游。
"""
from collections import Counter
from pathlib import Path
import csv
import gzip
import math
import json
import shlex
import sys

import numpy as np

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.files import receive, records, unique
from common.plan import Plan
from common.post import post_sections
from common.settings import embedded, load_yaml

SINGLE = ("06B","06D","06K","06L")
MULTI = ("06M","06H","06I")
FORMAL = SINGLE+MULTI
LD_ATOL = 1e-12


def compressed(path):
    with gzip.open(path,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def inputs(config,copy=None,preview=None):
    cfg = load_yaml(config)
    root = Path(copy or cfg["data_root"]).resolve()
    if not __debug__ or not cfg["post_gwas"]["delivery"]["simulation"] or not (root/"truth.npy").is_file():
        raise ValueError("仅允许带真值的模拟数据，且不能禁用断言")
    plan = Plan(dict(data_root=str(root),**{k:cfg[k] for k in ("study","panel","reference","run","runs")}))
    chosen,plan.qc = post_sections(cfg["post_gwas"],cfg["gwas"],["07B"])
    assert chosen==["07B"]
    output = receive(root,plan.folder("07B"),cfg["study"])
    sources = plan.parents("07B")
    assert {k for k,v in output.items() if v.name=="inputs.tsv"}==set(sources.values())
    upstream = {}
    for step,key in sources.items():
        assert output[key]==plan.folder(step)/"inputs.tsv"
        upstream[step]=receive(root,plan.folder(step),plan.owner[step])
    params=embedded(output["report"])
    assert params==plan.qc["07B"] and params["Fusion_Rule"]=="v1.3.1"
    if preview:
        line,=[ln for ln in Path(preview).read_text().splitlines() if "07B_consensus.py " in ln]
        args=shlex.split(line)
        assert json.loads(args[args.index("--settings")+1])==params
        source_json=json.loads(args[args.index("--sources")+1])
        assert source_json=={k:str(Path(cfg["data_root"])/output[k].relative_to(root)) for k in sources.values()}
        assert args[args.index("--reserved")-2:args.index("--reserved")]==[cfg["study"],plan.run["07B"]]
    assert {p.name for p in plan.folder("07B").iterdir()}==set(
        "regions.tsv windows.tsv comparison.tsv hit_qc.tsv.gz interchr_ld.tsv ld_clusters.tsv "
        "supplementary_hits.tsv report.md inputs.tsv".split())
    assert ("05H" in upstream)==(params["grading"]=="legacy")
    return root,upstream,output,params


def genotypes(root,up):
    traits = list(records(up["06A"]["phenotypes"]))
    ids = [r["Sample_ID"] for r in traits]
    truth = np.load(root/"truth.npy",allow_pickle=False)
    assert truth.shape[1]==len(ids)
    calls,extra = {},[]
    i=0
    with gzip.open(up["03E"]["vcf"],"rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            row=line.rstrip().split("\t")
            if row[0]=="#CHROM":
                assert row[9:]==ids
                continue
            k=row[2]
            assert k not in calls and k.split(":")[1:]==[row[1],row[3],row[4]]
            gt=row[8].split(":").index("GT")
            pairs=[s.split(":")[gt].replace("|","/").split("/") for s in row[9:]]
            a=np.array([-1 if "." in p else sum(map(int,p)) for p in pairs])
            calls[k]=a
            if i<len(truth) and np.array_equal(truth[i],a):
                i+=1
            else:
                extra.append(k)
    assert i==len(truth)
    assert list(calls)==[r.split()[1] for r in up["03E"]["bim"].read_text().splitlines()]
    print(f"VCF N={len(ids)} M={len(calls)} truth_matched={i} extra={extra}")
    return calls,traits


def ld(a,b):
    valid=(a>=0)&(b>=0)
    x,y=a[valid],b[valid]
    if not len(x) or not np.ptp(x) or not np.ptp(y):
        return len(x),None
    return len(x),float(np.corrcoef(x,y)[0,1]**2)


def read_models(up,t,alpha,full,m):
    # 本复算器只对可估计的正式模型重算。不可估计与混合限制用合成案例单独验证。
    raw,passed,kept={},{},{}
    for step in FORMAL:
        if step not in up:
            continue
        prefix="discovery_" if step=="06D" else ""
        data=up[step]
        meta=unique(records(data[prefix+"summary"]),"Trait_ID")[t]
        assert meta["Status"]=="OK"
        limit=full
        if step in ("06H","06I") and meta["H"]!="NA":
            limit=alpha/int(meta["H"])
        scan=unique(compressed(data[prefix+"stats_"+t]),"Variant_ID")
        assert len(scan)==m
        raw[step]=scan
        for k,row in scan.items():
            if row["Status"]!="OK":
                continue
            p=float(row["P"])
            yes=p<limit and (step!="06I" or row["Selected"]=="1")
            passed[step,k]=yes
            assert row["Pass_Legacy"]==str(int(yes))
            if (p<1/m if step in SINGLE else yes):
                kept[step,k]=row
    if "06N" in up:
        native=[r for r in records(up["06N"]["hits"]) if r["Trait_ID"]==t]
        for k,r in unique(native,"Variant_ID").items():
            assert r["P"]=="NA" and float(r["LOD"])>=3
            kept["06N",k]=r
    return raw,passed,kept


def region_check(t,q,valid,raw,hits,calls,full,peff,study,cutoff):
    def inside(row):
        return row["CHR"]==q["CHR"] and int(q["Start"])<=int(row["POS"])<=int(q["End"])
    primary=[float(r["P"]) for r in raw["06B"].values() if r["Status"]=="OK" and inside(r)]
    assert int(q["Primary_Valid"])==len(primary)
    if primary:
        assert min(primary)==float(q["Primary_Min_P"])
        assert int(q["Primary_Trait"])==(min(primary)<=full)
        assert int(q["Primary_Study"])==(min(primary)<=study)
    else:
        assert all(q[k]=="NA" for k in ("Primary_Min_P","Primary_Trait","Primary_Study"))
    group={(s,k):r for (s,k),r in valid.items() if inside(r)}
    leads={}
    for s,k in sorted(group,key=lambda v:(float(group[v]["P"]),int(group[v]["POS"]),v[1])):
        leads.setdefault(s,k)
    assert leads==dict(item.split("=") for item in q["Model_Leads"].split(","))
    assert leads and q["Fusion_Rule"]=="v1.3.1"
    def votes(steps):
        a=[float(group[s,leads[s]]["P"]) for s in steps if s in SINGLE]
        return len(a),sum(p<full for p in a),sum(p<peff for p in a) if peff else "NA",len(steps)-len(a)
    def level(v,strict):
        _,a1,a2,b=v
        if (a1 and b) or a1>=3:
            return 1
        if strict or (a2!="NA" and a2 and b):
            return 2
        return 3
    def check_counts(row,prefix,v):
        assert [row[prefix+k] for k in ("A","A1","A2","B")]==list(map(str,v))
    ranking={}
    for k in set(leads.values()):
        exact={s for s in leads if leads[s]==k}
        links={s:ld(calls[k],calls[other])[1] for s,other in leads.items()}
        linked=[s for s,value in links.items() if value is not None and value>=cutoff]
        v=votes(linked)
        rank=4 if None in links.values() else level(v,v[1])
        for s in exact:
            h=hits[s,k]
            assert (h["Model_Lead"],h["Region_ID"])==("1",q["Region_ID"])
            assert [int(h[key]) for key in ("Rep_Priority","Direct_Count","Exact_N")]==[rank,len(linked),len(exact)]
            check_counts(h,"Candidate_",v)
        ranking[k]=(rank,-len(linked),-len(exact),"06B" not in exact,
                    min(float(group[s,k]["P"]) for s in exact),int(k.split(":")[1]),k)
    best=min(ranking,key=ranking.get)
    assert q["Rep_SNP"]==best and int(q["Rep_Priority"])==ranking[best][0]
    direct=[]
    for s,k in leads.items():
        value=ld(calls[k],calls[best])[1]
        assert math.isclose(value,float(hits[s,k]["Direct_r2"]),abs_tol=LD_ATOL,rel_tol=0)
        if value>=cutoff:
            direct.append(s)
    assert sorted(direct)==sorted(q["Linked_Models"].split(","))
    region,linked=votes(leads),votes(direct)
    check_counts(q,"",region)
    check_counts(q,"Linked_",linked)
    assert q["QC_Flag"]=="PASS"  # 这两份小型模拟没有被拒绝的区间，拒绝和 LD 缺失另有构造测试。
    expected="Tier "+str(level(linked,region[1])) if peff else "NOT_GRADED"
    assert q["Evidence_Tier"]==expected
    assert q["Regional_Tier"]==("Tier "+str(level(region,region[1])) if peff else "NOT_GRADED")
    return len(leads)


def supplement_check(rows,kept,raw,passed,regions,valid,calls,cutoff):
    targets={key:r for key,r in kept.items() if key[0] not in SINGLE}
    assert Counter((r["Step"],r["Variant_ID"]) for r in rows)==Counter(targets.keys())
    pairs=0
    for r in rows:
        step,k=r["Step"],r["Variant_ID"]
        original=targets[step,k]
        assert all(r[v]==original[v] for v in ("N","REF","ALT","Beta","P","Model","CHR","POS"))
        assert r["Effect_Allele"]==original["ALT"]
        if step=="06N":
            assert r["LOD"]==original["LOD"] and r["Pass_P_Full"]=="NA" and r["Layer"]=="EXPLORATORY"
        else:
            assert r["Layer"]=="MODEL"
        controls=set(FORMAL)-{step}
        omitted,other,kinds={},set(),set()
        for s in controls:
            state=raw[s][k]["Status"] if s in raw else "DISABLED"
            if state!="OK":
                omitted[s]=state
                kinds.add({"DISABLED":"MODEL_UNAVAILABLE","NOT_IN_PANEL":"PANEL_LIMITED"}.get(state,"QC_LIMITED"))
            elif passed[s,k]:
                other.add(s)
        status="SHARED" if other else "UNIQUE_CONFIRMED" if not kinds else (
            "MIXED_LIMITATION" if len(kinds)>1 else next(iter(kinds)))
        assert r["Comparison_Status"]==status
        assert r["Unique_Hit"]==("0" if other else "NA" if omitted else "1")
        assert [int(r[x]) for x in ("Expected_N","Comparable_N","Other_Hit_N")]==[
            len(controls),len(controls)-len(omitted),len(other)]
        assert other==(set(r["Other_Hit_Models"].split(","))-{"NA"})
        assert omitted==dict(v.split("=") for v in r["Limitation_Reasons"].split(",") if v!="NA")
        inside=[q for q in regions if q["CHR"]==r["CHR"] and int(q["Start"])<=int(r["POS"])<=int(q["End"])]
        if not inside:
            assert r["Region_ID"]==r["Evidence_Tier"]=="NA" and r["LD_Status"]=="NO_REGION"
            continue
        q,=inside
        assert (r["Region_ID"],r["Evidence_Tier"])==(q["Region_ID"],q["Evidence_Tier"])
        expected={(s,j) for (s,j),v in valid.items() if s!=step and v["CHR"]==q["CHR"] and
                  int(q["Start"])<=int(v["POS"])<=int(q["End"])}
        linked=set()
        for detail in r["Partner_Details"].split(";"):
            if detail=="NA":
                continue
            s,j,n,value=detail.split("@")
            expected.remove((s,j))
            count,v=ld(calls[k],calls[j])
            assert count==int(n) and math.isclose(v,float(value),abs_tol=LD_ATOL,rel_tol=0)
            if v>=cutoff:
                linked.add(s)
        assert not expected and linked==set(r["Direct_LD_Models"].split(","))-{"NA"}
        actual=0 if r["Partner_Details"]=="NA" else len(r["Partner_Details"].split(";"))
        assert actual==int(r["Partner_N"])==int(r["LD_Comparable_N"])
        pairs+=actual
    return pairs


def verify(config,copy=None,preview=None):
    root,up,out,params=inputs(Path(config),copy,preview)
    calls,phenotypes=genotypes(root,up)
    design=up["06A"]
    traits={r["Trait_ID"]:r for r in records(design["plan"]) if r["Use"]=="RUN"}
    lengths={r["Chrom_ID"]:int(r["Length"]) for r in records(design["chromosomes"])}
    alpha=embedded(design["report"])["alpha"]
    full=alpha/len(calls)
    peff=alpha/int(next(records(up["05H"]["meff"]))["M_eff"]) if "05H" in up else None
    cutoff=params["direct_r2"]
    tables={s:list(records(out[s])) for s in ("regions","comparison","supplementary","clusters","windows","interchr")}
    tables["hits"]=compressed(out["hit_qc"])
    for values in tables.values():
        assert all(r["Trait_ID"] in traits for r in values)
    for t,plan in traits.items():
        current={s:[r for r in values if r["Trait_ID"]==t] for s,values in tables.items()}
        obs=np.array([r[t]!="NA" for r in phenotypes])
        assert obs.sum()==int(plan["N"])
        raw,passed,kept=read_models(up,t,alpha,full,len(calls))
        expected=set(raw) | ({"06N"} if "06N" in up else set())
        summary=unique((r for r in current["comparison"] if r["Layer"] in ("MODEL","EXPLORATORY")),"Step")
        assert set(summary)==expected
        for s,row in summary.items():
            assert row["Layer"]==("EXPLORATORY" if s=="06N" else "MODEL")
            assert int(row["Hit_N"])==sum(u==s for u,_ in kept)
        hits=[r for r in current["hits"] if r["Status"]=="OK"]
        assert all(r["Step"]!="06N" for r in current["hits"])
        assert Counter((r["Step"],r["Variant_ID"]) for r in hits)==Counter(k for k in kept if k[0]!="06N")
        by_key={(r["Step"],r["Variant_ID"]):r for r in hits}
        valid={}
        for key,r in by_key.items():
            x=calls[key[1]]
            hom=[min(sum(g==0),sum(g==2)) for g in (x,x[obs])]
            assert hom==[int(r[k]) for k in ("Minor_Hom","Minor_Hom_Pheno")]
            if min(hom)>=params["min_hom"]:
                assert r["GT_QC"]=="PASS"
                valid[key]=kept[key]
            else:
                assert r["GT_QC"]!="PASS"
        regions,windows=current["regions"],current["windows"]
        assert set(unique(regions,"Region_ID"))==set(unique(current["clusters"],"Region_ID"))
        # 这两套小模拟只有无需切分的近邻种子。若换成远峰或需延界的区间，拒绝套用此简化复算。
        pad=params["seed_bp"]
        spans={}
        for (s,k),r in valid.items():
            chrom,p=r["CHR"],int(r["POS"])
            seed=s in MULTI or passed[s,k] or any(v in SINGLE and v!=s and other["CHR"]==chrom
                  and abs(int(other["POS"])-p)<=pad for (v,_),other in valid.items())
            assert int(by_key[s,k]["Seed"])==int(seed)
            if seed:
                spans.setdefault(chrom,[]).append(p)
        assert all(max(ps)-min(ps)<=pad for ps in spans.values())
        assert sorted((chrom,max(1,min(ps)-pad),min(lengths[chrom],max(ps)+pad)) for chrom,ps in spans.items())==sorted(
            (q["CHR"],int(q["Start"]),int(q["End"])) for q in regions)
        checked=sum(region_check(t,q,valid,raw,by_key,calls,full,peff,float(plan["Study_Threshold"]),cutoff)
                    for q in regions)
        for r in current["interchr"]:
            if r["Anchor"]=="NA":
                assert r["Status"]=="LD_NOT_TESTED"
                continue
            x,y=calls[r["Rep_SNP"]],calls[r["Anchor"]]
            for label,(n,value) in [("Panel",ld(x,y)),("Observed",ld(x[obs],y[obs]))]:
                assert int(r[label+"_N"])==n
                assert math.isclose(float(r[label+"_r2"]),value,abs_tol=LD_ATOL,rel_tol=0)
                assert value<params["interchr_r2"] or label!="Panel" or r["Reference"]!="BONF"
        assert {r["Region_ID"] for r in windows}=={r["Region_ID"] for r in regions if r["Evidence_Tier"] in ("Tier 1","Tier 2")}
        assert len(windows)==len({(w["Region_ID"],w["Window_ID"]) for w in windows})
        for w in windows:
            a,b=int(w["Start"]),int(w["End"])
            n=sum(k.split(":")[0]==w["CHR"] and a<=int(k.split(":")[1])<=b for k in calls)
            assert b-a+1<=params["max_window_bp"] and 0<n==int(w["SNPs"])<=params["max_snps"]
        pairs=supplement_check(current["supplementary"],kept,raw,passed,regions,valid,calls,cutoff)
        print(t, "formal_hits",len(hits),"leads",checked,"windows",len(windows),"partner_checks",pairs,
              dict(Counter(r["Evidence_Tier"] for r in regions)))
    print("PASS",out["regions"].parent.name,dict(Counter(r["Comparison_Status"] for r in tables["supplementary"])))


if __name__=="__main__":
    verify(*sys.argv[1:])
