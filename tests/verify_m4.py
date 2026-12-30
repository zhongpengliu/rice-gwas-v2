"""从合成 BCF、VCF、K 和实测表重算。刻意不用 07D–G 的打分、分组、检验或校正函数。"""
from collections import defaultdict,Counter
from pathlib import Path
import gzip
import sys
from math import log

import numpy as np
import pysam
from scipy import linalg,stats

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.settings import load_yaml
from common.files import records,receive
from common.candidate_tables import read_gz


def cid(row):
    return row["Trait_ID"],row["Region_ID"],row["Gene_ID"]


def read(path):
    return list((read_gz if path.suffix==".gz" else records)(path))


def compare(a,b):
    # 同一路径两次计算，比较解压后的表头与所有字段，不比较 gzip 时间。
    if a.suffix==".gz":
        with gzip.open(a) as x,gzip.open(b) as y:
            assert x.read()==y.read(),a.name
    else:
        assert a.read_bytes()==b.read_bytes(),a.name


def gls(y,x,h,k):
    """独立参照实现。正定分解后分别拟合有无 H 的两个模型，用残差平方和差构造 F。"""
    n=len(y)
    full=np.column_stack((x,h))
    assert np.linalg.matrix_rank(full)==full.shape[1]
    best=-np.inf
    for weight in (0,.1,.25,.4,.55,.7,.85,.95):
        v=weight*k+(1-weight)*np.eye(n)
        L=np.linalg.cholesky(v)
        Y=linalg.solve_triangular(L,y,lower=True)
        X=linalg.solve_triangular(L,full,lower=True)
        def rss(a):
            return np.linalg.norm(Y-a@np.linalg.lstsq(a,Y,rcond=None)[0])**2
        alternative=rss(X)
        ll=-np.log(L.diagonal()).sum()-n*.5*log(alternative/n)
        if ll>best:
            best=ll
            null=rss(X[:,:x.shape[1]])
            df1,df2=h.shape[1],n-full.shape[1]
            f=(null/alternative-1)*df2/df1
            p=stats.f.sf(max(0,f),df1,df2)
    return p


def recompute_bh(folder):
    corrected=read(folder/"candidates_corrected.tsv")
    coverage=read(folder/"trait_coverage.tsv")
    complete=all(r["Status"] in ("COVERED","ZERO_CANDIDATES") for r in coverage)
    for row in coverage:
        assert row["M_Planned"]==(str(len(corrected)) if complete else "NA")
        if row["Candidates"]!="NA":
            assert sum(r["Trait_ID"]==row["Trait_ID"] for r in corrected)==int(row["Candidates"])
    checks=0
    for scope,field in (("Trait","Trait_ID"),("Batch","Batch_ID"),("Planned",None)):
        groups=defaultdict(list)
        for r in corrected:
            groups[r[field] if field else "*"].append(r)
        for rows in groups.values():
            available=[r for r in rows if r["QK_Net_Contrast_P"]!="NA"]
            n=len(available) if scope=="Trait" else len(rows)
            for r in rows:
                if not complete and field is None:
                    assert r["BH_Planned"]==r["M_Planned"]=="NA"
                    continue
                assert int(r["M_"+scope])==n
                if r["QK_Net_Contrast_P"]=="NA":
                    assert r["BH_"+scope]=="NA"
            if not available or not complete and field is None:
                continue
            # SciPy 的标准 BH。缺测项仅在这里作为 P=1 填满保留的分母，不输出填补值。
            raw=[float(r["QK_Net_Contrast_P"]) for r in available]+[1.]*(n-len(available))
            expected=stats.false_discovery_control(raw,method="bh")[:len(available)]
            actual=[float(r["BH_"+scope]) for r in available]
            np.testing.assert_allclose(expected,actual,rtol=2e-14,atol=0)
            checks+=len(actual)
    return checks


def independent_haps(root,study,pa,design,rows,f):
    cov=read(design/"covariates.tsv")
    y=read(design/"phenotypes.tsv")
    ids=[r["Sample_ID"] for r in cov]
    assert ids==[r["Sample_ID"] for r in y]==[r["Sample_ID"] for r in records(pa/"05C_r1/kinship_ids.tsv")]
    x=np.array([[float(v) for col,v in r.items() if col!="Sample_ID"] for r in cov])
    k=np.loadtxt(pa/"05C_r1/kinship.tsv")
    bcf={r["Chrom_ID"]:pa/"03A_r1"/r["File"] for r in records(pa/"03A_r1/calls.tsv") if r["File"]}
    mask_rows=read(f/"missingness_audit.tsv")
    groups=read(f/"haplotypes_stratified.tsv")
    depth=read(f/"depth_diagnostics.tsv")
    pairs=read(f/"candidate_pairs.tsv")
    assert len(depth)==len(rows)*len(ids)
    counts=Counter(cid(r)[:2] for r in rows)
    assert len(pairs)==sum(n*(n-1)*6 for n in counts.values())
    assert len({(*cid(r),r["Other"],r["Model"]) for r in pairs})==len(pairs)
    deltas=[]
    for row in rows:
        key=cid(row)
        trait=key[0]
        a=[r for r in mask_rows if cid(r)==key]
        assert a and len(a)==int(row["Input_Sites"])
        info=[r for r in groups if cid(r)==key and r["Scope"]=="Overall"]
        seq={r["Group"]:r["Sequence"] for r in info if r["Sequence"]!="NA"}
        assert sum(int(r["N"]) for r in info)==len(ids)
        samples=[r for r in depth if cid(r)==key]
        assert [r["Sample_ID"] for r in samples]==ids
        symbol=[r["Genotype_Group"] for r in samples]
        assert Counter(symbol)=={r["Group"]:int(r["N"]) for r in info}
        phen=np.array([float(r[trait]) if r[trait]!="NA" else np.nan for r in y])
        observed=np.isfinite(phen)
        gt=[]
        with pysam.VariantFile(bcf[row["CHR"]]) as vcf:
            for site in a:
                p=int(site["POS"])
                v,=list(vcf.fetch(site["Chrom"],p-1,p))
                assert v.ref==site["REF"] and v.alts==(site["ALT"],)
                values=[v.samples[s]["GT"] for s in ids]
                calls=[g for g in values if None not in g]
                h=sum(u!=v for u,v in calls)
                if not calls:
                    state="ALL_MISSING"
                elif len(set(sum(calls,())))==1:
                    state="MONOMORPHIC"
                elif 10*(len(ids)-len(calls))>len(ids):
                    state="HIGH_MISSING"
                elif 10*h>len(calls):
                    state="HIGH_HET"
                else:
                    state="PASS"
                    gt.append(values)
                assert state==site["Status"] and h==int(site["Het_N"]) and len(calls)==int(site["Called"])
        assert len(gt)==int(row["Qualified_Sites"])>0
        labels=[]
        for i,calls in enumerate(zip(*gt)):
            missing=sum(None in item for item in calls)
            if missing:
                label="Untyped" if missing==len(gt) else "Partial_Missing"
            elif any(ga!=gb for ga,gb in calls):
                label="Heterozygous"
            else:
                label="".join(str(sum(g)) for g in calls)
            assert label==seq.get(symbol[i],symbol[i])
            labels.append(label)
        tally=Counter(name for name,ok in zip(labels,observed) if ok and name.isnumeric())
        common=sorted(g for g,n in tally.items() if n>=5)
        keep=observed&np.isin(labels,common)
        assert keep.sum()==int(row["N_QK"]) and len(common)==int(row["Groups"])
        assert keep.sum()>=15 and len(common)>=2
        indicator=np.column_stack([np.array(labels)==g for g in common[1:]])
        p=gls(phen[keep],x[keep],indicator[keep],k[np.ix_(keep,keep)])
        actual=float(row["QK_Net_Contrast_P"])
        np.testing.assert_allclose(actual,p,rtol=1e-9,atol=0)
        deltas.append(abs(actual/p-1))
    print("PASS independent raw 03A groups and Cholesky GLS",len(rows),
          "max relative P error",max(deltas),"sample audits",len(depth),"paired rows",len(pairs),flush=True)


def verify(project):
    cfg=load_yaml(project)
    root=Path(cfg["data_root"])
    assert root==project.parent and (root/"truth.npy").is_file()
    study=root/"studies"/cfg["study"]
    pa=root/"panels"/cfg["panel"]
    version=lambda s:cfg.get("runs",{}).get(s,cfg["run"])
    area=lambda s:study/(s+"_"+version(s))
    a,b,c,d,e,f,g=map(area,("07A","07B","07C","07D","07E","07F","07G"))
    for folder in (a,b,c,d,e,f,g):
        receive(root,folder,study.name)
    windows=read(b/"windows.tsv")
    markers={}
    with pysam.VariantFile(pa/("03E_"+version("03E"))/"panel.vcf.gz") as vcf:
        for r in vcf:
            if any(r.contig==w["VCF_Chrom"] and int(w["Start"])<=r.pos<=int(w["End"]) for w in windows):
                markers[r.id]=(r.contig,str(r.pos),r.ref,r.alts[0])
    annotations=read(d/"functional_variants.tsv.gz")
    assert {r["Variant_ID"] for r in annotations}==markers.keys()
    for r in annotations:
        assert (r["VCF_Chrom"],r["POS"],r["REF"],r["ALT"])==markers[r["Variant_ID"]]
    scores=read(d/"ricepilaf_scores.tsv")
    qc=read(d/"window_qc.tsv")
    mode="3D" if cfg["post_gwas"]["functional"].get("ricepilaf") is False else "4D"
    for r in scores:
        assert int(r["Score"])==sum(int(r[k]) for k in ("Orthologs","QTL","Publications","Coexpression"))
    assert len(qc)==len(windows)
    if mode=="4D":
        assert all(w["Reference_Genes"]==w["Scored_Genes"] for w in qc)
        assert len(scores)==sum(int(r["Scored_Genes"]) for r in qc)
    else:
        assert not scores and all(r["Status"]=="DISABLED_3D" for r in qc)
    print("PASS",root.name,project.stem,mode,len(windows),"windows",len(markers),"SNPs",
          len(annotations),"consequences",len(scores),"scores",flush=True)
    all_genes=read(e/"all_genes.tsv.gz")
    chosen=read(e/"top_candidates.tsv")
    contrasts=read(f/"haplotype_contrasts.tsv")
    corrected=read(g/"candidates_corrected.tsv")
    for dataset in (chosen,contrasts,corrected):
        assert len({cid(r) for r in dataset})==len(dataset)
        assert {cid(r) for r in dataset}=={cid(r) for r in chosen}
    assert all(r["Is_TE"]=="NO" and r["Mode"]==mode and r["Independent_Validation_Status"]=="PENDING"
               for r in corrected)
    # 独立按输入表重建每个维度。未估计的维度不计分。
    magma={(r["Trait_ID"],r["Gene_ID"]):r for r in read(a/"magma_genes.tsv.gz")}
    pips=read(c/"susie_pips.tsv.gz")
    model="06B" if cfg["post_gwas"]["prioritize"].get("source_model")=="gemma" else "06K"
    stats_by_trait={}
    grouped=defaultdict(list)
    for r in all_genes:
        t,region,gene=cid(r)
        if r["Is_TE"]=="YES":
            assert r["Selected"]=="0" and r["Score"]=="NA"
            continue
        if t not in stats_by_trait:
            stats_by_trait[t]={v["Variant_ID"]:float(v["P"])
                for v in read(area(model)/"traits"/t/"statistics.tsv.gz") if v["Status"]=="OK"}
        p=stats_by_trait[t]
        lo,hi=int(r["Window_Start"]),int(r["Window_End"])
        matches=[w for w in windows if w["Trait_ID"]==t and w["Region_ID"]==region]
        hits=[s for s in pips if s["Trait_ID"]==t and s["Region_ID"]==region
              and s["Window_ID"]==r["Evidence_Window"] and lo<=int(s["POS"])<=hi]
        if hits:
            d1=int(any(float(s["PIP"])>=.10 or s["CS"]!="NA" for s in hits))
            assert max(float(s["PIP"]) for s in hits)==float(r["Max_PIP"])
        else:
            d1="NA"
        m=magma[t,gene]
        d2=int(float(m["P"])<.001) if m["Status"]=="OK" else "NA"
        ids={v["Variant_ID"] for v in annotations if v["Gene_ID"]==gene
             and v["Impact"] in ("HIGH","MODERATE") and lo<=int(v["POS"])<=hi
             and any(int(w["Start"])<=int(v["POS"])<=int(w["End"]) for w in matches)}
        valid=[p[k] for k in ids if k in p]
        d3=int(min(valid)<.01) if valid else "NA" if ids else 0
        relevant=[s for s in scores if cid(s)==cid(r)]
        d4=int(any(int(s["Rank"])<=3 and int(s["Score"])>=10 for s in relevant)) if relevant else "NA"
        assert [r["Dim"+str(i)] for i in range(1,5)]==list(map(str,[d1,d2,d3,d4])),cid(r)
        assert int(r["Score"])==sum(x for x in (d1,d2,d3,d4) if x!="NA")
        grouped[t,region].append(r)
    for group in grouped.values():
        def val(v):
            return float(v) if v!="NA" else -1
        order=sorted(group,key=lambda r:(-int(r["Score"]),-val(r["Max_PIP"]),
                     float(r["MAGMA_P"]) if r["MAGMA_P"]!="NA" else 2,-val(r["RicePilaf_Score"]),r["Gene_ID"]))
        assert all(int(r["Rank"])==i and int(r["Selected"])==int(i<=3) for i,r in enumerate(order,1))
    assert sorted(cid(r) for r in all_genes if r["Selected"]=="1")==sorted(map(cid,chosen))
    print("PASS re-score",len(all_genes),"rows",len(chosen),"selected",
          sum(r["Is_TE"]=="YES" for r in all_genes),"TE rows",len(read(e/"cutoff_ties.tsv")),"ties",flush=True)
    if root.name=="Bench":
        assert sum(r["Status"]=="AMBIGUOUS" for r in records(e/"gene_id_mapping.tsv"))==2
        if mode=="4D":
            tie=[s for s in records(d/"ricepilaf_ties.tsv") if s["Trait_ID"]=="Dual" and s["Score"]=="15"]
            assert [int(r["Rank"]) for r in tie]==[3,4,5]
            top=max(scores,key=lambda s:int(s["Score"]))
            assert [int(top[k]) for k in ("Orthologs","QTL","Publications","Coexpression","Score")]==[6,2,1,9,18]
        else:
            assert {r["Selected"] for r in records(e/"cutoff_ties.tsv")}=={"0","1"}
    else:
        audit={r["POS"]:r["Status"] for r in records(f/"missingness_audit.tsv")}
        assert [audit[str(i)] for i in (3451,3501,3521,3551,3571,3591)]==[
            "ALL_MISSING","MONOMORPHIC","HIGH_HET","HIGH_MISSING","PASS","PASS"]
        assert {r["BPEA"] for r in records(b/"regions.tsv")}=={"ENABLED"}
        assert len({r["Stratum"] for r in records(f/"haplotypes_stratified.tsv") if r["Scope"]=="Group"})>=3
        print("PASS three ancestry clusters and BPEA, 9/90 retained and 10/90 excluded",flush=True)
    independent_haps(root,study,pa,area("06A"),corrected,f)
    return recompute_bh(g)


def audit(root,first,second,third,edge,trio):
    cfg=load_yaml(root/(first+".yaml"))
    ss=root/"studies"/cfg["study"]
    count=sum(verify(path) for path in (root/(first+".yaml"),root/(third+".yaml"),trio/"full.yaml"))
    same=0
    for step in ("07D","07E","07F","07G"):
        a=ss/(step+"_"+first)
        b=ss/(step+"_"+second)
        aa={p.name for p in a.glob("*.tsv*") if p.name!="inputs.tsv"}
        assert aa=={p.name for p in b.glob("*.tsv*") if p.name!="inputs.tsv"}
        for name in aa:
            if name=="candidates_corrected.tsv":
                aa,bb=read(a/name),read(b/name)
                assert aa and len(aa)==len(bb)
                for x,y in zip(aa,bb,strict=True):
                    for source in ("Source_07E","Source_07F"):
                        assert x.pop(source)==first and y.pop(source)==second
                    assert x==y
            else:
                compare(a/name,b/name)
            same+=1
    assert same==15
    print("PASS same data, run labels checked separately, business tables",same,flush=True)
    for tag in ("merged","reversed","partial",*(edge+x for x in ("Whole","Limit","Alt","Zero","Tiles","GeneFree"))):
        count+=recompute_bh(ss/("07G_"+tag))
    print("PASS SciPy BH checks",count,"values (trait, batch and plan)",flush=True)
    def table(name):
        return ss/("07G_"+name)/"candidates_corrected.tsv"
    compare(table("merged"),table("reversed"))
    compare(table("merged").with_name("trait_coverage.tsv"),table("reversed").with_name("trait_coverage.tsv"))
    a={cid(r):r for r in records(table("merged"))}
    b={cid(r):r for r in records(table(edge+"Whole"))}
    assert a.keys()==b.keys() and len(a)==6
    fields=("Score","Rank","N_QK","QK_Net_Contrast_P","BH_Trait","M_Planned","BH_Planned")
    for key in a:
        assert all(a[key][field]==b[key][field] for field in fields)
    assert any(a[key]["BH_Batch"]!=b[key]["BH_Batch"] for key in a)
    print("PASS reversed input order and split vs whole study",len(a),"candidates, plan q exact",flush=True)


if __name__=="__main__":
    audit(Path(sys.argv[1]).resolve(),*sys.argv[2:6],Path(sys.argv[6]).resolve())
