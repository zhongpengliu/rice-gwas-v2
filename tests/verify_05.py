"""只读模拟结果。独立从 03E 的 GT 复算亲缘、PCA 和纯合面板 LD，另用整份模拟 VCF 的逐对结果核对杂合面板。"""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import subprocess
import sys

import numpy as np
import pysam

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.files import records, receive, unique
from common.settings import load_yaml


def from_vcf(path):
    with pysam.VariantFile(str(path)) as vcf:
        ids = list(vcf.header.samples)
        labels,rows = [],[]
        for record in vcf:
            labels.append((record.id,record.contig,record.pos))
            rows.append(np.fromiter((-1 if None in t else sum(t) for t in
                        (g["GT"] for g in record.samples.values())),np.int8,count=len(ids)))
    return ids,labels,np.asarray(rows)


def decode(path,n):
    b = np.fromfile(path,dtype=np.uint8)
    assert b[:3].tolist()==[108,27,1]
    x = b[3:].reshape(-1,(n+3)//4)
    bit = np.stack([(x>>s)&3 for s in range(0,8,2)],axis=2).reshape(len(x),-1)
    return np.array([2,-1,1,0],dtype=np.int8)[bit[:,:n]]


def relatedness(data,k):
    # 每次复算一块，缺失用该位点等位剂量均值填入后进行中心化。
    total = np.zeros_like(k)
    for start in range(0,len(data),800):
        x = data[start:start+800].astype(float)
        x[x<0] = np.nan
        x-=np.nanmean(x,axis=1,keepdims=True)
        x[np.isnan(x)] = 0
        x/=np.sqrt(np.mean(x*x,axis=1,keepdims=True))
        total+=x.T@x
    return np.max(np.abs(total/len(data)-k))


def eigencheck(x,pcs,eig,table):
    # 本次二倍体模拟的 PLINK 关系矩阵。每一对按共同非缺失的位点数归一化。
    total,weight = [np.zeros((x.shape[1],x.shape[1])) for _ in range(2)]
    for start in range(0,len(x),800):
        g = x[start:start+800].astype(float)
        measured = (g>=0).astype(float)
        g[g<0] = np.nan
        p = np.nanmean(g,axis=1,keepdims=True)/2
        z = (g-2*p)/np.sqrt(2*p*(1-p))
        z[np.isnan(z)] = 0
        total+=z.T@z
        weight+=measured.T@measured
    kernel = total/weight
    full = np.linalg.eigvalsh(kernel)[::-1]
    values = full[:len(eig)]
    positive = values/np.maximum(full,0).sum()
    psd = full[-1]>=-1e-8*max(1,full[0])
    for row, frac in zip(records(table),positive,strict=True):
        assert abs(float(row["Positive_Eigenvalue_Share"])-frac)<1e-8
        if psd:
            assert row["Status"]=="OK" and abs(float(row["Variance_Ratio"])-frac)<1e-8
        else:
            assert row["Status"]=="NON_PSD" and row["Variance_Ratio"]=="NA"
    print("PCA spectrum", "OK" if psd else "NON_PSD", "min",full[-1], "positive share sum",sum(positive))
    # 用本征方程检验向量，适用于符号翻转和近重根的情形。
    residual = np.linalg.norm(kernel@pcs-pcs*eig,axis=0)
    return np.max(np.abs(values-eig)/np.maximum(values,1)),np.max(residual/np.maximum(eig,1))


def mixed_pairs(vcf,members,cfg):
    """用整份模拟 VCF 的逐对输出对照按染色体分箱，不假定杂合位点的 LD 等于剂量相关平方。"""
    software = (BASE/"01_software/.pixi").resolve(strict=True).parent
    with TemporaryDirectory() as tmp:
        cmd = [software/"bin/pixi","run","--as-is","--offline","--no-config","--clean-env",
               "--manifest-path",software/"pixi.toml","-e","genotype","PopLDdecay","-InVCF",vcf,
               "-OutStat","pairs","-OutType",3,"-MaxDist",cfg["max_distance_kb"],
               "-MAF",cfg.get("min_maf",.005),"-Het",cfg.get("max_het",.88),"-Miss",cfg.get("max_missing",.25)]
        if members:
            subset = Path(tmp)/"samples"
            subset.write_text("\n".join(members)+"\n")
            cmd.extend(["-SubPop",subset])
        result = subprocess.run(list(map(str,cmd)),cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert result.returncode==0 and "ALL done" in result.stdout,result.stdout[-400:]
        expected,observed = defaultdict(list),set()
        with gzip.open(Path(tmp)/"pairs.LD.gz","rt") as stream:
            assert stream.readline().split()==["#chr","Site1","Site2","r^2","Dist"]
            for line in stream:
                chrom,a,b,r,d = line.split()
                assert (chrom,a,b) not in observed and int(b)-int(a)==int(d)
                observed.add((chrom,a,b))
                assert 0<int(d)<=1000*cfg["max_distance_kb"] and 0<=float(r)<=1
                lower = (int(d)-1)//(1000*cfg["bin_kb"])*cfg["bin_kb"]
                expected[lower].append(float(r))
        return expected


def ld_check(folder,labels,data,ids,metadata,cfg,vcf):
    summary = list(records(folder/"ld_summary.tsv"))
    actual = {(r["Scope"],r["Group"],int(r["From_kb"])):r for r in records(folder/"ld_decay.tsv")}
    groups = set(metadata.values())-{"","UNKNOWN"} if cfg["by_group"] else set()
    assert len(summary)==1+len(groups)
    assert {(r["Scope"],r["Group"]) for r in summary}=={("ALL","")}|{("GROUP",g) for g in groups}
    chromosomes = np.array([r[1] for r in labels])
    bp = np.array([r[2] for r in labels])
    checked = 0
    # 同一染色体内纯合、无缺失的 GT，独立用 Pearson 相关平方复算每对。
    pure = np.isin(data,[0,2]).all()
    max_error = 0
    for row in summary:
        scope,name = row["Scope"],row["Group"]
        ix = [(scope=="ALL" or metadata[s]==name) for s in ids]
        assert sum(ix)==int(row["N"])
        if pure:
            expected = defaultdict(list)
            for c in set(chromosomes):
                subset = chromosomes==c
                values = data[subset][:,ix]
                pos = bp[subset]
                freqs = values.mean(axis=1)/2
                include = np.minimum(freqs,1-freqs)>=cfg.get("min_maf",.005)
                values,pos = values[include],pos[include]
                z = np.corrcoef(values)**2
                for i,j in zip(*np.triu_indices(len(values),1)):
                    dist = int(pos[j]-pos[i])
                    if dist<=1000*cfg["max_distance_kb"]:
                        lower = ((dist-1)//(1000*cfg["bin_kb"]))*cfg["bin_kb"]
                        expected[lower].append(z[i,j])
        else:
            members = [s for s,keep in zip(ids,ix) if keep] if scope=="GROUP" else []
            expected = mixed_pairs(vcf,members,cfg)
        assert len(expected)==int(row["Bins"])
        for lower,rs in expected.items():
            record = actual.pop((scope,name,lower))
            assert int(record["Pairs"])==len(rs)
            max_error = max(max_error,abs(float(record["Mean_r2"])-np.mean(rs)))
            assert max_error<.000101
            checked+=len(rs)
        assert sum(map(len,expected.values()))==int(row["Pairs"])
    assert not actual
    print("LD checked via",("GT" if pure else "whole VCF pair output"),"pairs",checked,
          "curves",len(summary),"max error",max_error,flush=True)


def ancestry_check(folder,ids,markers,cfg):
    stats = list(records(folder/"cv.tsv"))
    assert {(int(r["K"]),int(r["Seed"])) for r in stats}=={
        (k,s) for k in range(cfg["k_min"],cfg["k_max"]+1) for s in cfg["seeds"]}
    valid = {}
    totals = {}
    for row in stats:
        if row["Status"]!="OK":
            continue
        k,seed = int(row["K"]),int(row["Seed"])
        prefix = folder/"models"/f"K{k}"/f"seed{seed}"
        q = np.loadtxt(prefix/f"pruned.{k}.Q",ndmin=2)
        p = np.loadtxt(prefix/f"pruned.{k}.P",ndmin=2)
        assert q.shape==(len(ids),k) and p.shape==(markers,k)
        assert np.isfinite(q).all() and np.isfinite(p).all()
        assert np.max(np.abs(q.sum(axis=1)-1))<=k*1e-6
        valid[k,seed]=q
        if row["Mean_CV"]!="NA":
            totals.setdefault(k,[]).append(float(row["CV"]))
    assert all(len(scores)==len(cfg["seeds"]) for scores in totals.values())
    selected = min(totals,key=lambda k:(np.mean(totals[k]),k))
    assert {int(r["K"]) for r in stats if r["Selected_K"]=="1"}=={selected}
    chosen = min((r for r in stats if int(r["K"])==selected),key=lambda r:(float(r["CV"]),int(r["Seed"])))
    table = unique(records(folder/"ancestry.tsv"),"Sample_ID")
    assert list(table)==ids
    q = np.array([[float(r[f"Q{j+1}"]) for j in range(selected)] for r in table.values()])
    np.testing.assert_array_equal(q,valid[selected,int(chosen["Seed"])])
    for r in stats:
        if r["Status"]=="OK":
            k = int(r["K"])
            order = [int(j)-1 for j in r["Permutation"].split(",")]
            assert sorted(order)==list(range(k))
            diff = valid[k,int(r["Reference_Seed"])]-valid[k,int(r["Seed"])][:,order]
            assert abs(np.sqrt(np.mean(diff**2))-float(r["RMSE"]))<1e-10
    print("Ancestry valid",len(valid),"fits",len(stats),"selected",selected,flush=True)


def verify(config):
    cfg = load_yaml(config)
    root = Path(cfg["data_root"])
    owner = cfg["panel"]
    if owner not in ("Synthetic","ThreeGroups","Unlabelled","Small","OneGroup") or not __debug__:
        raise ValueError("仅供指定模拟面板验收。请启用断言")
    def folder(step):
        return root/"panels"/owner/(step+"_"+cfg.get("runs",{}).get(step,cfg["run"]))
    a,b,c,d,e = (folder("05"+step) for step in "ABCDE")
    pop = cfg["population_structure"]
    src = folder("03E")
    ids,labels,data = from_vcf(src/"panel.vcf.gz")
    n,m = len(ids),len(data)
    print("Panel",owner,n,m,flush=True)
    assert list(r.split()[1] for r in (src/"panel.fam").read_text().splitlines())==ids
    assert np.array_equal(decode(src/"panel.bed",n),data)
    if (root/"truth.npy").exists():
        assert np.array_equal(data,np.load(root/"truth.npy"))
        assert all(s in ids for s in ("001","1","NA"))
    for path in (a,b,c):
        receive(root,path,owner)
    keep = set((a/"prune.in").read_text().split())
    drop = set((a/"prune.out").read_text().split())
    assert keep.isdisjoint(drop) and keep|drop=={r[0] for r in labels}
    idx = [j for j,r in enumerate(labels) if r[0] in keep]
    assert [row.split()[1] for row in (a/"pruned.bim").read_text().splitlines()]==[labels[j][0] for j in idx]
    assert np.array_equal(data[idx],decode(a/"pruned.bed",n))
    if (root/"truth.npy").exists():
        assert len(drop)>=m//8
    assert [r["Sample_ID"] for r in records(c/"kinship_ids.tsv")]==ids
    k = np.loadtxt(c/"kinship.tsv",ndmin=2)
    err = relatedness(data,k)
    pcs = unique(records(b/"pcs.tsv"),"Sample_ID")
    assert list(pcs)==ids
    vectors = np.array([list(r.values())[1:] for r in pcs.values()],float)
    eig = np.array([float(r["Eigenvalue"]) for r in records(b/"eigenvalues.tsv")])
    errors = eigencheck(data[idx],vectors,eig,b/"eigenvalues.tsv")
    print("Genotypes",n*m,"pruned",len(drop),"K max abs",err,
          "PCA eigenvalue and eigenvector errors",*errors,flush=True)
    assert err<1e-7 and max(errors)<1e-4
    if pop["ancestry"]["enabled"]:
        receive(root,d,owner)
        ancestry_check(d,ids,len(idx),pop["ancestry"])
    if pop["ld_decay"]["enabled"]:
        receive(root,e,owner)
        meta = {r["Sample_ID"]:r["Subspecies"] for r in records(root/"panels"/owner/"02B_r1"/"samples.tsv")}
        ld_check(e,labels,data,ids,meta,pop["ld_decay"],src/"panel.vcf.gz")
    print("PASS",config.name,flush=True)


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("projects",nargs="+",type=Path)
    for project in p.parse_args().projects:
        verify(project)
