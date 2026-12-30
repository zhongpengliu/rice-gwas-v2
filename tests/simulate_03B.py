"""生成独立模拟面板和预期值，供 03B 及整套 02–03 验收使用。"""
from collections import Counter
from itertools import combinations
import csv
import gzip

import numpy as np
import pysam
import yaml



def build(root, n, chroms, sites, vary=None):
    # 03A 输入额外含每条各一个单态和一个全缺失 SNP，核心真值另存于内存。
    ref, panel = root/"references/Demo",root/"panels/Synthetic"
    ref.mkdir(parents=True)
    panel.mkdir(parents=True)
    names = [f"segment_{i:02d}" for i in range(1,chroms+1)]
    aliases = {name:"ref-"+str(i) for i,name in enumerate(names,1)}
    ids = ["001","ID_00_1","NA",*(f"demo_{i:04d}" for i in range(n-3,0,-1))]
    (ref/"reference.yaml").write_text(yaml.safe_dump(dict(assembly="Demo",fasta="synthetic.fa",
        chromosome_map="map.tsv",nuclear_chromosomes=chroms)))
    (ref/"map.tsv").write_text("".join(f"{alias}\t{i}\n" for i,alias in enumerate(aliases.values(),1)))
    (ref/"synthetic.fa").write_text("".join(f">{alias}\n{'A'*(sites+2)}\n" for alias in aliases.values()))
    pysam.faidx(str(ref/"synthetic.fa"))
    (panel/"panel.yaml").write_text(yaml.safe_dump(dict(genotype="demo.vcf.gz",aliases=aliases)))
    with (panel/"samples.tsv").open("x") as f:
        print("Sample_ID\tSubspecies\tBatch",file=f)
        for i in reversed(range(n)):
            print(f"{ids[i]}\tpop{i%3}\tRun{i%2}",file=f)
        print("metadata_only\tpop4\tRun4",file=f)
    random = np.random.default_rng(2301)
    truth = random.integers(0,2,(chroms,sites,n),dtype=np.int8)*2
    truth[:,:,1:4] = truth[:,:,:1]
    truth[:,:sites//1000,2] ^= 2
    truth[:,:sites//200,3] ^= 2
    truth[:,:sites//5+1,4] = -1
    truth[0,:,5] = -1
    truth[:,:2*sites//5+1,6] = 1
    truth[:,:sites//5,7] = -1
    truth[:,:,8] = -1
    truth[:,:sites//10,9] = -1
    truth[:,:2*sites//5,10] = 1
    truth[:,:3*sites//10,11] = 1
    if vary:
        vary(truth)
    vcf = panel/"demo.vcf"
    with vcf.open("x") as f:
        print("##fileformat=VCFv4.2",file=f)
        for name in names:
            print(f"##contig=<ID={name},length={sites+2}>",file=f)
        for tag in ("GT","DP","GQ"):
            kind = "String" if tag=="GT" else "Integer"
            print(f'##FORMAT=<ID={tag},Number=1,Type={kind},Description="{tag}">',file=f)
        print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=f)
        for name,mat in zip(names,truth,strict=True):
            for pos,row in enumerate(mat,1):
                labels = ["0/0:12:36","0/1:10:30" if pos%2 else "1|0:10:30","1/1:12:36","1/1:2:35"]
                cells = [labels[g] for g in row]
                cells[8] = "./.:.:."
                print(name,pos,".","A","T",40,"PASS",".","GT:DP:GQ",*cells,sep="\t",file=f)
            for k,cell in enumerate(("0/0:4:10","./.:.:."),1):
                print(name,sites+k,".","A","C",40,"PASS",".","GT:DP:GQ",*([cell]*n),sep="\t",file=f)
    pysam.tabix_compress(str(vcf),str(panel/"demo.vcf.gz"))
    pysam.tabix_index(str(panel/"demo.vcf.gz"),preset="vcf")
    return ids,truth,panel


def check(out, ids, truth):
    # 独立算法。0/1 指示矩阵乘法直接得到两两计数，不使用业务程序的位向量。
    chroms, size, n = truth.shape
    mat = truth.reshape(-1,n)
    assert len(mat) < 2**24
    def product(mask):
        x = mask.astype(np.float32)
        return (x.T @ x).astype(int)
    overlap = product(mat >= 0)
    diff = overlap - sum(product(mat == g) for g in (0,1,2))
    # 该测试每条序列的样本缺失均为前缀，因此非空尾段必有交集。
    chromosomes = product((truth >= 0).any(axis=1))
    assert set(p.name for p in out.iterdir()) == {"report.md","inputs.tsv","pairs.tsv.gz","samples.tsv","review.tsv"}
    def table(name):
        with (out/name).open() as f:
            return list(csv.DictReader(f,delimiter="\t"))
    samples = table("samples.tsv")
    assert [r["Sample_ID"] for r in samples]==ids
    for i,r in enumerate(samples):
        valid = int((mat[:,i]>=0).sum())
        het = int((mat[:,i]==1).sum())
        assert int(r["All_Sites"])==len(mat)+2*chroms
        assert int(r["All_Called"])==valid+chroms
        assert int(r["All_Het_N"])==het
        assert int(r["DP_Sum"])==12*valid-2*het+4*chroms
        assert int(r["GQ_Sum"])==36*valid-6*het+10*chroms
        assert int(r["Missing_DP_N"])==(len(mat)-valid if i!=8 else 0)
        assert int(r["Missing_GQ_Sum"])==35*int(r["Missing_DP_N"])
        for scope in ("Core","Shared","Low","High_Quality","High_Quality_Low"):
            assert int(r[scope+"_Called"])==valid and int(r[scope+"_Het_N"])==het, (i,scope,r)
        assert int(r["Core_Sites"])==len(mat)
        assert r["Batch"]==f"Run{i%2}" and r["Subspecies"]==f"pop{i%3}"
    assert samples[0]["Nearest_ID"]==ids[1] and samples[1]["Nearest_ID"]==ids[0]
    assert all(s["Priority_Group"]=="G001" for s in samples[:3])
    assert not samples[3]["Priority_Group"]
    assert samples[4]["Recommendation"]==samples[5]["Recommendation"]==samples[6]["Recommendation"]=="HOLD"
    assert samples[8]["Core_Het"]=="NA" and samples[8]["Nearest_ID"]==""
    assert "CORE_MISSING" not in samples[7]["Reason"] and "CORE_WARNING" in samples[7]["Reason"]
    assert "CORE_WARNING" not in samples[9]["Reason"]
    assert "CORE_HET" not in samples[10]["Reason"] and "LOW_BACKGROUND_HET" not in samples[11]["Reason"]
    pairs = Counter()
    with gzip.open(out/"pairs.tsv.gz","rt") as f:
        for (i,j),rec in zip(combinations(range(n),2),csv.DictReader(f,delimiter="\t"),strict=True):
            assert (rec["Sample_A"],rec["Sample_B"])==(ids[i],ids[j])
            for scope in ("LD","Core","Shared"):
                assert int(rec[scope+"_Sites"])==len(mat)
                assert int(rec[scope+"_Both"])==overlap[i,j]
                assert int(rec[scope+"_Different"])==diff[i,j]
                assert int(rec[scope+"_Chrom"])==chromosomes[i,j]
                both, mismatch = int(overlap[i,j]), int(diff[i,j])
                code = ("INSUFFICIENT" if both<10000 or both*5<len(mat)*4 or chromosomes[i,j]!=chroms
                        else "PRIORITY" if mismatch*1000<=both else "REVIEW" if mismatch*200<=both else "OK")
                assert rec[scope+"_Evidence"]==rec["Status"]==code,(i,j,rec)
                if code=="INSUFFICIENT":
                    assert rec[scope+"_Concordance"]=="NA"
                else:
                    assert abs(float(rec[scope+"_Concordance"])-(1-mismatch/both))<1e-9
            pairs[rec["Status"]]+=1
    assert sum(pairs.values())==n*(n-1)//2
    assert len([r for r in table("review.tsv") if r["Type"]=="PAIR"])==pairs["REVIEW"]+pairs["PRIORITY"]
    print("独立矩阵真值核验通过",n,"份",len(mat),"核心 SNP",sum(pairs.values()),"对",dict(pairs),flush=True)
    print("各建议数",dict(Counter(r["Recommendation"] for r in samples)),flush=True)
