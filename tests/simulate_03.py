"""独立生成模拟研究。prepare 创建全新目录，verify 仅读模拟结果。"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import subprocess
import sys

import numpy as np
import pysam
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import receive
from simulate_03B import build, check


def verify_outputs(root,truth,c_run,d_run,e_run):
    panel = root/"panels/Synthetic"
    c,d,e = (panel/("03"+step+"_"+run) for step,run in zip("CDE",(c_run,d_run,e_run),strict=True))
    for folder,n in ((c,4),(d,6),(e,8)):
        receive(root,folder,"Synthetic")
        assert len(list(folder.iterdir()))==n
    n_chr,n_sites,n = truth.shape
    ids = ["001","ID_00_1","NA",*(f"demo_{i:04d}" for i in range(n-3,0,-1))]
    # 模拟真值。前 3 个是完整强相似组，另 5 个有质量问题或没有可靠比较对象。
    excluded = {1,2,4,5,6,7,8}
    cols = [j for j in range(n) if j not in excluded]
    kept = [ids[j] for j in cols]
    assert (c/"keep.txt").read_text().splitlines()==kept
    with (c/"decisions.tsv").open() as f:
        decisions = list(csv.DictReader(f,delimiter="\t"))
    assert [r["Sample_ID"] for r in decisions]==ids
    for j,r in enumerate(decisions):
        assert r["Decision"]==("HOLD" if j in excluded else "KEEP")
        if j in (0,1,2):
            assert r["Representative_ID"]==ids[0]
    matrix = truth.reshape(-1,n)[:,cols]
    chromosomes = [f"segment_{i+1:02d}" for i in range(n_chr)]
    assert len(matrix)==12000
    expected_counts=Counter()
    with gzip.open(d/"sites.tsv.gz","rt") as f:
        for r,(ix,pos) in zip(csv.DictReader(f,delimiter="\t"),
                              ((i,j) for i in range(n_chr) for j in range(n_sites+2)),strict=True):
            assert (r["VCF_Chrom"],int(r["POS"]))==(chromosomes[ix],pos+1)
            expected_counts[r["Status"]]+=1
            if pos>=n_sites:
                assert r["Status"]=="DROP"
                assert ("LOW_MAF" if pos==n_sites else "NO_CALLS") in r["Reason"].split(",")
                continue
            row = matrix[ix*n_sites+pos]
            assert r["Status"]=="KEEP" and not r["Reason"]
            k = np.bincount(row+1,minlength=4)
            assert [int(r[x]) for x in ("Missing_N","Hom_REF","Het_N","Hom_ALT")]==k.tolist()
            assert abs(float(r["MAF"])-(min(k[1],k[3])+0.5*k[2])/(len(kept)-k[0]))<1e-9
    assert expected_counts=={"KEEP":len(matrix),"DROP":2*n_chr}
    with (d/"sensitivity.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            assert int(r["Kept"])==len(matrix)
    print("PASS 03C 逐份去留、代表编号，03D 全部位点及阈值对照",dict(expected_counts),flush=True)

    # 逐位读取最终 VCF，直接与生成 VCF 之前的矩阵比较。额外核对相位、DP、GQ。
    gt_codes = {"0/0":0, "1/1":2, "0/1":1, "1|0":1, "./.":-1}
    with pysam.VariantFile(str(e/"panel.vcf.gz")) as v:
        assert list(v.header.samples)==kept and list(v.header.contigs)==chromosomes
        for idx,(rec,expected) in enumerate(zip(v,matrix,strict=True)):
            chrom,pos = divmod(idx,n_sites)
            assert (rec.contig,rec.pos,rec.id,rec.alleles)==(
                chromosomes[chrom],pos+1,f"{chrom+1}:{pos+1}:A:T",("A","T"))
            cells=str(rec).strip().split("\t")[9:]
            decoded=np.fromiter((gt_codes[cell.split(":",1)[0]] for cell in cells),dtype=np.int8)
            assert np.array_equal(decoded,expected),(idx,"VCF GT")
            for k in np.flatnonzero(expected<2):
                if expected[k]==1:
                    assert cells[k]==("0/1:10:30" if pos%2==0 else "1|0:10:30")
                elif expected[k]==-1:
                    assert cells[k]=="./.:2:35"
                else:
                    assert cells[k]=="0/0:12:36"
            assert all(cells[k]=="1/1:12:36" for k in np.flatnonzero(expected==2))
    print(f"PASS VCF {matrix.size:,} 格 GT、DP、GQ、相位和缺失逐格对照模拟真值",flush=True)

    # 让 PLINK 亲自解码，避免使用程序内相同的 BED 编解码作为唯一验证。
    plink = BASE/"01_software/.pixi/envs/genotype/bin/plink"
    with TemporaryDirectory() as temp:
        path = Path(temp)/"check"
        subprocess.run([plink,"--bfile",e/"panel","--chr-set",str(n_chr),"no-x","no-y","no-xy","no-mt",
                        "--keep-allele-order","--allow-no-sex","--recode","A-transpose","--threads","1",
                        "--memory","512","--out",path],check=True,stdout=subprocess.DEVNULL)
        with path.with_suffix(".traw").open() as f:
            header = next(f).split()
            assert header[6:]==[i+"_"+i for i in kept],header[:9]
            for idx,(line,expected) in enumerate(zip(f,matrix,strict=True)):
                fields=line.split()
                assert fields[4:6]==["T","A"],fields[:6]
                observed=np.array([-1 if v=="NA" else int(v) for v in fields[6:]],dtype=np.int8)
                assert np.array_equal(observed,expected),(idx,fields[:6])
    print(f"PASS PLINK 独立回译 {matrix.size:,} 格，与模拟真值差异为 0",flush=True)


def prepare(root):
    root.mkdir()
    ids, truth, _ = build(root,946,12,1000)
    np.save(root/"truth.npy",truth)
    study = root/"studies/Trial"
    study.mkdir(parents=True)
    (study/"study.yaml").write_text("phenotype: raw.tsv\nid_column: ID\n")
    with (study/"raw.tsv").open("x") as f:
        print("ID",*(f"trait_{i:03}" for i in range(1,256)),sep="\t",file=f)
        for i in reversed(range(len(ids))):
            print(ids[i],*(1000*i+j for j in range(1,256)),sep="\t",file=f)
    config = yaml.safe_load((BASE/"tests/project.example").read_text())
    config["data_root"] = str(root)
    (root/"project.yaml").write_text(yaml.safe_dump(config,sort_keys=False))
    print("PASS 模拟输入",len(ids),"份，12 条染色体，12,024 个位点，255 列倒序表型")


def verify(root, run):
    truth = np.load(root/"truth.npy",allow_pickle=False)
    panel, study = root/"panels/Synthetic", root/"studies/Trial"
    n = truth.shape[-1]
    ids = ["001","ID_00_1","NA",*(f"demo_{i:04d}" for i in range(n-3,0,-1))]
    for step, folder in (("02A", root/"references/Demo"),("02B",panel),("02C",study),("02D",study),
                         ("03A",panel),("03B",panel)):
        receive(root,folder/f"{step}_{run}",folder.name)
    with (study/f"02C_{run}/traits.tsv").open() as f:
        assert [r["Source_Column"] for r in csv.DictReader(f,delimiter="\t")]==[
            f"trait_{i:03}" for i in range(1,256)]
    with (study/f"02C_{run}/phenotypes.tsv").open() as f:
        rows = csv.reader(f,delimiter="\t")
        assert next(rows)==["Sample_ID","Source_Row",*(f"trait_{i:03}" for i in range(1,256))]
        for i, row in zip(reversed(range(n)),rows,strict=True):
            assert row==[ids[i],str(n+1-i),*(str(1000*i+j) for j in range(1,256))]
    with (study/f"02D_{run}/sample_map.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
        assert [(r["Sample_ID"],r["VCF_Order"],r["Phenotype_Row"],r["Match_Status"]) for r in rows]==[
            (ids[i],str(i+1),str(n+1-i),"MATCH") for i in range(n)]+[("metadata_only","","","METADATA_ONLY")]
    print(f"PASS 02 逐项核对 {n*255:,} 个表型值、{n} 个匹配编号及仅有元数据的编号",flush=True)
    check(panel/f"03B_{run}",ids,truth)
    verify_outputs(root,truth,run,run,run)
    print("PASS 模拟研究",run,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("测试需要开启 assert")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["prepare","verify"])
    parser.add_argument("root",type=Path)
    parser.add_argument("--run",default="r1")
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.root.resolve())
    else:
        verify(args.root.resolve(),args.run)
