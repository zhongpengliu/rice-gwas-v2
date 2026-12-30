"""在指定的新目录生成纯模拟面板。可在计算节点内用本地 Snakemake 制备 02A、02B 和 03E。"""
from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import pysam
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.files import save, records
from common.settings import load_yaml
from native import launch

# 名称 -> 样本数、染色体数、每条位点数、已知群体数
CASES = {"Bench":(192,4,240,2),"ThreeGroups":(946,6,120,3),"Unlabelled":(500,4,96,0),
         "OneGroup":(96,2,64,1),"Small":(90,3,56,3),
         "TwoGroups":(160,4,70,2),"OneChrom":(120,1,96,2),
         "Scale":(908,12,5000,2)}


def prepare(root,name):
    n,nchr,width,ng = CASES[name]
    root.mkdir()
    ref,panel = root/"references/Plant",root/"panels"/name
    ref.mkdir(parents=True)
    panel.mkdir(parents=True)
    seq = [f"LG_{k+1:02d}" for k in range(nchr)]
    length = 1000*width+500
    (ref/"reference.yaml").write_text(f"assembly: Demo\nfasta: demo.fa\nchromosome_map: map.tsv\nnuclear_chromosomes: {nchr}\n")
    (ref/"map.tsv").write_text("".join(f"{c}\t{i}\n" for i,c in enumerate(seq,1)))
    (ref/"demo.fa").write_text("".join(f">{c}\n{'A'*length}\n" for c in seq))
    pysam.faidx(str(ref/"demo.fa"))
    (panel/"panel.yaml").write_text("genotype: input.vcf.gz\n")
    ids = ["001","1","NA","A_B_C","S-1",*(f"line_{i:04d}" for i in range(5,n))]
    if ng:
        labels = ["籼稻","粳稻"] if ng==2 else ["群体甲","Group_B","Group-C"]
        save(panel/"samples.tsv","Sample_ID Subspecies",
             ([ids[i],labels[i%ng]] for i in reversed(range(n))))
    rng = np.random.default_rng(2600+n)
    truth = []
    vcf = panel/"input.vcf"
    with vcf.open("x") as f:
        print("##fileformat=VCFv4.2",file=f)
        for c in seq:
            print(f"##contig=<ID={c},length={length}>",file=f)
        for tag,kind in (("GT","String"),("DP","Integer"),("GQ","Integer")):
            print(f'##FORMAT=<ID={tag},Number=1,Type={kind},Description="test">',file=f)
        print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=f)
        for c in seq:
            for j in range(width):
                p = rng.uniform(.28,.72)
                if ng>1:
                    p = np.where(np.arange(n)%ng==int(rng.integers(ng)),.77,.30)
                if name=="Bench":
                    p = np.where(np.arange(n)%2==j%2,.55,.37)
                gt = (rng.random(n)<p).astype(np.int8)*2
                if name=="Bench" and c==seq[0] and j==4:
                    # 缺失表型子集去除更多 ALT 纯合者，令该性状众数翻转。
                    gt[:] = 0
                    gt[6::13] = 2
                    gt[np.flatnonzero(gt==0)[:84]] = 2
                    gt[-1] = -1
                if name=="ThreeGroups":
                    gt[rng.random(n)<.012] = -1
                    gt[rng.random(n)<.02] = 1
                if ng==2:
                    if j==7:
                        gt[::2] = 0   # 全群体多态，籼稻亚群单态
                    elif j%11==6:
                        gt[[4,11,12]] = -1
                if j%8==1:
                    gt = truth[-1].copy()  # 每八个标记有一对完全连锁
                truth.append(gt)
                values = ["0/0:15:40","0/1:15:40","1/1:15:40","./.:.:."]
                pos = 101+1000*j
                print(c,pos,".","A","G",60,"PASS",".","GT:DP:GQ",
                      *(values[v] for v in gt),file=f,sep="\t")
    pysam.tabix_compress(str(vcf),str(vcf)+".gz")
    pysam.tabix_index(str(vcf)+".gz",preset="vcf")
    np.save(root/"truth.npy",np.array(truth))
    cfg = load_yaml(BASE/"tests/project.example")
    cfg.update(data_root=str(root.resolve()),reference="Plant",panel=name)
    # 微型面板一共只有 128–720 个 SNP。只为这份模拟 03B 设置可达到的配对下限。
    cfg["genotype_qc"]["identity"]["min_shared_snps"] = 50
    cfg.pop("study")
    cfg.pop("phenotype_qc")
    project = root/"demo.yaml"
    project.write_text(yaml.safe_dump(cfg,sort_keys=False))
    return project


def build(root,name):
    project = prepare(root,name)
    for target in ("input_reference","input_panel","genotype_qc"):
        run = launch(project,target)
        if run.returncode:
            raise RuntimeError((run.stdout+run.stderr)[-2400:])
    folder = root/"panels"/name/"03E_r1"
    checks = list(records(folder/"format_check.tsv"))
    n = sum(r["Type"]=="SAMPLE" for r in checks)
    m = sum(int(r["SNPs"]) for r in checks if r["Type"]=="CHROM")
    if (m,n)!=np.load(root/"truth.npy").shape:
        raise ValueError(f"模拟面板交接数量变化 {name} N={n} M={m}")
    print("PASS simulated 03E",name,n,m,flush=True)


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("case",choices=CASES)
    args = p.parse_args()
    build(args.folder,args.case)
