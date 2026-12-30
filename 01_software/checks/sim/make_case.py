"""只生成微型模拟夹具。输入为规模、种子和信号位置，输出到一个新目录。"""
import argparse
from pathlib import Path
import random

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("out", type=Path)
cli.add_argument("--samples", type=int, required=True)
cli.add_argument("--chromosomes", type=int, required=True)
cli.add_argument("--per-chrom", type=int, required=True)
cli.add_argument("--lead-chrom", type=int, required=True)
cli.add_argument("--seed", type=int, required=True)
cli.add_argument("--reverse", action="store_true")
args = cli.parse_args()
n, k, m = args.samples, args.chromosomes, args.per_chrom
if not (50 <= n <= 300 and 2 <= k <= 8 and 48 <= m <= 160 and 1 <= args.lead_chrom <= k):
    cli.error("这项模拟限 50–300 份、2–8 条染色体，每条 48–160 个位点，主信号须在范围内")
out = args.out
out.mkdir()
rng = random.Random(args.seed)
ids = [f"S{i+1:03d}" for i in range(n)]
if args.reverse:
    ids[:2] = ["009", "9"]
    ids.reverse()
lead = (args.lead_chrom-1)*m + 5
weak = (args.lead_chrom % k)*m + 45
matrix = []
names = []
with (out/"demo.vcf").open("x") as f:
    print("##fileformat=VCFv4.2", file=f)
    for c in range(1, k+1):
        print(f"##contig=<ID={c},length=1000000>", file=f)
    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=f)
    print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *ids, sep="\t", file=f)
    for j in range(m*k):
        chrom, index = divmod(j,m)
        bp = 10000 + index*5000
        name = f"Chr{chrom+1}__{bp}"
        names.append(name)
        p = rng.uniform(0.22, 0.46)
        dosage = [rng.choices([0, 1, 2], [0.96-p, 0.04, p])[0] for _ in ids]
        if 12 <= j <= 20:
            dosage = [g if rng.random() < 0.94 else h for g,h in zip(matrix[11],dosage)]
        matrix.append(dosage)
        gt = [("0/0","0/1","1/1")[v] for v in dosage]
        print(chrom+1, bp, name, "A", "G", 60, "PASS", ".", "GT", *gt, sep="\t", file=f)
with (out/"demo.pheno").open("x") as f:
    for i, name in enumerate(ids):
        y = 10 + 3*matrix[lead][i] + 0.75*matrix[weak][i] + rng.gauss(0,1)
        print(name,name,f"{y:.8f}",sep="\t",file=f)
# 期望值只供验收使用，禁止作为拟合输入。
(out/"truth.tsv").write_text(f"{n}\t{k}\t{m*k}\t{names[lead]}\t{args.seed}\n")
with (out/"gene.loc").open("x") as f:
    for c in range(1,k+1):
        print(c*100+1,c,10000,80000,"+",file=f)
        print(c*100+2,c,200000,min(300000,10000+5000*(m-1)),"+",file=f)
print("PASS synthetic",n,"samples",k,"chromosomes",len(names),"variants",names[lead])
